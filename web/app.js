/* GAMMA-EEL: browser front end. Adapted from GAMMA-VCSEL (web/app.js, version 3.133).
 * The physics runs in Python (package eel_sim) inside Pyodide; this file is the interface:
 * stack editor, property forms, plots (Plotly), files and exports. */
"use strict";

const PY_FILES = ["__init__.py", "_tables.py", "materials.py", "fca.py", "structure.py", "design.py", "slab.py", "gain.py", "fabry_perot.py", "farfield.py", "grating.py", "dbr.py", "eam.py", "lateral.py", "pic.py", "fem2d.py", "ridge.py", "heat.py", "export.py", "api.py"];
const LAYER_TYPES = [["undoped", "undoped"], ["n-type", "n-type"], ["p-type", "p-type"], ["active", "active (gain)"],
  ["dielectric", "dielectric"], ["oxide", "oxide"], ["metal", "metal"], ["other", "other"]];
const ROLES = [["none", "—"], ["active", "Active region"]];
const PLOTS = ["#plot-field", "#plot-mat", "#plot-ar-gain", "#plot-ar-li", "#plot-ridge", "#plot-ff", "#plot-ff-map", "#plot-heat", "#plot-ht-li", "#plot-dfb-s", "#plot-dfb-z", "#plot-dfb-p", "#plot-dbr-s", "#plot-dbr-t", "#plot-dbr-m", "#plot-eam-t", "#plot-eam-c", "#plot-eam-a", "#plot-eam-f", "#plot-pic-s", "#plot-pic-w"];

const S = {
  py: null, api: null, design: null, sel: ["stack", 0], collapsed: new Set(), nodeInfo: null,
  materials: [], matByKey: {}, analysis: null, profile: null, layerRows: null, uid: 1,
};

/* ------------------------------------------------------------------ utils */
const $ = (s, el = document) => el.querySelector(s);
const $$ = (s, el = document) => [...el.querySelectorAll(s)];
const esc = (s) => String(s ?? "").replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
function fmt(v, d = 4) {
  if (v === null || v === undefined || Number.isNaN(v)) return "—";
  if (typeof v !== "number") return String(v);
  const a = Math.abs(v);
  if (a !== 0 && (a < 1e-3 || a >= 1e6)) return v.toExponential(d - 1);
  return Number(v.toPrecision(d + 2)).toString();
}
function toast(msg, err = false, ms = 3200) {
  const t = $("#toast");
  t.textContent = msg; t.className = "toast show" + (err ? " err" : "");
  // errors stay long enough to read (about 1 s per 12 words, at least 10 s); a click dismisses any message
  if (err) ms = Math.min(Math.max(ms, 6000, String(msg).split(/\s+/).length * 250), 12000);
  t.title = "Click to dismiss"; toast._at = Date.now();
  clearTimeout(toast._t); toast._t = setTimeout(() => (t.className = "toast"), ms);
}
// a click anywhere (or a key press) dismisses the message once it has been up for a moment
function toastHide() { const t = $("#toast"); if (t && t.className.includes("show") && Date.now() - (toast._at || 0) > 600) { t.className = "toast"; clearTimeout(toast._t); } }
document.addEventListener("pointerdown", toastHide, true);
document.addEventListener("keydown", toastHide, true);

/* Busy indicator. The engine runs synchronously on the page's thread, so the page cannot repaint during a
 * calculation: show the indicator first, let the browser paint it, then run the work. */
const BUSY = { n: 0 };
function busyShow(msg) {
  BUSY.n++; const b = $("#busy"); if (b) { b.querySelector(".busy-msg").textContent = msg || "Computing…"; b.classList.add("show"); }
  document.body.classList.add("is-busy");
}
function busyHide() {
  BUSY.n = Math.max(0, BUSY.n - 1);
  if (!BUSY.n) { $("#busy")?.classList.remove("show"); document.body.classList.remove("is-busy"); }
}
function withBusy(fn, msg) {
  busyShow(msg);
  return new Promise((resolve) => {
    let done = false;
    const go = () => { if (done) return; done = true; try { resolve(fn()); } catch (e) { toast(e.message, true); resolve(); } finally { busyHide(); } };
    requestAnimationFrame(() => setTimeout(go, 0));   // after the next paint
    setTimeout(go, 80);                               // hidden tabs get no animation frames
  });
}
const busy = (fn, msg) => (...a) => withBusy(() => fn(...a), msg);
// validated wavelength range from two boxes: both positive, swapped (with a note) when entered the wrong way round

/* Validated number from an input box. Invalid entries (blank, not a number, out of range, not whole when `int`)
 * give a message and put the last accepted value back in the box, so the box always shows the value in use. */
function readNum(el, { min = -Infinity, max = Infinity, minEx = false, int = false, label = "Value", def = null, unit = "" } = {}) {
  el = typeof el === "string" ? $(el) : el;
  const raw = String(el.value ?? "").trim(); const v = raw === "" ? NaN : Number(raw);
  const lowOk = minEx ? v > min : v >= min;
  if (Number.isFinite(v) && lowOk && v <= max && (!int || Number.isInteger(v))) { el.dataset.good = raw; return v; }
  const u = unit ? " " + unit : "";
  const rng = Number.isFinite(min) && Number.isFinite(max) ? (minEx ? `above ${min}${u} and at most ${max}${u}` : `from ${min}${u} to ${max}${u}`)
    : Number.isFinite(min) ? `${minEx ? "above" : "at least"} ${min}${u}` : Number.isFinite(max) ? `at most ${max}${u}` : "";
  const back = el.dataset.good ?? (def != null ? String(def) : "");
  toast(`${label}: “${raw || "blank"}” is not valid. Enter ${int ? "a whole number" : "a number"}${rng ? " " + rng : ""}.${back !== "" ? ` Kept ${back}${u}.` : ""}`, true);
  el.value = back;
  return back === "" ? null : Number(back);
}
function debounce(fn, ms) { let t; return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); }; }
// Save a file. Where the browser supports it (Chrome, Edge), a "Save as" dialog lets the user pick the folder
// and the file name; elsewhere (Firefox, Safari) it is an ordinary download to the browser's download folder.
async function download(name, text, type = "text/csv") {
  const blob = text instanceof Blob ? text : new Blob([text], { type });
  if (window.showSaveFilePicker && window.isSecureContext) {
    const ext = (name.match(/(\.eel\.json|\.[^.]+)$/) || [""])[0];
    const desc = { ".eel.json": "Laser design", ".json": "JSON", ".csv": "CSV data", ".png": "PNG image", ".svg": "SVG image" }[ext] || "File";
    try {
      const h = await window.showSaveFilePicker({ suggestedName: name, id: "gamma-eel",
        types: ext ? [{ description: desc, accept: { [type || "application/octet-stream"]: [ext.endsWith(".json") ? ".json" : ext] } }] : undefined });
      const w = await h.createWritable(); await w.write(blob); await w.close();
      toast(`Saved ${h.name}`);
      return;
    } catch (e) {
      if (e && e.name === "AbortError") return;            // the user canceled the dialog
      // any other problem (e.g. the dialog is not allowed here): fall back to a normal download
    }
  }
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob); a.download = name; a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 2000);
}
const slug = () => (S.design?.name || "laser").replace(/[^\w.-]+/g, "_");

/* ------------------------------------------------------------------ python bridge */
function call(fn, ...args) {
  const out = S.api[fn](...args);
  const r = JSON.parse(out);
  if (!r.ok) throw new Error(String(r.error).replace(/^ValueError: /, ""));   // plain message for input problems
  return r;
}

/* The published single-file version carries the Python files and examples inside the page (window.EEL_FILES). */
async function getFile(path) {
  if (window.EEL_FILES) return window.EEL_FILES[path];
  const r = await fetch(`${path}?v=${Date.now()}`);
  if (!r.ok) throw new Error(`${path}: ${r.status}`);
  return r.text();
}
async function boot() {
  const msg = $("#loading-msg");
  try {
    S.py = await loadPyodide();
    msg.textContent = "Loading numpy…";
    await S.py.loadPackage("numpy");
    msg.textContent = "Loading the laser engine…";
    S.py.FS.mkdirTree("/home/pyodide/eel_sim");
    for (const f of PY_FILES) S.py.FS.writeFile(`/home/pyodide/eel_sim/${f}`, await getFile(`eel_sim/${f}`));
    S.py.runPython("import sys; sys.path.insert(0, '/home/pyodide')");
    S.api = S.py.pyimport("eel_sim.api");
    S.materials = call("material_catalog").materials;
    S.materials.forEach((m) => (S.matByKey[m.key] = m));
    initMaterialsTab(); initStackViews(); initActiveTab(); initRidgeTab(); initFarTab(); initHeatTab(); initDfbTab(); initDbrTab(); initEamTab(); initPicTab();
    PLOTS.forEach((sel) => addPlotBar($(sel)));
    let saved = null;
    try { saved = JSON.parse(localStorage.getItem("eel-design") || "null"); } catch (_) { /* unreadable: start fresh */ }
    if (saved && saved.stack && saved.top && saved.substrate) setDesign(saved); else await loadTemplate("inp_1550nm_6qw_ucsb1999");
    $("#loading").classList.add("hidden");
  } catch (e) {
    console.error(e);
    msg.innerHTML = `Could not start the Python engine.<br><small>${esc(e.message)}</small>`;
  }
}

/* ------------------------------------------------------------------ design model helpers */
function newLayer(over = {}) {
  return Object.assign({ kind: "layer", name: "InP", material: "InP", x: 0, y: 0, thickness: 100, thickness_unit: "nm",
    index_mode: "model", n_real: 3.5, n_imag: 0, real_index_only: false, absorption: 0, absorption_mode: "manual", sigma_fc: null, layer_type: "undoped", doping: 0,
    color: null, grade: null }, over);
}
function newGroup(over = {}) {
  return Object.assign({ kind: "group", name: "Group", repeats: 1, role: "none", color: null,
    children: [newLayer()] }, over);
}
function tagIds(items) { for (const it of items) { it._id = it._id || S.uid++; if (it.kind === "group") tagIds(it.children); } }
function stripIds(o) { return JSON.parse(JSON.stringify(o, (k, v) => (k === "_id" ? undefined : v))); }
function designJSON() { return JSON.stringify(stripIds(S.design)); }

function getAt(path) {
  if (path[0] === "top") return S.design.top;
  if (path[0] === "sub") return S.design.substrate;
  let items = S.design.stack, it = null;
  for (let i = 1; i < path.length; i++) { it = items[path[i]]; if (!it) return null; items = it.children; }
  return it;
}
function parentList(path) {
  let items = S.design.stack;
  for (let i = 1; i < path.length - 1; i++) items = items[path[i]].children;
  return items;
}


const CAV_DEF = { length_um: 500, width_um: 3, R1: null, R2: null, eta_i: 0.8, polarization: "TE", mode: 0, alpha_extra_cm: 0 };
const CAV_NUM = { "c-len": ["length_um", { min: 0, minEx: true, max: 1e6, label: "Cavity length", unit: "µm" }],
  "c-wid": ["width_um", { min: 0, minEx: true, max: 1e4, label: "Stripe width", unit: "µm" }],
  "c-r1": ["R1", { min: 0, minEx: true, max: 1, label: "Facet reflectance R₁" }], "c-r2": ["R2", { min: 0, minEx: true, max: 1, label: "Facet reflectance R₂" }],
  "c-eta": ["eta_i", { min: 0, minEx: true, max: 1, label: "Injection efficiency ηᵢ" }], "c-extra": ["alpha_extra_cm", { min: 0, max: 1e4, label: "Extra modal loss", unit: "cm⁻¹" }] };
// S.design -> every box outside the stack panel
function designToBoxes() {
  const d = S.design;
  d.cavity = Object.assign({}, CAV_DEF, d.cavity || {}); d.temperature = d.temperature ?? 23;
  for (const [id, [k]] of Object.entries(CAV_NUM)) { const el = $("#" + id); el.value = d.cavity[k] ?? ""; el.dataset.good = el.value; }
  $("#c-pol").value = d.cavity.polarization; carrierBoxes();
  $("#design-lambda").value = d.design_wavelength; $("#design-temp").value = d.temperature;
  $("#design-name").textContent = d.name || "Untitled";
  $("#design-notes").value = d.notes || ""; notesView();
  arFromDesign(); ridgeFromDesign();
}
function setDesign(d) {
  S.design = d; tagIds(d.stack); S.collapsed.clear(); S.analysis = null;
  S.sel = d.stack.length ? ["stack", 0] : ["top"];
  designToBoxes(); changed();
}
async function loadTemplate(name) {
  try {
    setDesign(call("load_file", await getFile(`examples/${name}.eel.json`)).design);
    toast("Template loaded. Its sources and the choices made are in the Design Notes tab.");
  } catch (e) { toast(e.message, true); }
}
for (const [id, [k, rule]] of Object.entries(CAV_NUM)) $("#" + id).addEventListener("change", (e) => {
  let v;
  if (e.target.value.trim() === "" && (k === "R1" || k === "R2")) { v = null; e.target.dataset.good = ""; }   // blank = plane-wave value
  else v = readNum(e.target, rule);
  if (v === S.design.cavity[k]) return;
  S.design.cavity[k] = v; changed();
});
// absorption by the carriers in the wells: cavity.carrier_loss, absent until it is first switched on
const CL_NUM = { "cl-k": ["k_cm2", 1e-18, "Absorption coefficient k", "10⁻¹⁸ cm²"], "cl-ntr": ["N_tr", 1, "Transparency density Nₜᵣ", "10¹⁸ cm⁻³"], "cl-g0": ["g0N", 1, "Gain parameter g₀ₙ", "cm⁻¹"] };
function carrierBoxes() {
  const c = S.design.cavity.carrier_loss || {};
  $("#c-cl").checked = !!c.on;
  document.querySelectorAll(".cl-in").forEach((el) => (el.style.display = c.on ? "" : "none"));
  for (const [id, [k, u]] of Object.entries(CL_NUM)) { const el = $("#" + id); el.value = c[k] == null ? "" : +(c[k] / u).toPrecision(6); el.dataset.good = el.value; }
}
$("#c-cl").addEventListener("change", (e) => {
  S.design.cavity.carrier_loss = Object.assign({ k_cm2: null, N_tr: null, g0N: null }, S.design.cavity.carrier_loss, { on: e.target.checked });
  carrierBoxes(); changed();
});
for (const [id, [k, u, label, unit]] of Object.entries(CL_NUM)) $("#" + id).addEventListener("change", (e) => {
  let v = null;
  if (e.target.value.trim() === "") e.target.dataset.good = "";                       // blank = the default
  else v = readNum(e.target, { min: 0, minEx: true, max: 1e6, label, unit }) * u;
  const c = S.design.cavity.carrier_loss;
  if (c[k] === v) return;
  c[k] = v; changed();
});
$("#c-pol").addEventListener("change", (e) => { S.design.cavity.polarization = e.target.value; S.design.cavity.mode = 0; changed(); });
$("#c-mode").addEventListener("change", (e) => { S.design.cavity.mode = +e.target.value; changed(); });


const persist = debounce(() => { try { localStorage.setItem("eel-design", designJSON()); } catch (e) { /* ignore */ } }, 500);
const HIST = { list: [], i: -1, busy: false, max: 200 };
function snapshot() {
  if (HIST.busy || !S.design) return;
  const js = designJSON();
  if (HIST.list[HIST.i] === js) return;
  HIST.list = HIST.list.slice(0, HIST.i + 1); HIST.list.push(js);
  if (HIST.list.length > HIST.max) HIST.list.shift();
  HIST.i = HIST.list.length - 1; histButtons();
}
function histButtons() { $("#btn-undo").disabled = HIST.i <= 0; $("#btn-redo").disabled = HIST.i >= HIST.list.length - 1; }
function histGo(step) {
  const j = HIST.i + step; if (j < 0 || j >= HIST.list.length) return;
  HIST.i = j; HIST.busy = true;
  const sel = S.sel;
  try {
    const d = JSON.parse(HIST.list[j]); S.design = d; tagIds(d.stack);
    designToBoxes();
    S.sel = getAt(sel) ? sel : (d.stack.length ? ["stack", 0] : ["top"]);
    changed();
  } finally { HIST.busy = false; }
  histButtons();
}
$("#btn-undo").addEventListener("click", () => histGo(-1));
$("#btn-redo").addEventListener("click", () => histGo(1));
document.addEventListener("keydown", (e) => {
  if (!(e.ctrlKey || e.metaKey)) return;
  const t = e.target; if (t && (t.isContentEditable || /^(INPUT|TEXTAREA|SELECT)$/.test(t.tagName))) return;   // keep native text undo
  const k = e.key.toLowerCase();
  if (k === "z" && !e.shiftKey) { e.preventDefault(); histGo(-1); }
  else if (k === "y" || (k === "z" && e.shiftKey)) { e.preventDefault(); histGo(1); }
});

function changed() {
  snapshot();
  try { S.nodeInfo = call("node_info", designJSON()); } catch (e) { S.nodeInfo = null; toast(e.message, true); }
  renderStack();
  // an edit committed by leaving a box (its change event fires during blur) cannot replace that box right away
  try { renderProps(); } catch (e) { setTimeout(() => renderProps(), 0); }
  persist(); autoRun(); ridgeChanged(); heatChanged(); dfbChanged(); dbrChanged(); eamChanged(); picChanged();
}
const autoRun = debounce(() => withBusy(runAnalysis), 250);
function runAnalysis(explicit = false) {
  if (!S.design) return;
  S.analysis = null; S.error = "";
  try { S.profile = call("index_profile", designJSON()); } catch (e) { S.profile = null; S.error = e.message; }
  if (S.profile) {
    if (!hasActive()) S.error = "No active layer. Set Layer type = active (gain) on the quantum wells to get a threshold.";
    else try { S.analysis = call("run_analysis", designJSON()); } catch (e) { S.error = e.message; }
  }
  if (S.error && explicit) toast(S.error, true);
  if (S.analysis) {
    const c = S.design.cavity, R = S.analysis.results;
    $("#c-mode").innerHTML = R.modes.map((m) => `<option value="${m.index}">${m.polarization}${UNI_SUB[m.index]} (n = ${m.n_eff.toFixed(4)})</option>`).join("");
    $("#c-mode").value = c.mode;
    $("#c-r1").placeholder = $("#c-r2").placeholder = R.R_plane_wave.toFixed(3);
  }
  plotField(); renderResults(); renderActive(); renderFoot(); farChanged(); heatChanged(); dfbChanged(); dbrChanged(); eamChanged(); picChanged();
  if ($("#tab-layers").classList.contains("active")) renderLayerTable();
}

function hasActive(items = S.design.stack) {
  return items.some((it) => (it.kind === "group" ? hasActive(it.children) : it.layer_type === "active"));
}

/* ------------------------------------------------------------------ stack view */
// color ramps chosen for contrast between neighboring layers (e.g. GaAs / Al0.2Ga0.8As / AlAs)
function ramp(stops, t) {
  t = Math.min(1, Math.max(0, +t || 0));
  let k = 0; while (k < stops.length - 2 && t > stops[k + 1][0]) k++;
  const [t0, c0] = stops[k], [t1, c1] = stops[k + 1]; const f = t1 > t0 ? (t - t0) / (t1 - t0) : 0;
  const h = (c, i) => parseInt(c.slice(1 + 2 * i, 3 + 2 * i), 16);
  return "#" + [0, 1, 2].map((i) => Math.round(h(c0, i) + f * (h(c1, i) - h(c0, i))).toString(16).padStart(2, "0")).join("");
}
const AL_RAMP = [[0, "#2f6fd0"], [0.15, "#22a6b3"], [0.3, "#37b24d"], [0.5, "#94d82d"], [0.7, "#fcc419"], [0.9, "#ffa94d"], [1, "#fd7e14"]];
const MAT_COLORS = { AlGaAs: (x) => ramp(AL_RAMP, x), AlGaAs_Gehrsitz: (x) => ramp(AL_RAMP, x), InGaAs: (x) => ramp([[0, "#2f6fd0"], [0.1, "#9c36b5"], [0.3, "#c2255c"]], x),
  InGaAsP: (y) => ramp([[0, "#e599f7"], [1, "#5f3dc4"]], y), InGaAsP_xy: (x, y) => ramp([[0, "#e599f7"], [1, "#5f3dc4"]], y), InP: () => "#f783ac",
  InAlGaAs: (x) => ramp([[0.3, "#5f3dc4"], [1, "#d0bfff"]], x), AlGaAsSb: (x) => ramp([[0.1, "#087f5b"], [1, "#b2f2bb"]], x), AlGaInP: (x) => ramp([[0, "#a61e4d"], [0.51, "#ffc9c9"]], x), AlGaInP_Adachi: (x) => ramp([[0, "#862e9c"], [0.51, "#fcc2d7"]], x),
  AlGaN: (x) => ramp([[0, "#1864ab"], [0.1, "#1098ad"], [0.4, "#63e6be"]], x), InGaN: (x) => ramp([[0, "#1864ab"], [0.05, "#4263eb"], [0.2, "#9c36b5"]], x),
  GaN: () => "#1864ab", GaN_Miyoshi: () => "#1864ab", AlInN_Miyoshi: () => "#74c0fc", AlN: () => "#a5d8ff", AlInN: (x) => ramp([[0, "#5f3dc4"], [0.82, "#74c0fc"], [1, "#a5d8ff"]], x), Sapphire_c: () => "#e5dbff", SiO2: () => "#e9ecef",
  Si3N4: () => "#ced4da", Ta2O5: () => "#ffd43b", TiO2: () => "#fab005", TiO2_rutile: () => "#f08c00", HfO2: () => "#ffe066",
  Nb2O5: () => "#fcc419", Al2O3: () => "#d0bfff", Al2O3_film: () => "#d0bfff", AlOx: () => "#495057", ITO: () => "#63e6be", Air: () => "#ffffff",
  Generic: () => "#adb5bd", Au: () => "#d4a017", Ag: () => "#c0c0c0", Ti: () => "#7d8597", Cr: () => "#6c757d", Pd: () => "#8d99ae", Pt: () => "#a5a5a5" };
/* Composition-graded layer (one row; the engine computes it as `steps` sub-layers) */
function isGradedLayer(L) { return !!(L && L.kind !== "group" && L.grade && L.index_mode !== "fixed" && +L.grade.steps >= 1 && S.matByKey[L.material]?.x_label); }
function gradeEnd(L) { const g = L.grade || {}; return Object.assign({}, L, { x: g.x_bottom ?? L.x, y: g.y_bottom ?? L.y, grade: null }); }
/* CSS background for a layer: a vertical gradient for a graded layer */
function layerFill(L) { return isGradedLayer(L) ? `linear-gradient(to bottom, ${layerColor(Object.assign({}, L, { grade: null }))}, ${layerColor(gradeEnd(L))})` : layerColor(L); }
function layerColor(L) {
  if (L.color) return L.color;
  if (L.layer_type === "active") return "#e03131";
  const f = MAT_COLORS[L.material]; return f ? f(L.x || 0, L.y || 0) : "#adb5bd";
}
/* Chemical formula for a layer's composition; alloy end points collapse to the binary / ternary
   (AlGaAs x=0 -> GaAs, x=1 -> AlAs, InGaAsP y=0 -> InP, ...). */
const EPS_X = 5e-4;
function fx(v) { const s = (+v).toFixed(3); return s.endsWith("0") ? s.slice(0, -1) : s; }
function matFormula(material, x, y) {
  x = +x || 0; y = +y || 0;
  const is0 = (v) => Math.abs(v) < EPS_X, is1 = (v, e = 1) => Math.abs(v - e) < EPS_X;
  // standard notation with both fractions: Al0.90Ga0.10As
  const tern = (a, b, rest, v) => (is0(v) ? `${b}${rest}` : is1(v) ? `${a}${rest}` : `${a}${fx(v)}${b}${fx(1 - v)}${rest}`);
  switch (material) {
    case "AlGaAs": case "AlGaAs_Gehrsitz": return tern("Al", "Ga", "As", x);
    case "InGaAs": return tern("In", "Ga", "As", x);
    case "AlGaN": return tern("Al", "Ga", "N", x);
    case "InGaN": return tern("In", "Ga", "N", x);
    case "AlInN": return tern("Al", "In", "N", x);
    case "AlInN_Miyoshi": return "Al0.836In0.164N";
    case "GaN_Miyoshi": return "GaN";
    case "AlGaInP": case "AlGaInP_Adachi":
      return is0(x) ? "Ga0.51In0.49P" : is1(x, 0.51) ? "Al0.51In0.49P" : `Al${fx(x)}Ga${fx(0.51 - x)}In0.49P`;
    case "InGaAsP":                                            // lattice matched to InP, Ga = y/2.197
      return is0(y = x) ? "InP" : is1(y) ? "In0.53Ga0.47As" : `In${fx(1 - y / 2.197)}Ga${fx(y / 2.197)}As${fx(y)}P${fx(1 - y)}`;
    case "InGaAsP_xy": {                                       // In(1-x)Ga(x)As(y)P(1-y)
      const grp3 = is0(x) ? "In" : is1(x) ? "Ga" : `In${fx(1 - x)}Ga${fx(x)}`;
      const grp5 = is0(y) ? "P" : is1(y) ? "As" : `As${fx(y)}P${fx(1 - y)}`;
      return grp3 + grp5;
    }
    case "AlGaAsSb": {                                         // AlxGa(1-x)As(y)Sb(1-y), y lattice matched to InP
      const aAs = x * 5.6611 + (1 - x) * 5.6533, aSb = x * 6.1355 + (1 - x) * 6.0959, yy = y > 0 ? y : (aSb - 5.8688) / (aSb - aAs);
      return `${is1(x) ? "Al" : is0(x) ? "Ga" : `Al${fx(x)}Ga${fx(1 - x)}`}As${fx(yy)}Sb${fx(1 - yy)}`;
    }
    case "InAlGaAs":                                           // (Al0.48In0.52As)_X (Ga0.47In0.53As)_(1-X)
      return is1(x) ? "Al0.48In0.52As" : is0(x) ? "In0.53Ga0.47As" : `In${fx(0.52 * x + 0.53 * (1 - x))}Al${fx(0.48 * x)}Ga${fx(0.47 * (1 - x))}As`;
    default: return null;
  }
}
const MODEL_TAG = { AlGaAs_Gehrsitz: "Gehrsitz", AlGaInP_Adachi: "Adachi" };
// escaped HTML with alloy compositions subscripted: Al0.90Ga0.10As -> Al<sub>0.90</sub>Ga<sub>0.10</sub>As
const ALLOY_RE = /([A-Z][a-z]?)(\d*\.\d+)/g;
// dielectric compounds written with integer subscripts (SiO2 -> SiO<sub>2</sub>); a fixed list, so layer names like QW1 are left alone
const COMPOUND_RE = /\b(SiO2|Si3N4|Ta2O5|TiO2|HfO2|Nb2O5|Al2O3|Ga2O3|ZrO2|MgF2|CaF2|Y2O3|Sc2O3)\b/g;
function subHTML(s) { return esc(s).replace(/\)(\d*\.\d+)(?=[A-Z])/g, ")<sub>$1</sub>").replace(ALLOY_RE, "$1<sub>$2</sub>").replace(COMPOUND_RE, (m) => m.replace(/(\d+)/g, "<sub>$1</sub>")); }
// the same for SVG text (lowered, smaller tspans; works in every SVG renderer)
function subSVG(s) {
  const t = (c) => `<tspan dy="3.5" font-size="0.75em">${c}</tspan><tspan dy="-3.5">\u200b</tspan>`;
  return esc(s).replace(ALLOY_RE, (m, el, c) => el + t(c)).replace(COMPOUND_RE, (m) => m.replace(/(\d+)/g, (d) => t(d)));
}
// material labels such as AlxGa1-xAs with Unicode subscripts (AlₓGa₁₋ₓAs), for <option> text that cannot hold HTML
const LABEL_RE = /([A-Z][a-z]?)(x|y|\d*\.?\d+-x|\d*\.?\d+)(?=[A-Z()\]\s\/,]|$)/g;
const UNI_SUB = { 0: "₀", 1: "₁", 2: "₂", 3: "₃", 4: "₄", 5: "₅", 6: "₆", 7: "₇", 8: "₈", 9: "₉", "-": "₋", x: "ₓ", y: "ᵧ" };
function uniLabel(s) { return String(s).replace(LABEL_RE, (m, el, c) => el + [...c].map((ch) => UNI_SUB[ch] ?? ch).join("")); }
// <sub>..</sub> in a label as Unicode subscripts, for <option> text (letters without a Unicode subscript stay plain)
const UNI_SUB_ALL = Object.assign({}, UNI_SUB, { a: "ₐ", e: "ₑ", h: "ₕ", i: "ᵢ", j: "ⱼ", k: "ₖ", l: "ₗ", m: "ₘ", n: "ₙ", o: "ₒ", p: "ₚ", r: "ᵣ", s: "ₛ", t: "ₜ", u: "ᵤ", v: "ᵥ", "+": "₊", "(": "₍", ")": "₎" });
function htmlToUni(s) {
  return String(s).replace(/<sub>(.*?)<\/sub>/g, (m, c) => ([...c].every((ch) => UNI_SUB_ALL[ch]) ? [...c].map((ch) => UNI_SUB_ALL[ch]).join("") : c)).replace(/<[^>]+>/g, "");
}
// engine text (labels, references, warnings) as HTML: alloy and compound subscripts, x_ab -> x<sub>ab</sub>, ^n -> <sup>n</sup>
function richText(s) {
  return subHTML(String(s ?? "")).replace(/([A-Za-zαβγδεηκλτνωΓ])_\{?([A-Za-z0-9]+(?:,[A-Za-z0-9]+)*)\}?/g, "$1<sub>$2</sub>").replace(/\^(−?-?\d+)/g, "<sup>$1</sup>");
}
function labelHTML(s) { return esc(s).replace(LABEL_RE, (m, el, c) => `${el}<sub>${c.replace("-", "−")}</sub>`); }
function matText(L) {
  if (isGradedLayer(L)) {
    const E = gradeEnd(L); const f0 = matFormula(L.material, L.x, L.y) || L.material, f1 = matFormula(E.material, E.x, E.y) || L.material;
    return `${f0} → ${f1} grade${MODEL_TAG[L.material] ? ` [${MODEL_TAG[L.material]}]` : ""}${L.real_index_only ? " (k = 0)" : ""}`;
  }
  const f = matFormula(L.material, L.x, L.y);
  let t = f || L.material;
  if (f && MODEL_TAG[L.material]) t += ` [${MODEL_TAG[L.material]}]`;
  if (L.index_mode === "fixed") t += " (fixed)";
  else if (L.real_index_only) t += " (k = 0)";
  return t;
}
/* Is this layer name one the program made up (so it may follow composition changes)? */
function isAutoName(L) {
  const n = (L.name || "").trim();
  return !n || n === L.material || n === S.matByKey[L.material]?.label || n === matFormula(L.material, L.x, L.y);
}
function renderStack() {
  const el = $("#stack"); if (!S.design) return;
  if (VIEW.mode === "diagram") { renderDiagramView(); renderFoot(); return; }
  const info = S.nodeInfo?.nodes || [];
  let k = 0; const rows = [];
  const selKey = S.sel.join(",");
  const boundary = (L, key, label) => {
    const n = key === "top" ? S.nodeInfo?.top : S.nodeInfo?.substrate;
    rows.push(`<div class="row boundary ${selKey === key ? "sel" : ""}" data-path="${key}">
      <div class="nm"><span class="caret"></span><span class="sw" style="background:${layerColor(L)}"></span><span class="t">${subHTML(L.name)}</span> <span class="badge">${label}</span></div>
      <div class="mat">${subHTML(matText(L))}</div><div class="num">∞</div><div class="num">${n ? fmt(n.n, 4) : ""}</div></div>`);
  };
  boundary(S.design.top, "top", "top medium");
  const walk = (items, path, depth) => {
    items.forEach((it, i) => {
      const p = [...path, i]; const key = p.join(",");
      const pad = `style="padding-left:${10 + depth * 16}px"`;
      if (it.kind === "group") {
        const coll = S.collapsed.has(it._id);
        const k0 = k; const countLayers = (g) => g.children.reduce((a, c) => a + (c.kind === "group" ? countLayers(c) : 1), 0);
        const per = sumThick(it, k0, info);
        rows.push(`<div class="row group ${selKey === key ? "sel" : ""}" data-path="${key}" ${pad} title="${countLayers(it)} layer${countLayers(it) === 1 ? "" : "s"} per period, repeated ${it.repeats}×">
          <div class="nm"><span class="caret" data-toggle="${it._id}">${coll ? "▸" : "▾"}</span><span class="t">${subHTML(it.name)}</span>
          <span class="rep">× <input type="number" min="0" step="1" value="${it.repeats}" data-rep="${key}"></span>
          ${it.role !== "none" ? `<span class="badge role">${ROLES.find((r) => r[0] === it.role)?.[1] || it.role}</span>` : ""}${isGraded(it) ? `<span class="badge grade" title="${gradeTag(it)}">graded</span>` : ""}</div>
          <div class="num" title="period × repeats">${fmt(per * it.repeats, 4)}</div><div class="num"></div></div>`);
        if (!coll) walk(it.children, p, depth + 1); else k += countLeaves(it);
      } else {
        const ni = info[k++] || {};
        rows.push(`<div class="row ${selKey === key ? "sel" : ""}" data-path="${key}" ${pad}>
          <div class="nm"><span class="caret"></span><span class="sw" style="background:${layerFill(it)}"></span><span class="t">${subHTML(it.name)}</span>
          ${it.layer_type === "active" ? '<span class="badge active">active</span>' : ""}</div>
          <div class="mat">${subHTML(matText(it))}</div><div class="num">${fmt(ni.d, 4)}</div><div class="num">${fmt(ni.n, 4)}</div></div>`);
      }
    });
  };
  walk(S.design.stack, ["stack"], 0);
  boundary(S.design.substrate, "sub", "substrate");
  el.innerHTML = rows.join("");
  renderFoot();
}
function renderFoot() {
  const ni = S.nodeInfo;
  $("#stack-foot").innerHTML = ni ? `<span><b>${ni.n_layers}</b> layers</span><span>total <b>${fmt(ni.total_nm / 1000, 4)}</b> µm</span>
    ${S.analysis ? `<span>n<sub>eff</sub> <b>${fmt(S.analysis.results.n_eff, 5)}</b></span><span>g<sub>th</sub> <b>${fmt(S.analysis.results.g_th, 4)}</b> cm⁻¹</span>` : ""}` : "";
}
function countLeaves(g) { return g.children.reduce((a, c) => a + (c.kind === "group" ? countLeaves(c) : 1), 0); }
function sumThick(g, k0, info) {
  // physical thickness of ONE period of group g, whose first leaf has DFS index k0 in info
  let k = k0;
  const period = (grp) => grp.children.reduce((t, c) => {
    if (c.kind === "group") return t + period(c) * c.repeats;
    return t + (info[k++]?.d || 0);
  }, 0);
  return period(g);
}

$("#stack").addEventListener("click", (e) => {
  const tog = e.target.closest("[data-toggle]");
  if (tog) { const id = +tog.dataset.toggle; S.collapsed.has(id) ? S.collapsed.delete(id) : S.collapsed.add(id); renderStack(); return; }
  if (e.target.matches("input")) return;
  const row = e.target.closest(".row"); if (!row) return;
  S.sel = row.dataset.path.split(",").map((v) => (/^\d+$/.test(v) ? +v : v));
  renderStack(); renderProps();
});
$("#stack").addEventListener("change", (e) => {
  if (!e.target.dataset.rep) return;
  const path = e.target.dataset.rep.split(",").map((v) => (/^\d+$/.test(v) ? +v : v));
  const g = getAt(path); g.repeats = Math.max(0, parseInt(e.target.value) || 0); changed();
});

function stackAction(act, payload) {
  const path = S.sel; const inStack = path[0] === "stack" && path.length > 1;
  const sel = inStack ? getAt(path) : null;
  const list = inStack ? parentList(path) : S.design.stack;
  const idx = inStack ? path[path.length - 1] : (path[0] === "top" ? -1 : S.design.stack.length - 1);
  const base = inStack ? path.slice(0, -1) : ["stack"];
  const insertAfter = (obj) => { tagIds([obj]); list.splice(idx + 1, 0, obj); S.sel = [...base, idx + 1]; };
  switch (act) {
    case "add-layer": {
      const tmpl = sel && sel.kind === "layer" ? stripIds(sel) : newLayer();
      insertAfter(newLayer(tmpl)); break;
    }
    case "add-group": insertAfter(newGroup()); break;
    case "insert": insertAfter(payload); break;
    case "dup": if (!sel) return; insertAfter(stripIds(sel)); break;
    case "del": if (!sel) return; list.splice(idx, 1); S.sel = list.length ? [...base, Math.min(idx, list.length - 1)] : (base.length > 1 ? base : ["top"]); break;
    case "up": if (!sel || idx === 0) return; [list[idx - 1], list[idx]] = [list[idx], list[idx - 1]]; S.sel = [...base, idx - 1]; break;
    case "down": if (!sel || idx >= list.length - 1) return; [list[idx + 1], list[idx]] = [list[idx], list[idx + 1]]; S.sel = [...base, idx + 1]; break;
    case "indent": {
      if (!sel || idx === 0 || list[idx - 1].kind !== "group") { toast("Select an item directly below a group to move it into that group."); return; }
      const g = list[idx - 1]; list.splice(idx, 1); g.children.push(sel); S.collapsed.delete(g._id);
      S.sel = [...base, idx - 1, g.children.length - 1]; break;
    }
    case "outdent": {
      if (!sel || base.length < 2) return;
      const gpath = base; const glist = parentList(gpath); const gidx = gpath[gpath.length - 1];
      list.splice(idx, 1); glist.splice(gidx + 1, 0, sel); S.sel = [...gpath.slice(0, -1), gidx + 1]; break;
    }
    default: return;
  }
  changed();
}
$$(".stack-tools [data-act]").forEach((b) => b.addEventListener("click", () => stackAction(b.dataset.act)));

/* ------------------------------------------------------------------ properties */
function matOptions(cur) {
  const cats = {};
  S.materials.forEach((m) => (cats[m.category] = cats[m.category] || []).push(m));
  return Object.entries(cats).map(([c, ms]) => `<optgroup label="${esc(c)}">${ms.map((m) =>
    `<option value="${m.key}" ${m.key === cur ? "selected" : ""}>${esc(uniLabel(m.label))}</option>`).join("")}</optgroup>`).join("");
}
function renderProps() {
  if (window.selHighlight) setTimeout(selHighlight, 0);
  const el = $("#props"); const it = S.design && getAt(S.sel);
  if (!it) { el.innerHTML = '<div class="empty">Select a layer or group.</div>'; $("#props-title").textContent = "Properties"; return; }
  const isBoundary = S.sel[0] !== "stack";
  if (it.kind === "group") {
    $("#props-title").textContent = "Group";
    el.innerHTML = `<div class="form">
      <label>Name</label><input type="text" data-f="name" value="${esc(it.name)}">
      <label>Repetitions</label><div class="pair"><input type="number" min="0" step="1" data-f="repeats" value="${it.repeats}"><span class="hint">number of periods (quantum wells, superlattice pairs)</span></div>
      <label>Role</label><select data-f="role">${ROLES.map(([v, l]) => `<option value="${v}" ${v === it.role ? "selected" : ""}>${l}</option>`).join("")}</select>
      <div class="full hint">Layers inside a group are listed top → bottom.</div>
      ${gradingForm(it)}
    </div>`;
  } else {
    $("#props-title").textContent = isBoundary ? (S.sel[0] === "top" ? "Top medium (semi-infinite)" : "Substrate (bottom, semi-infinite)") : "Layer";
    const m = S.matByKey[it.material] || {};
    const ni = nodeValue(S.sel);
    const canFca = !isBoundary && (it.layer_type === "n-type" || it.layer_type === "p-type");
    const useFca = canFca && it.absorption_mode === "doping";
    el.innerHTML = `<div class="form">
      <label>Name</label><input type="text" data-f="name" value="${esc(it.name)}">
      <label>Material</label><select data-f="material">${matOptions(it.material)}</select>
      ${m.x_label ? `<label>${esc(m.x_label)}${isGradedLayer(it) ? " (top)" : ""}</label><div class="pair"><input type="number" step="0.01" min="${m.x_range?.[0] ?? 0}" max="${m.x_range?.[1] ?? 1}" data-f="x" value="${it.x}">${ni?.eg ? `<span class="hint">E<sub>g</sub>(Γ) = ${fmt(ni?.grade ? ni.grade.eg_top : ni.eg, 4)} eV (${fmt(1239.842 / (ni?.grade ? ni.grade.eg_top : ni.eg), 4)} nm)</span>` : ""}</div>` : ""}
      ${m.y_label ? `<label>${esc(m.y_label)}${isGradedLayer(it) ? " (top)" : ""}</label><input type="number" step="0.01" data-f="y" value="${it.y}">` : ""}
      ${!isBoundary && m.x_label && it.index_mode !== "fixed" ? gradeForm(it, m, ni) : ""}
      <label>Index source</label>${it.material === "Generic" ? '<div class="hint">Fixed n, k (Generic has no material model)</div>' : `<div class="seg" data-seg="index_mode"><button data-v="model" class="${it.index_mode === "model" ? "on" : ""}">Material model</button><button data-v="fixed" class="${it.index_mode === "fixed" ? "on" : ""}">Fixed n, k</button></div>`}
      ${it.index_mode === "fixed" ? `<label>n (real)</label><input type="number" step="0.0001" data-f="n_real" value="${it.n_real}">` :
        `<label>n at λ<sub>design</sub></label><div class="hint">${ni ? `${fmt(ni.n, 6)} + ${fmt(ni.k, 3)} i` : "—"}</div>
        <label>Real index only</label><div class="pair"><input type="checkbox" data-f="real_index_only" ${it.real_index_only ? "checked" : ""}><span class="hint">ignore the material's k (set k = 0); enter your own loss as α or k below</span></div>`}
      <label>k (added)</label><div class="pair"><input type="number" step="0.0001" data-f="n_imag" value="${it.n_imag}"><span class="hint">extinction coeff., &gt;0 = loss</span></div>
      ${isBoundary ? "" : `<label>Thickness</label><div class="pair"><input type="number" step="any" data-f="thickness" value="${it.thickness}">
        <div class="seg" data-seg="thickness_unit"><button data-v="nm" class="${it.thickness_unit === "nm" ? "on" : ""}">nm</button><button data-v="waves" class="${it.thickness_unit === "waves" ? "on" : ""}">waves</button></div></div>
        <label></label><div class="hint">${ni ? `= ${fmt(ni.d, 6)} nm physical, ${fmt(ni.n * ni.d / S.design.design_wavelength, 5)} λ optical` : ""}</div>`}
      <label>Layer type</label><select data-f="layer_type">${LAYER_TYPES.map(([v, l]) => `<option value="${v}" ${v === it.layer_type ? "selected" : ""}>${l}</option>`).join("")}</select>
      <label>Doping</label><div class="pair"><input type="text" inputmode="decimal" data-f="doping" data-num="1" style="width:110px" value="${it.doping ? (+it.doping).toExponential(2).replace("e+", "e") : 0}"><span class="hint">cm⁻³${useFca ? (ni?.fca?.family === "N" && it.layer_type === "p-type" ? " — Mg concentration (absorption scales with Mg, not holes)" : "") : (canFca ? " (sets α only with “From doping” below)" : " (recorded only)")}</span></div>
      ${canFca ? `<label>Absorption α</label><div class="seg" data-seg="absorption_mode"><button data-v="manual" class="${useFca ? "" : "on"}">Manual</button><button data-v="doping" class="${useFca ? "on" : ""}">From doping</button></div>` : ""}
      ${useFca && (ni?.fca?.variants || []).length > 1 ? `<label>Model</label><select data-f="fca_model">${ni.fca.variants.map(([v, l], i) => `<option value="${v}" ${(it.fca_model || ni.fca.variants[0][0]) === v ? "selected" : ""}>${esc(l)}</option>`).join("")}</select>` : ""}
      ${useFca ? `<label>σ (${ni?.fca?.family === "N" && it.layer_type === "p-type" ? "per Mg" : it.layer_type === "p-type" ? "holes" : "electrons"})</label><div class="pair"><input type="text" inputmode="decimal" data-f="sigma_fc" style="width:110px" placeholder="${ni?.fca?.sigma ? (+ni.fca.sigma).toExponential(2).replace("e+", "e") : "none"}" value="${it.sigma_fc ? (+it.sigma_fc).toExponential(2).replace("e+", "e") : ""}"><span class="hint">cm² (blank = literature value)</span></div>
      <label></label><div class="hint">α = σ·N = <b>${ni ? fmt(ni.alpha, 4) : "—"}</b> cm⁻¹ at λ<sub>design</sub>${ni?.fca?.ref ? `<br>${esc(ni.fca.ref)}` : (it.sigma_fc ? "" : "<br>No literature model for this material; enter σ.")}</div>` :
        `<label>${canFca ? "" : "Absorption α"}</label><div class="pair"><input type="number" step="0.1" data-f="absorption" value="${it.absorption}"><span class="hint">cm⁻¹ (free-carrier etc.; ${it.layer_type === "active" ? "background loss; the threshold gain is added on top" : "&lt;0 = gain"})</span></div>`}
      ${m.reference ? `<div class="full hint">Model: ${esc(m.reference).replace(/\n/g, "<br>")}${m.notes ? " — " + esc(m.notes) : ""}</div>` : ""}
    </div>`;
  }
}
/* ---- composition-graded layer (layer option) */
function gradeForm(L, m, ni) {
  const on = isGradedLayer(L); const g = Object.assign({ x_bottom: L.x, y_bottom: L.y, steps: 5, profile: "linear" }, L.grade || {});
  const dis = on ? "" : "disabled";
  return `<label>Graded</label><div class="pair"><input type="checkbox" data-f="gr_on" ${on ? "checked" : ""}><span class="hint">composition changes from the top face to the bottom face of this layer</span></div>
    ${on ? `<label>${esc(m.x_label)} (bottom)</label><div class="pair"><input type="number" step="0.01" min="${m.x_range?.[0] ?? 0}" max="${m.x_range?.[1] ?? 1}" data-f="gr_x_bottom" value="${g.x_bottom}">${ni?.grade?.eg_bottom ? `<span class="hint">E<sub>g</sub>(Γ) = ${fmt(ni.grade.eg_bottom, 4)} eV (${fmt(1239.842 / ni.grade.eg_bottom, 4)} nm)</span>` : ""}</div>
    ${m.y_label ? `<label>${esc(m.y_label)} (bottom)</label><input type="number" step="0.01" data-f="gr_y_bottom" value="${g.y_bottom}">` : ""}
    <label>Profile</label><select data-f="gr_profile" ${dis}>${[["linear", "linear"], ["biparabolic", "bi-parabolic (S-shaped)"]].map(([v, l]) => `<option value="${v}" ${v === g.profile ? "selected" : ""}>${l}</option>`).join("")}</select>
    <label>Steps</label><div class="pair"><input type="number" min="1" max="100" step="1" data-f="gr_steps" value="${g.steps}" ${dis}><span class="hint">equal-thickness sub-layers used in the calculation${ni ? ` (${fmt(ni.d / Math.max(+g.steps, 1), 4)} nm each)` : ""}; n = ${ni?.grade ? `${fmt(ni.grade.n_top, 5)} (first step) → ${fmt(ni.grade.n_bottom, 5)} (last step)` : "—"}</span></div>` : ""}`;
}
/* ---- graded interfaces (group option) */
const GRADE_DEF = { profile: "none", thickness_nm: 20, steps: 10, keep_period: true };
function gradable(g) {
  if (!g || g.kind !== "group" || g.children.length < 2 || g.children.some((c) => c.kind === "group")) return false;
  const m = g.children.length;
  return g.children.some((A, i) => { const B = g.children[(i + 1) % m];
    return A.material === B.material && A.index_mode === "model" && B.index_mode === "model" && !!S.matByKey[A.material]?.x_label; });
}
function isGraded(g) { return !!(g && g.grading && g.grading.profile && g.grading.profile !== "none" && +g.grading.thickness_nm > 0 && gradable(g)); }
function gradeTag(g) { return isGraded(g) ? `${fmt(+g.grading.thickness_nm, 3)} nm ${g.grading.profile === "biparabolic" ? "bi-parabolic" : "linear"} grade` : ""; }
function gradingForm(g) {
  if (!gradable(g)) return "";
  const G = Object.assign({}, GRADE_DEF, g.grading || {}); const on = G.profile !== "none";
  return `<div class="full sec-h">Graded interfaces</div>
      <label>Grading</label><select data-f="g_profile">${[["none", "abrupt (none)"], ["linear", "linear"], ["biparabolic", "bi-parabolic (S-shaped)"]].map(([v, l]) => `<option value="${v}" ${v === G.profile ? "selected" : ""}>${l}</option>`).join("")}</select>
      <label>Grade thickness</label><div class="pair"><input type="number" min="0" step="1" data-f="g_thickness_nm" value="${G.thickness_nm}" ${on ? "" : "disabled"}><span class="hint">nm per interface, centered on it</span></div>
      <label>Steps</label><div class="pair"><input type="number" min="1" max="100" step="1" data-f="g_steps" value="${G.steps}" ${on ? "" : "disabled"}><span class="hint">sub-layers per grade (${fmt(G.thickness_nm / Math.max(G.steps, 1), 3)} nm each)</span></div>
      <label>Keep optical thickness</label><div class="pair"><input type="checkbox" data-f="g_keep_period" ${G.keep_period ? "checked" : ""} ${on ? "" : "disabled"}><span class="hint">rescale the uniform parts so a period keeps its optical thickness</span></div>
      <div class="full hint">Every interface inside the group is graded, including those between periods; the group's outer faces stay abrupt. Composition follows the profile in equal-thickness steps; doping and absorption come from the nearer layer.</div>`;
}
function nodeValue(path) {
  if (!S.nodeInfo) return null;
  if (path[0] === "top") return Object.assign({ d: 0, eg: null }, S.nodeInfo.top);
  if (path[0] === "sub") return Object.assign({ d: 0, eg: null }, S.nodeInfo.substrate);
  // DFS index of this layer
  let k = 0, found = null;
  const walk = (items, p) => { items.forEach((it, i) => { const q = [...p, i]; if (it.kind === "group") walk(it.children, q); else { if (q.join(",") === path.join(",")) found = k; k++; } }); };
  walk(S.design.stack, ["stack"]);
  return found === null ? null : S.nodeInfo.nodes[found];
}
$("#props").addEventListener("change", (e) => {
  const f = e.target.dataset.f; if (!f) return;
  const it = getAt(S.sel);
  if (f.startsWith("gr_")) {                                  // composition grade of a layer
    const k = f.slice(3);
    if (k === "on") it.grade = e.target.checked ? { x_bottom: +it.x || 0, y_bottom: +it.y || 0, steps: 5, profile: "linear" } : null;
    else {
      const LIMG = { x_bottom: [+(e.target.min || 0), +(e.target.max || 1), "Composition at the bottom"], y_bottom: [0, 1, "Composition at the bottom"], steps: [1, 100, "Grade steps"] }[k];
      let v = e.target.value;
      if (LIMG) {
        const n = Number(String(v).trim());
        if (String(v).trim() === "" || !Number.isFinite(n) || n < LIMG[0] || n > LIMG[1] || (k === "steps" && !Number.isInteger(n))) {
          toast(`${LIMG[2]}: “${v || "blank"}” is not valid. Enter ${k === "steps" ? "a whole number" : "a number"} from ${LIMG[0]} to ${LIMG[1]}. Kept the previous value.`, true);
          renderProps(); return;
        }
        v = n;
      }
      it.grade = Object.assign({ x_bottom: +it.x || 0, y_bottom: +it.y || 0, steps: 5, profile: "linear" }, it.grade || {}, { [k]: v });
    }
    changed(); renderProps(); return;
  }
  if (f.startsWith("g_")) {                                   // grading settings of a group
    const k = f.slice(2); let v = e.target.type === "checkbox" ? e.target.checked : e.target.value;
    if (k === "thickness_nm") v = Math.max(0, parseFloat(v) || 0);
    if (k === "steps") v = Math.min(100, Math.max(1, parseInt(v) || 1));
    it.grading = Object.assign({}, GRADE_DEF, it.grading || {}, { [k]: v });
    changed(); renderProps(); return;
  }
  // numeric fields: refuse blank, non-numeric and out-of-range entries (the panel is redrawn with the old value)
  if (e.target.type === "number" || e.target.dataset.num) {
    const LIM = { thickness: [0, 1e6, "Thickness"], x: [+(e.target.min || 0), +(e.target.max || 1), "Composition x"], y: [0, 1, "Composition y"],
      n_real: [1e-6, 50, "Refractive index n"], n_imag: [-50, 50, "Extinction k"], absorption: [-1e7, 1e7, "Absorption α"],
      doping: [0, 1e22, "Doping"], repeats: [0, 2000, "Repeats"], g_thickness_nm: [0, 200, "Grading thickness"], g_steps: [1, 100, "Grading steps"] }[f];
    const raw = String(e.target.value).trim(); const n = Number(raw);
    const whole = f === "repeats" || f === "g_steps";
    if (LIM && (raw === "" || !Number.isFinite(n) || n < LIM[0] || n > LIM[1] || (whole && !Number.isInteger(n)))) {
      const why = f === "doping" && n < 0 ? " Doping is a concentration; choose n- or p-type with the Type selector." : "";
      toast(`${LIM[2]}: “${raw || "blank"}” is not valid. Enter ${whole ? "a whole number" : "a number"} from ${LIM[0]} to ${LIM[1]}.${why} Kept the previous value.`, true);
      renderProps(); return;
    }
  }
  let v = e.target.type === "checkbox" ? e.target.checked : e.target.value;
  if (e.target.dataset.num) v = parseFloat(v);
  if (f === "doping" && v > 0 && it.absorption_mode !== "doping" && (it.layer_type === "n-type" || it.layer_type === "p-type")) {
    const ni = nodeValue(S.sel);                                  // fill α from the literature model when one exists
    if (ni?.fca?.family) { it.absorption_mode = "doping"; toast("Absorption α now follows the doping (literature model). Choose “Manual” to type your own α."); }
  }
  if (f === "sigma_fc") { const t = String(v).trim(); v = t === "" ? null : (Math.abs(parseFloat(t)) || null); }
  if (e.target.type === "number") v = f === "repeats" ? Math.max(0, parseInt(v) || 0) : (parseFloat(v) || 0);
  if (f === "material" && v === "Generic" && it.index_mode !== "fixed") {   // keep the current index as the fixed value
    const ni = nodeValue(S.sel); it.index_mode = "fixed"; if (ni) it.n_real = +ni.n.toFixed(6);   // k stays the "added" k; absorption α is kept separately
  }
  if (f === "material") {
    const m = S.matByKey[v];
    if (m && it.layer_type !== "active" && ["dielectric", "metal", "oxide"].includes(m.default_type)) it.layer_type = m.default_type;
  }
  if (f === "thickness_unit") return;
  if (f === "material" || f === "x" || f === "y") {           // auto-named layers follow the composition
    const auto = isAutoName(it); it[f] = v;
    if (auto) it.name = matFormula(it.material, it.x, it.y) || it.material;
    changed(); return;
  }
  it[f] = v; changed();
});
$("#props").addEventListener("click", (e) => {
  const b = e.target.closest(".seg button"); if (!b) return;
  const f = b.parentElement.dataset.seg; const it = getAt(S.sel); const v = b.dataset.v;
  if (it[f] === v) {        // re-clicking "Material model" still clears a leftover fixed k
    if (f === "index_mode" && v === "model" && it.n_imag) { it.n_imag = 0; toast("Cleared the extra k; the material model now sets n and k"); changed(); }
    return;
  }
  if (f === "thickness_unit") {
    // keep the physical thickness when switching units
    const ni = nodeValue(S.sel); const lam = S.design.design_wavelength;
    if (ni && ni.d) it.thickness = v === "nm" ? +ni.d.toFixed(4) : +(ni.d * ni.n / lam).toFixed(6);
  }
  if (f === "index_mode" && v === "fixed") { const ni = nodeValue(S.sel); if (ni) it.n_real = +ni.n.toFixed(6); }
  if (f === "index_mode" && v === "model" && it.n_imag) { toast(`Cleared the fixed k = ${fmt(it.n_imag, 4)}; the material model now sets n and k`); it.n_imag = 0; }
  it[f] = v; changed();
});
$("#design-name").addEventListener("input", () => { S.design.name = $("#design-name").textContent.trim(); persist(); });
$("#design-notes").addEventListener("input", () => { if (S.design) { S.design.notes = $("#design-notes").value; persist(); } });
$("#design-notes").addEventListener("change", () => snapshot());
// Design Notes: shown formatted (alloy and compound subscripts, ^n superscripts); click or Edit for the plain text
function notesView() {
  const v = $("#notes-view"); if (!v) return;
  const t = $("#design-notes").value;
  v.innerHTML = t.trim() ? subHTML(t).replace(/\^(−?-?\d+)/g, "<sup>$1</sup>").replace(/\blambda\b/g, "λ").replace(/(\d) um\b/g, "$1 µm") : '<span class="hint">No notes yet. Click Edit to add some.</span>';
}
function notesEdit(on) {
  if (notesEdit.busy) return;                            // hiding the focused textarea fires its blur: no re-entry
  notesEdit.busy = true;
  try { notesEditNow(on); } finally { notesEdit.busy = false; }
}
function notesEditNow(on) {
  $("#design-notes").style.display = on ? "" : "none"; $("#notes-view").style.display = on ? "none" : "";
  $("#notes-edit").textContent = on ? "Done" : "Edit";
  if (on) $("#design-notes").focus(); else notesView();
}
$("#notes-edit").addEventListener("click", () => notesEdit($("#design-notes").style.display === "none"));
$("#notes-view").addEventListener("click", () => { if (!getSelection().toString()) notesEdit(true); });
$("#design-notes").addEventListener("blur", (e) => { if (e.relatedTarget !== $("#notes-edit")) notesEdit(false); });
$("#design-temp").addEventListener("change", (e) => {
  e.target.dataset.good = String(S.design.temperature);
  const v = readNum(e.target, { min: -273.15, minEx: true, max: 1000, label: "Temperature", unit: "°C" });
  if (v === S.design.temperature) return;
  S.design.temperature = v; changed();
  if (v < -73 || v > 227) toast(`T = ${v} °C is outside 200–500 K, where the temperature-dependent index models are fitted; results there are extrapolated.`, true);
});
$("#design-lambda").addEventListener("change", (e) => {
  e.target.dataset.good = String(S.design.design_wavelength);
  const v = readNum(e.target, { min: 100, max: 20000, label: "Design wavelength", unit: "nm" });
  if (v === S.design.design_wavelength) return;
  S.design.design_wavelength = v; changed();
});


// remember each plot's axis ranges after every full redraw, for the Reset button
// Plot text: Unicode super/subscript characters (cm⁻¹, 10¹⁸, λ₀) come from mixed fallback fonts in the plot's SVG text
// and look uneven, so every title, axis title and legend name is converted to Plotly's <sup>/<sub> markup
const SUP_MAP = { "⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4", "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9", "⁻": "−", "⁺": "+" };
const SUB_MAP = { "₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4", "₅": "5", "₆": "6", "₇": "7", "₈": "8", "₉": "9", "₋": "−", "ₓ": "x", "ᵢ": "i", "ₜ": "t", "ₕ": "h", "ₛ": "s", "ₘ": "m" };
function plotText(s) {
  return String(s).replace(/[⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺]+/g, (m) => `<sup>${[...m].map((c) => SUP_MAP[c]).join("")}</sup>`)
    .replace(/[₀₁₂₃₄₅₆₇₈₉₋ₓᵢₜₕₛₘ]+/g, (m) => `<sub>${[...m].map((c) => SUB_MAP[c]).join("")}</sub>`);
}
function plotTextDeep(o, key) {
  if (typeof o === "string") return key === "text" || key === "name" || key === "title" ? plotText(o) : o;
  if (Array.isArray(o)) return key === "data" ? o.map((t) => plotTextDeep(t)) : o;
  if (o && typeof o === "object" && !(o instanceof HTMLElement)) {
    const r = {}; for (const [k, v] of Object.entries(o)) r[k] = (k === "x" || k === "y" || k === "z") ? v : plotTextDeep(v, k);
    return r;
  }
  return o;
}
const _plotlyReact = Plotly.react;
Plotly.react = function (el, ...args) {
  if (args.length) args[0] = plotTextDeep(args[0], "data");
  if (args.length > 1) args[1] = plotTextDeep(args[1]);
  const [data, layout, config] = args;
  try { el._last = { data, layout: JSON.stringify(layout || {}), config }; } catch (_) { /* */ }
  return Promise.resolve(_plotlyReact.call(Plotly, el, ...args)).then((gd) => {
    const g = gd || el, L = g._fullLayout || {}; const home = {};
    for (const ax of Object.keys(L).filter((a) => /^[xy]axis\d*$/.test(a))) if (L[ax] && Array.isArray(L[ax].range)) home[ax] = L[ax].range.slice();
    g._home = home;
    if (g._autoLegend) placeLegend(g);
    return g;
  });
};
// legend inside the axes, in the corner where it covers the fewest data points
function placeLegend(el) {
  const L = el._fullLayout; if (!L || !L.showlegend) return;
  const lg = el.querySelector(".legend"); if (!lg) return;
  const bb = lg.getBBox ? lg.getBBox() : null; const xa = L.xaxis, ya = L.yaxis; if (!bb || !xa || !ya) return;
  // work in pixels; the legend box is padded so a curve running along its edge also counts as covered
  const W = xa._length, Hh = ya._length, PAD = 10;
  const px = (ax, v, len) => { const r = ax.range; const t = ax.type === "log" ? Math.log10(Math.max(v, 1e-300)) : v; return (t - r[0]) / (r[1] - r[0]) * len; };
  const corners = [["right", "top", 0.99, 0.98], ["left", "top", 0.01, 0.98], ["right", "bottom", 0.99, 0.02], ["left", "bottom", 0.01, 0.02]];
  // polylines of every visible trace, in plot pixels (y up)
  const lines = [];
  for (const tr of el.data || []) {
    if (tr.visible === false || tr.visible === "legendonly" || !tr.x || !tr.y) continue;
    const yax = tr.yaxis === "y2" ? L.yaxis2 : ya; if (!yax) continue;
    const step = Math.max(1, Math.floor(tr.x.length / 2000)); const pts = [];
    for (let i = 0; i < tr.x.length; i += step) {
      const v = tr.y[i]; if (v == null || !Number.isFinite(+v)) { pts.push(null); continue; }
      pts.push([px(xa, +tr.x[i], W), px(yax, +v, Hh)]);
    }
    lines.push(pts);
  }
  let best = null;
  for (const [xan, yan, x, y] of corners) {
    const bw = bb.width, bh = bb.height;
    const x0 = (xan === "right" ? x * W - bw : x * W) - PAD, x1 = x0 + bw + 2 * PAD;
    const y0 = (yan === "top" ? y * Hh - bh : y * Hh) - PAD, y1 = y0 + bh + 2 * PAD;
    const inside = (p) => p[0] >= x0 && p[0] <= x1 && p[1] >= y0 && p[1] <= y1;
    let n = 0;   // length (px) of curve inside the padded box, plus a little for each point
    for (const pts of lines) for (let i = 0; i < pts.length; i++) {
      const p = pts[i]; if (!p) continue;
      if (inside(p)) n += 3;
      const q = pts[i + 1]; if (!q) continue;
      const len = Math.hypot(q[0] - p[0], q[1] - p[1]); const k = Math.min(200, Math.ceil(len / 2));
      if (k <= 1) { if (inside(p)) n += len; continue; }
      for (let j = 0; j < k; j++) { const t = (j + 0.5) / k; if (inside([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])])) n += len / k; }
    }
    if (!best || n < best.n - 1e-6) best = { n, xan, yan, x, y };
    if (n === 0) break;
  }
  const cur = L.legend;
  if (!best) return;
  // every corner hides a real stretch of curve (dense phase plots): put the legend under the plot instead
  if (best.n > 40) {
    if (cur.yref === "container") return;
    const h = bb.height + 12;
    plotQueue(el, () => Plotly.relayout(el, { "legend.xref": "paper", "legend.x": 0, "legend.xanchor": "left", "legend.yref": "container", "legend.y": 0.01, "legend.yanchor": "bottom",
      "margin.b": (L.margin?.b || 50) + h }));
    return;
  }
  if (cur.xanchor !== best.xan || cur.yanchor !== best.yan)
    plotQueue(el, () => Plotly.relayout(el, { "legend.x": best.x, "legend.xanchor": best.xan, "legend.y": best.y, "legend.yanchor": best.yan }));
}
// wrap long legend text at about `width` characters (Plotly legends do not wrap on their own)
function wrapLegend(html, width = 34) {
  html = html.replace(/ = /g, "&nbsp;=&nbsp;");          // keep "λ0 = 980 nm" on one line
  html = html.replace(/(\d) nm/g, "$1&nbsp;nm");
  return html.split("<br>").map((line) => {
    const words = line.split(" "); const out = []; let cur = "";
    const vis = (s) => s.replace(/<[^>]+>/g, "").replace(/&[a-z]+;/g, "x").length;
    for (const w of words) { if (cur && vis(cur) + 1 + vis(w) > width) { out.push(cur); cur = w; } else cur = cur ? cur + " " + w : w; }
    if (cur) out.push(cur); return out.join("<br>");
  }).join("<br>");
}
// alloy formula with subscripted compositions: Al0.90Ga0.10As -> Al<sub>0.90</sub>Ga<sub>0.10</sub>As
function subFormula(f) { return String(f).replace(/([A-Za-z])(\d*\.\d+|\d+)/g, "$1<sub>$2</sub>"); }
// run relayouts on one plot one after another
function plotQueue(el, fn) { el._q = (el._q || Promise.resolve()).then(fn).catch((e) => console.warn(e)); return el._q; }
window.plotQueue = plotQueue;
const PLOT_FONT = { family: "Inter, Arial, sans-serif", size: 13, color: "#18202b" };
const PLOT_CONFIG = { responsive: true, displaylogo: false, doubleClick: false, toImageButtonOptions: { format: "png", scale: 4, filename: "eel_plot" },
  modeBarButtonsToRemove: ["lasso2d", "select2d"], displayModeBar: false };   // labeled toolbar above each plot instead (stackviz.js)
const xmap = (z) => ($("#f-units").value === "um" ? z / 1000 : z);   // z is the depth from the top of the stack
const AXIS = { zeroline: false, showline: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5" };
function plotField() {
  const P = S.profile, el = $("#plot-field"), A = S.analysis;
  renderKpis();                       // before plotting, so the plot gets its final height
  if (!P) { Plotly.purge(el); return; }
  const show = A ? $("#f-show").value : "n", units = $("#f-units").value === "um" ? "µm" : "nm";
  const tot = P.total_thickness, out = Math.max(0.35 * tot, 400);
  const fname = A && A.results.polarization === "TM" ? "|H|²" : "|E|²";
  const traces = [], nz = [-1500, 0, ...P.z.slice(2, -2), tot, tot + 1500], nn = P.n;
  if (show !== "I") traces.push({ x: nz.map(xmap), y: nn, name: "Refractive index n", type: "scatter", mode: "lines", line: { color: "#1f5fae", width: 1.6 },
    yaxis: show === "both" ? "y2" : "y", hovertemplate: "n = %{y:.5f}<extra></extra>" });
  if (show !== "n") traces.push({ x: A.field.z.map(xmap), y: A.field.I, name: `${fname} of ${A.results.polarization}${UNI_SUB[A.results.mode_index]}`, type: "scatter", mode: "lines",
    line: { color: "#d9480f", width: 2 }, hovertemplate: `${fname} = %{y:.4g}<extra></extra>` });
  const shapes = P.layers.filter((L) => L.type === "active").map((L) => ({ type: "rect", xref: "x", yref: "paper", x0: xmap(L.z0), x1: xmap(L.z1), y0: 0, y1: 1,
    fillcolor: "rgba(224,49,49,0.18)", line: { width: 0 }, layer: "below" }));
  // index range: the layers and the substrate; an outer medium far below them (air) runs off the bottom
  const core = nn.slice(2).filter(Number.isFinite), lo = Math.min(...core), hi = Math.max(...core), sp = Math.max(hi - lo, 0.02);
  const nRange = [lo - 0.08 * sp, hi + 0.08 * sp];
  const nAx = { ...AXIS, title: { text: "Refractive index n", font: { color: "#1f5fae" } }, tickfont: { color: "#1f5fae" }, range: nRange };
  const layout = { font: PLOT_FONT, margin: { l: 70, r: 74, t: 34, b: 56 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: true,
    xaxis: { ...AXIS, mirror: true, title: { text: `Depth from the top of the stack (${units})` }, range: [xmap(-out), xmap(tot + out)] },
    yaxis: show === "n" ? { ...nAx, mirror: true } : { ...AXIS, mirror: show !== "both", title: { text: `${fname} (peak = 1)` }, range: [0, 1.05] },
    // legend between the bar and the axes, so it never covers the curves (also in exported figures)
    legend: { orientation: "h", xref: "paper", x: 1, xanchor: "right", yref: "paper", y: 1.01, yanchor: "bottom", bgcolor: "rgba(0,0,0,0)" } };
  if (show === "both") layout.yaxis2 = { ...nAx, overlaying: "y", side: "right", showgrid: false };
  S.fieldShapes = shapes; layout.shapes = shapes.concat(selShapes(P)); el._selKey = JSON.stringify(layout.shapes);
  Plotly.react(el, traces, layout, PLOT_CONFIG);
}
["#f-show", "#f-units"].forEach((s) => $(s).addEventListener("change", plotField));
// faint blue band on the Field plot over the item open in the layer editor (every repeat of it)

function selShapes(P) {
  const open = typeof ED === "undefined" || !ED.float || ED.open;
  if (!open || !P || !S.design || !S.sel) return [];
  const sel = S.sel, key = sel.join("/"), out = [];
  const band = (a, b) => out.push({ type: "rect", xref: "x", yref: "paper", x0: Math.min(a, b), x1: Math.max(a, b), y0: 0, y1: 1,
    fillcolor: "rgba(28,126,214,0.20)", line: { width: 1, color: "rgba(28,126,214,0.55)" }, layer: "below" });
  if (sel[0] === "top") { band(xmap(-1500), xmap(0)); return out; }
  if (sel[0] === "sub") { band(xmap(P.total_thickness), xmap(P.total_thickness + 1500)); return out; }
  // tree path of every layer item, by its depth-first index; the engine tags each calculated layer with
  // that index ("node"), so graded groups and graded layers (several calculated layers per item) map correctly
  const nodePath = [];
  const walk = (items, pre) => items.forEach((it, i) => {
    const q = [...pre, i];
    if (it.kind === "group") walk(it.children, q); else nodePath.push(q.join("/"));
  });
  walk(S.design.stack, ["stack"]);
  let run = null;                                   // merge neighboring selected layers into one band
  P.layers.forEach((L, j) => {
    const pth = nodePath[L.node] ?? "";
    const hit = pth !== "" && (pth === key || pth.startsWith(key + "/"));
    if (hit) run = run ? [run[0], L.z1] : [L.z0, L.z1];
    if ((!hit || j === P.layers.length - 1) && run) { band(xmap(run[0]), xmap(run[1])); run = null; }
  });
  return out;
}
function selHighlight() {
  const el = $("#plot-field"); if (!el || !el.data || !S.profile) return;
  const shapes = (S.fieldShapes || []).concat(selShapes(S.profile));
  const key = JSON.stringify(shapes); if (el._selKey === key) return; el._selKey = key;
  plotQueue(el, () => Plotly.relayout(el, { shapes }));
}
window.selHighlight = selHighlight;

window.selHighlight = selHighlight;
// keep plots fitted to their boxes when the layout around them changes (tabs, KPI rows, window size)
if (window.ResizeObserver) {
  const ro = new ResizeObserver((entries) => entries.forEach((en) => {
    const el = en.target; if (!(el.data && el.offsetParent)) return;
    Plotly.Plots.resize(el);
    // the best legend spot depends on the plot's size (browser zoom, window size): look again once resizing settles
    if (el._autoLegend) {
      clearTimeout(el._legTimer);
      el._legTimer = setTimeout(() => {
        if (!el.offsetParent || !el._fullLayout) return;
        if (el._fullLayout.legend && el._fullLayout.legend.yref === "container" && el._last) {
          Plotly.react(el, el._last.data, JSON.parse(el._last.layout), el._last.config);
        } else placeLegend(el);
      }, 250);
    }
  }));
  PLOTS.forEach((sel) => ro.observe($(sel)));
}

function kpi(k, v, u = "") { return `<div class="kpi"><div class="k">${k}</div><div class="v">${v}<span class="u">${u}</span></div></div>`; }

function renderKpis() {
  const el = $("#field-summary"), A = S.analysis;
  if (!A) { el.innerHTML = `<div class="note">${richText(S.error || "")}</div>`; return; }
  const r = A.results, t = r.active_model && r.active_model.threshold;
  el.innerHTML = [kpi("Effective index n<sub>eff</sub>", fmt(r.n_eff, 4)), kpi("Confinement Γ (all wells)", fmt(100 * r.gamma, 2), "%"),
    kpi("Losses α<sub>i</sub> / α<sub>m</sub>", `${fmt(r.alpha_i, 2)} / ${fmt(r.alpha_m, 2)}`, "cm⁻¹"), kpi("Threshold gain g<sub>th</sub>", fmt(r.g_th, 2), "cm⁻¹"),
    kpi("Differential efficiency η<sub>d</sub>", fmt(100 * r.eta_d, 2), "%"),
    ...(t && t.I_th_mA ? [kpi("Threshold current I<sub>th</sub>", fmt(t.I_th_mA, 2), "mA"), kpi("J<sub>th</sub> (reaching the wells)", fmt(t.J_th, 2), "A/cm²")] : [])].join("");
}
const RES = [
  ["Mode"],
  ["Effective index n<sub>eff</sub>", "n_eff", "", "multilayer slab, exact transfer matrices", "Coldren App. 3; checked against the exact symmetric slab"],
  ["Group index n<sub>g</sub>", "n_g", "", "n<sub>eff</sub> − λ dn<sub>eff</sub>/dλ, with material dispersion", "Coldren Sec. 3.4"],
  ["Confinement factor Γ (modal gain per material gain)", "gamma", "", "change of modal gain when all wells get a small gain", "Coldren Eq. 6.22"],
  ["Plain overlap with the wells", "overlap_active", "", "share of the field intensity in the wells (weighted by 1/n² for TM)", "Coldren Sec. 6.2"],
  ["Losses"],
  ["Absorption in the layers", "alpha_absorption", "cm⁻¹", "from each layer's α, k or doping; split by layer below", "layer data; doping models cited in the layer editor"],
  ["Leakage into the outer media", "alpha_leakage", "cm⁻¹", "imaginary part of n<sub>eff</sub> of the leaky mode", "this solver; checked against the outward energy flux"],
  ["Extra modal loss (entered)", "alpha_extra", "cm⁻¹", "for scattering, or a measured internal loss", "entered by the user"],
  ["Absorption by the carriers in the wells", "alpha_carriers", "cm⁻¹", "ΓkN at threshold; 0 when the option is off", "Piprek 1999, 2000"],
  ["Carrier density used for it", "N_wells", "10¹⁸ cm⁻³", "from g = g<sub>0N</sub> ln(N/N<sub>tr</sub>) at g<sub>th</sub>", ""],
  ["Internal loss α<sub>i</sub>", "alpha_i", "cm⁻¹", "sum of the losses above", ""],
  ["Mirror loss α<sub>m</sub>", "alpha_m", "cm⁻¹", "ln(1/(R<sub>1</sub>R<sub>2</sub>)) / (2L)", "Coldren Eq. 2.25"],
  ["Facet reflectance R<sub>1</sub>", "R1", "", "blank = ((n<sub>eff</sub> − 1)/(n<sub>eff</sub> + 1))²", "Fresnel, normal incidence"],
  ["Facet reflectance R<sub>2</sub>", "R2", "", "same", ""],
  ["Threshold and output"],
  ["Threshold modal gain Γg<sub>th</sub>", "modal_gain_th", "cm⁻¹", "α<sub>i</sub> + α<sub>m</sub>", "Coldren Eq. 2.25"],
  ["Threshold material gain g<sub>th</sub>", "g_th", "cm⁻¹", "(α<sub>i</sub> + α<sub>m</sub>)/Γ, the same in every well", "Coldren Eq. 2.25"],
  ["Differential efficiency η<sub>d</sub> (both facets)", "eta_d", "", "η<sub>i</sub>α<sub>m</sub>/(α<sub>i</sub> + α<sub>m</sub>)", "Coldren Ch. 2, Eq. 5.17"],
  ["Share of the output from facet 1, F<sub>1</sub>", "F1", "", "(1 − R<sub>1</sub>)/[(1 − R<sub>1</sub>) + √(R<sub>1</sub>/R<sub>2</sub>)(1 − R<sub>2</sub>)]", "Coldren Eq. 3.31"],
  ["Slope efficiency, facet 1", "slope_1_W_per_A", "W/A", "F<sub>1</sub>η<sub>d</sub>hν/q", "Coldren Ch. 2, Eq. 5.17"],
  ["Slope efficiency, facet 2", "slope_2_W_per_A", "W/A", "(1 − F<sub>1</sub>)η<sub>d</sub>hν/q", "Coldren Ch. 2, Eq. 5.17"],
  ["Photon lifetime τ<sub>p</sub>", "tau_p_ps", "ps", "1/[v<sub>g</sub>(α<sub>i</sub> + α<sub>m</sub>)]", "Coldren Eq. 5.7"],
  ["Longitudinal mode spacing", "mode_spacing_nm", "nm", "λ²/(2n<sub>g</sub>L)", "Coldren Eq. 3.40"],
];
const BOOK = "L. A. Coldren, S. W. Corzine, M. L. Mašanović, <i>Diode Lasers and Photonic Integrated Circuits</i>, 2nd ed., Wiley (2012)";
function warnHTML(list) { return list && list.length ? `<ul class="rt-chk">${list.map((w) => `<li class="warn">${richText(w)}</li>`).join("")}</ul>` : ""; }
function resTable(rows, val) {
  return `<table class="t res-table"><thead><tr><th style="width:32%">Quantity</th><th style="width:13%" class="r">Value</th><th style="width:8%">Unit</th><th>Definition</th><th>Source</th></tr></thead><tbody>${rows.map(([lab, k, u, def, src]) =>
    (k === undefined ? `<tr class="sec"><td colspan="5">${lab}</td></tr>` : `<tr><td>${lab}</td><td class="n">${fmtRes(val(k))}</td><td>${u}</td><td class="def">${def}</td><td class="def">${src}</td></tr>`)).join("")}</tbody></table>`;
}
const fmtRes = (v) => (typeof v === "number" ? fmt(v, 3) : v ?? "—");
function renderResults() {
  const el = $("#results"), A = S.analysis;
  if (!A) { el.innerHTML = `<p class="note">${richText(S.error || "")}</p>`; return; }
  const r = A.results;
  el.innerHTML = warnHTML(r.warnings) + resTable(RES, (k) => r[k])
    + `<p class="note" style="padding-top:8px">Coldren: ${BOOK}. Γ here is modal gain per material gain; papers often quote the plain overlap, so compare like with like.</p>
    <table class="t"><thead><tr><th>Layer</th><th class="r">Thickness (nm)</th><th class="r">Share of the mode (%)</th><th class="r">Modal loss (cm⁻¹)</th></tr></thead><tbody>
    <tr class="sec"><td colspan="4">Mode and loss by layer</td></tr>${r.layers.map((L) => `<tr><td>${subHTML(L.name)}${L.count > 1 ? ` ×${L.count}` : ""}</td><td class="n">${L.thickness_nm == null ? "∞" : fmt(L.thickness_nm, 3)}</td><td class="n">${(100 * L.overlap).toFixed(3)}</td><td class="n">${L.alpha_cm ? fmt(L.alpha_cm, 2) : "0"}</td></tr>`).join("")}</tbody></table>
    <table class="t" style="margin-top:14px"><thead><tr><th>Mode</th><th class="r">n<sub>eff</sub></th><th class="r">Overlap with the wells (%)</th><th class="r">Loss from the layers (cm⁻¹)</th><th></th></tr></thead><tbody>
    <tr class="sec"><td colspan="5">${r.polarization} modes of the stack (choose one with the Mode box)</td></tr>${r.modes.map((m) => `<tr><td>${m.polarization}<sub>${m.index}</sub>${m.index === r.mode_index ? " (shown)" : ""}</td><td class="n">${m.n_eff.toFixed(5)}</td><td class="n">${(100 * m.overlap_active).toFixed(3)}</td><td class="n">${fmt(m.loss_cm, 2)}</td><td>${m.leaky ? "leaky" : "bound"}</td></tr>`).join("")}</tbody></table>`;
}

/* ------------------------------------------------------------------ layer table */
function renderLayerTable() {
  try { S.layerRows = call("layer_table", designJSON()).layers; } catch (e) { toast(e.message, true); return; }
  const cols = [["index", "#"], ["path", "Layer"], ["material", "Material"], ["x", "x"], ["type", "Type"], ["thickness_nm", "d (nm)"], ["z_top_nm", "z top (nm)"],
    ["n", "n"], ["k", "k"], ["absorption_cm", "α (cm⁻¹)"], ["optical_thickness_waves", "n·d/λ"], ["bandgap_eV", "E<sub>g</sub> (eV)"], ["doping_cm3", "doping (cm⁻³)"]];
  // quaternaries need y as well as x
  if (S.layerRows.some((r) => S.matByKey[r.material]?.y_label)) cols.splice(4, 0, ["y", "y"]);
  $("#layers-note").innerHTML = `${S.layerRows.length} layers at λ = ${S.design.design_wavelength} nm, top → bottom`;
  $("#layer-table").innerHTML = `<table class="t"><thead><tr>${cols.map(([, l]) => `<th>${l}</th>`).join("")}</tr></thead><tbody>${S.layerRows.map((r) =>
    `<tr>${cols.map(([k]) => (typeof r[k] === "number" ? `<td class="n">${k === "index" ? r[k] : fmt(r[k], 6)}</td>` : `<td>${k === "path" || k === "material" ? subHTML(r[k] ?? "") : esc(r[k] ?? "")}</td>`)).join("")}</tr>`).join("")}</tbody></table>`;
}

/* ------------------------------------------------------------------ materials tab */
function initMaterialsTab() {
  $("#m-mat").innerHTML = matOptions("InGaAsP");
  ["#m-mat", "#m-x", "#m-y", "#m-min", "#m-max", "#m-at"].forEach((s) => $(s).addEventListener("change", plotMaterial));
  plotMaterial();
}
function plotMaterial() {
  const key = $("#m-mat").value; const m = S.matByKey[key];
  renderMatRefs(m);
  $("#m-x-l").style.display = m.x_label ? "" : "none"; $("#m-y-l").style.display = m.y_label ? "" : "none";
  if (m.x_label) $("#m-x-l").firstChild.textContent = m.x_label + " ";
  let r; try { r = call("material_index", key, +$("#m-x").value, +$("#m-y").value, +$("#m-min").value, +$("#m-max").value, 500, S.design?.temperature ?? 23); } catch (e) { toast(e.message, true); return; }
  S.matCurve = { r, name: key };
  const tr = [{ x: r.wavelength, y: r.n, name: "n", line: { color: "#1f5fae", width: 2 } }];
  if (r.k.some((v) => v > 1e-9)) tr.push({ x: r.wavelength, y: r.k, name: "k", yaxis: "y2", line: { color: "#d9480f", width: 2, dash: "dot" } });
  const shapes = r.bandgap ? [{ type: "line", x0: 1239.842 / r.bandgap, x1: 1239.842 / r.bandgap, yref: "paper", y0: 0, y1: 1, line: { color: "#868e96", dash: "dash", width: 1 } }] : [];
  const cv = (lbl, v) => { const [sym, ...rest] = lbl.trim().split(/\s+/); return `${sym} = ${fmt(v, 4)}${rest.length ? " " + rest.join(" ") : ""}`; };
  const comp = [m.x_label ? cv(m.x_label, +$("#m-x").value) : "", m.y_label ? cv(m.y_label, +$("#m-y").value) : ""].filter(Boolean).join(", ");
  const title = `${labelHTML(m.label)}${comp ? `,&nbsp; ${comp}` : ""}${r.bandgap ? `;&nbsp;&nbsp;band gap E<sub>g</sub> = ${r.bandgap.toFixed(3)} eV (${(1239.842 / r.bandgap).toFixed(1)} nm, dashed line)` : ""}`;
  const at = parseFloat($("#m-at").value);
  if (Number.isFinite(at) && at > 0) {
    try {
      const q = call("material_index", key, +$("#m-x").value, +$("#m-y").value, at, at, 1, S.design?.temperature ?? 23);
      const n = q.n[0], k = q.k[0];
      $("#m-at-out").innerHTML = `n = <b>${fmt(n, 6)}</b>, k = <b>${fmt(k, 4)}</b>${k > 0 ? `, α = 4πk/λ = <b>${fmt(4 * Math.PI * k / (at * 1e-7), 4)}</b> cm⁻¹` : ""}`;
    } catch (e) { $("#m-at-out").textContent = e.message; }
  } else $("#m-at-out").textContent = "";
  Plotly.react($("#plot-mat"), tr, { font: PLOT_FONT, margin: { l: 64, r: 64, t: 30, b: 50 }, title: { text: title, font: { size: 13 }, x: 0.01, xanchor: "left" },
    xaxis: { title: { text: "Wavelength (nm)" }, showline: true, mirror: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5" },
    yaxis: { title: { text: "n" }, showline: true, linecolor: "#444", ticks: "outside", gridcolor: "#eef1f5" },
    yaxis2: { title: { text: "k" }, overlaying: "y", side: "right", showgrid: false, zeroline: false, showline: true, linecolor: "#444", ticks: "outside" },
    legend: { x: 0.99, xanchor: "right", y: 0.98, yanchor: "top", bgcolor: "rgba(255,255,255,0.85)", bordercolor: "#ced4da", borderwidth: 1 }, shapes }, PLOT_CONFIG);
  $("#plot-mat")._autoLegend = true;
}
// reference and notes for the selected material only
function renderMatRefs(m) {
  $("#mat-refs").innerHTML = `<table class="t"><thead><tr><th>Material</th><th>Family</th><th>Model / reference</th><th>Notes</th></tr></thead><tbody><tr><td><b>${labelHTML(m.label)}</b></td><td>${esc(m.category)}</td><td>${esc(m.reference).replace(/\n/g, "<br>")}</td><td class="def">${esc(m.notes || "")}</td></tr></tbody></table>
  <p class="note">Any layer can instead use a fixed n, k (Index source → Fixed), e.g. to enter a measured value.</p>`;
}



$$("#tabs button").forEach((b) => b.addEventListener("click", () => {
  $$("#tabs button").forEach((x) => x.classList.toggle("active", x === b));
  $$(".tab").forEach((t) => t.classList.toggle("active", t.id === "tab-" + b.dataset.tab));
  if (b.dataset.tab === "layers") renderLayerTable();
  if (b.dataset.tab === "ridge") renderRidge();
  if (b.dataset.tab === "far") renderFar();
  if (b.dataset.tab === "heat") renderHeat();
  if (b.dataset.tab === "dfb") renderDfb();
  if (b.dataset.tab === "dbr") renderDbr();
  if (b.dataset.tab === "eam") renderEam();
  if (b.dataset.tab === "pic") renderPic();
  window.dispatchEvent(new Event("resize"));
}));
// Submenus open on hover and close only after the pointer has been away for a moment, so a diagonal
// move from "Templates" to its list (crossing other items or the gap) does not close it.
const HOVER_MENUS = window.matchMedia("(hover: hover) and (min-width: 641px)");
$$(".submenu").forEach((sm) => {
  let t = null;
  sm.addEventListener("mouseenter", () => {
    if (!HOVER_MENUS.matches) return;
    clearTimeout(t);
    $$(".submenu.open").forEach((x) => { if (x !== sm) x.classList.remove("open"); });
    sm.classList.add("open");
  });
  sm.addEventListener("mouseleave", () => {
    if (!HOVER_MENUS.matches) return;
    clearTimeout(t); t = setTimeout(() => sm.classList.remove("open"), 450);
  });
});
document.addEventListener("click", (e) => {
  const sb = e.target.closest(".submenu-btn");
  if (sb) { const sm = sb.parentElement; if (HOVER_MENUS.matches) sm.classList.add("open"); else sm.classList.toggle("open"); return; }
  if (!e.target.closest(".submenu") || e.target.closest("[data-act]")) $$(".submenu.open").forEach((x) => x.classList.toggle("open", false));
  const m = e.target.closest("[data-menu]");
  $$(".menu-list").forEach((l) => { if (!m || l.id !== "menu-" + m.dataset.menu) l.classList.remove("open"); });
  if (m) $("#menu-" + m.dataset.menu).classList.toggle("open");
});

document.addEventListener("click", (e) => {
  const b = e.target.closest("[data-act]"); if (!b || b.closest(".stack-tools")) return;
  const act = b.dataset.act;
  if (act === "new-blank") setDesign({ name: "New design", design_wavelength: 1550, temperature: 23, top: newLayer({ name: "InP", thickness: 0, layer_type: "p-type" }),
    substrate: newLayer({ name: "InP substrate", thickness: 0, layer_type: "n-type" }),
    stack: [newLayer({ name: "Confinement layer", material: "InGaAsP", x: 0.405 }), newLayer({ name: "Quantum well", material: "InGaAsP_xy", x: 0.24, y: 0.79, thickness: 6.5, layer_type: "active" }),
      newLayer({ name: "Confinement layer", material: "InGaAsP", x: 0.405 })], notes: "", cavity: {}, active_region: {} });
  else if (act.startsWith("tpl-")) loadTemplate(act.slice(4));
  else if (act === "open") $("#file-input").click();
  else if (act === "save") { try { download(`${slug()}.eel.json`, call("save_file", designJSON()).text, "application/json"); } catch (err) { toast(err.message, true); } }
  else if (act.startsWith("csv-")) exportCSV(act.slice(4));
});
$("#file-input").addEventListener("change", async (e) => {
  const f = e.target.files[0]; if (!f) return; e.target.value = "";
  try { setDesign(call("load_file", await f.text()).design); toast(`Opened ${f.name}`); } catch (err) { toast("Could not open file: " + err.message, true); }
});
const csvCell = (v) => (v == null ? "" : /[",\n]/.test(String(v)) ? `"${String(v).replace(/"/g, '""')}"` : v);
const csvText = (rows) => rows.map((r) => r.map(csvCell).join(",")).join("\n") + "\n";
function exportCSV(kind) {
  try {
    if (kind === "structure" || kind === "index_profile") return download(`${slug()}_${kind}.csv`, call("csv_export", designJSON(), kind).csv);
    if (kind === "material") { const m = S.matCurve; return download(`${m.name}_index.csv`, csvText([["wavelength_nm", "n", "k"], ...m.r.wavelength.map((l, i) => [l, m.r.n[i], m.r.k[i]])])); }
    const A = S.analysis; if (!A) throw new Error(S.error || "Run the analysis first.");
    const r = A.results;
    if (kind === "field") return download(`${slug()}_field.csv`, csvText([["depth_nm", r.polarization === "TM" ? "H2_peak_1" : "E2_peak_1", "n"], ...A.field.z.map((z, i) => [z, A.field.I[i], A.field.n[i]])]));
    if (kind === "gain" && !(r.active_model && r.active_model.threshold)) throw new Error("Turn on the gain curve in the Gain & Current tab first.");
    const flat = (o) => Object.entries(o || {}).filter(([, v]) => ["number", "string", "boolean"].includes(typeof v));
    const am = r.active_model || {};
    const gainRows = [...flat(am.threshold), ...flat(am.modulation), ...flat(am.bias).map(([k, v]) => ["at_bias_" + k, v])];
    if (kind === "gain") return download(`${slug()}_gain_current.csv`, csvText([["quantity", "value"], ...gainRows, [], ["I_mA", "P1_mW", "P2_mW"], ...(am.curves ? am.curves.I_mA.map((I, i) => [I, am.curves.P1_mW[i], am.curves.P2_mW[i]]) : [])]));
    download(`${slug()}_results.csv`, csvText([["quantity", "value"], ...flat(r), ...gainRows, [], ["layer", "count", "thickness_nm", "overlap", "modal_loss_cm-1"], ...r.layers.map((L) => [L.name, L.count, L.thickness_nm, L.overlap, L.alpha_cm]),
      [], ["mode", "n_eff", "overlap_wells", "loss_cm-1", "leaky"], ...r.modes.map((m) => [m.polarization + m.index, m.n_eff, m.overlap_active, m.loss_cm, m.leaky])]));
  } catch (e) { toast(e.message, true); }
}
$("#btn-run").addEventListener("click", () => withBusy(() => { runAnalysis(true); renderStack(); }));
document.addEventListener("keydown", (e) => { if ((e.ctrlKey || e.metaKey) && e.key === "Enter") { e.preventDefault(); withBusy(() => runAnalysis(true)); } });
