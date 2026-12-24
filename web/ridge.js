/* Cross-Section (2D) tab: settings of the ridge or buried heterostructure (S.design.ridge), its drawing, and the two-dimensional mode from
 * eel_sim/ridge.py. The drawing follows every edit; the modes take seconds, so they are solved on request, all in one go. */
"use strict";

// all: every lateral mode of the last solution; data: the one shown
const RG = { all: [], data: null, key: "", outline: null, error: "" };
const RG_DEF = { enabled: false, width_um: null, width_at: "top", etch_nm: null, angle_left_deg: 90, angle_right_deg: null,
  insulator: { material: "SiO2", thickness_nm: 200 }, opening_um: null, metals: [{ material: "Ti", thickness_nm: 20 }, { material: "Au", thickness_nm: 300 }],
  outside: "Air", unpumped_alpha_cm: 0, cladding_nm: 1500,
  spreading: false, spread_um: 1, spread_gain: 0.5, antiguiding: false, antiguiding_factor: 4, alpha0_cm: null,
  kind: "ridge", cover_nm: null, fill: { material: "InP", blocking: "si", lower_nm: 700, doping: 1e18 } };
const RG_NUM = {
  "rg-width": [(r) => r.width_um, (r, v) => (r.width_um = v), { min: 0, minEx: true, max: 500, label: "Ridge width", unit: "µm" }],
  "rg-etch": [(r) => r.etch_nm, (r, v) => (r.etch_nm = v), { min: 0, minEx: true, max: 1e5, label: "Etch depth", unit: "nm", blank: true }],
  "rg-al": [(r) => r.angle_left_deg, (r, v) => (r.angle_left_deg = v), { min: 30, max: 135, label: "Left wall angle", unit: "°" }],
  "rg-ar": [(r) => r.angle_right_deg, (r, v) => (r.angle_right_deg = v), { min: 30, max: 135, label: "Right wall angle", unit: "°", blank: true }],
  "rg-clad": [(r) => r.cladding_nm, (r, v) => (r.cladding_nm = v), { min: 0, minEx: true, max: 1e5, label: "Cladding thickness", unit: "nm" }],
  "rg-tins": [(r) => r.insulator.thickness_nm, (r, v) => (r.insulator.thickness_nm = v), { min: 0, max: 1e4, label: "Insulator thickness", unit: "nm" }],
  "rg-open": [(r) => r.opening_um, (r, v) => (r.opening_um = v), { min: 0, max: 500, label: "Contact opening", unit: "µm", blank: true }],
  "rg-t1": [(r) => r.metals[0].thickness_nm, (r, v) => (r.metals[0].thickness_nm = v), { min: 0, max: 1e4, label: "Metal thickness", unit: "nm" }],
  "rg-t2": [(r) => r.metals[1].thickness_nm, (r, v) => (r.metals[1].thickness_nm = v), { min: 0, max: 1e4, label: "Metal thickness", unit: "nm" }],
  "rg-ua": [(r) => r.unpumped_alpha_cm, (r, v) => (r.unpumped_alpha_cm = v), { min: 0, max: 1e5, label: "Absorption of the unpumped wells", unit: "cm⁻¹" }],
  "rg-csw": [(r) => r.spread_um, (r, v) => (r.spread_um = v), { min: 0, minEx: true, max: 100, label: "Width beside the ridge", unit: "µm" }],
  "rg-csg": [(r) => +(100 * r.spread_gain).toPrecision(6), (r, v) => (r.spread_gain = v / 100), { min: 0, max: 100, label: "Gain beside the ridge", unit: "%" }],
  "rg-r": [(r) => r.antiguiding_factor, (r, v) => (r.antiguiding_factor = v), { min: 0, max: 50, label: "Antiguiding factor", unit: "" }],
  "rg-a0": [(r) => r.alpha0_cm, (r, v) => (r.alpha0_cm = v), { min: 0, max: 1e5, label: "Absorption without carriers", unit: "cm⁻¹", blank: true }],
  "rg-cover": [(r) => r.cover_nm, (r, v) => (r.cover_nm = v), { min: 0, max: 1e5, label: "Depth of the mesa's top", unit: "nm", blank: true }],
  "rg-low": [(r) => r.fill.lower_nm, (r, v) => (r.fill.lower_nm = v), { min: 0, max: 1e5, label: "p layer thickness", unit: "nm" }],
  "rg-dop": [(r) => (r.fill.doping ? r.fill.doping.toExponential().replace("e+", "e") : 0), (r, v) => (r.fill.doping = v), { min: 0, max: 1e21, label: "Doping", unit: "cm⁻³" }] };
const RG_BOX = { "rg-cs": ["spreading", ["rg-csw", "rg-csg"]], "rg-ag": ["antiguiding", ["rg-r", "rg-a0"]] };   // option and its settings
const RG_SEL = { "rg-kind": [(r) => r.kind, (r, v) => Object.assign(r, { kind: v, width_at: v === "buried" ? "active" : "top", etch_nm: null, cover_nm: null })],
  "rg-fill": [(r) => r.fill.material, (r, v) => (r.fill.material = v)], "rg-block": [(r) => r.fill.blocking, (r, v) => (r.fill.blocking = v)], "rg-at": [(r) => r.width_at, (r, v) => (r.width_at = v)], "rg-ins": [(r) => r.insulator.material, (r, v) => (r.insulator.material = v)],
  "rg-m1": [(r) => r.metals[0].material, (r, v) => (r.metals[0].material = v)], "rg-m2": [(r) => r.metals[1].material, (r, v) => (r.metals[1].material = v)] };

// the design's ridge with every setting present; kept out of the design until the ridge is switched on
function ridgeOf(d) {
  const r = Object.assign(JSON.parse(JSON.stringify(RG_DEF)), JSON.parse(JSON.stringify(d.ridge || {})));
  r.insulator = r.insulator || { material: "SiO2", thickness_nm: 0 };
  r.fill = Object.assign({}, RG_DEF.fill, r.fill);
  r.metals = [0, 1].map((i) => (r.metals || [])[i] || { material: i ? "Au" : "Ti", thickness_nm: 0 });
  if (r.width_um == null) r.width_um = Math.min(d.cavity.width_um || 3, 3);
  return r;
}
function initRidgeTab() {
  const opts = (cats) => S.materials.filter((m) => cats.includes(m.category) && !m.x_label).map((m) => `<option value="${m.key}">${esc(uniLabel(m.label))}</option>`).join("");
  const bases = S.materials.filter((m) => ["InP", "GaAs", "GaN"].includes(m.key)); $("#rg-fill").innerHTML = bases.map((m) => `<option value="${m.key}">${esc(uniLabel(m.label))}</option>`).join("");
  $("#rg-ins").innerHTML = opts(["Dielectrics"]); $("#rg-m1").innerHTML = $("#rg-m2").innerHTML = opts(["Metals"]);
  const edit = (fn) => { const r = ridgeOf(S.design); fn(r); S.design.ridge = r; ridgeFromDesign(); changed(); };
  $("#rg-on").addEventListener("change", (e) => edit((r) => (r.enabled = e.target.checked)));
  for (const [id, [name]] of Object.entries(RG_BOX)) $("#" + id).addEventListener("change", (e) => edit((r) => (r[name] = e.target.checked)));
  for (const [id, [, put, rule]] of Object.entries(RG_NUM)) $("#" + id).addEventListener("change", (e) => {
    const v = rule.blank && e.target.value.trim() === "" && !e.target.validity.badInput ? null : readNum(e.target, rule);
    edit((r) => put(r, v));
  });
  for (const [id, [, put]] of Object.entries(RG_SEL)) $("#" + id).addEventListener("change", (e) => edit((r) => put(r, e.target.value)));
  $("#rg-mode").addEventListener("change", (e) => { S.design.cavity.lateral_mode = +e.target.value; snapshot(); persist(); ridgePick(); ridgePlot(); ridgeResults(); });
  $("#rg-run").addEventListener("click", ridgeSolve);
  ["#rg-show", "#rg-scale"].forEach((s) => $(s).addEventListener("change", ridgePlot));
  $("#rg-csv").addEventListener("click", () => ridgeCSV(false)); $("#rg-csv-f").addEventListener("click", () => ridgeCSV(true));
}
function ridgeFromDesign() {
  const r = ridgeOf(S.design); $("#rg-on").checked = !!r.enabled;
  for (const [id, [get]] of Object.entries(RG_NUM)) { const el = $("#" + id); el.value = get(r) ?? ""; el.dataset.good = el.value; el.disabled = !r.enabled; }
  for (const [id, [get]] of Object.entries(RG_SEL)) { $("#" + id).value = get(r); $("#" + id).disabled = !r.enabled; }
  for (const [id, [name, subs]] of Object.entries(RG_BOX)) { const el = $("#" + id); el.checked = !!r[name]; el.disabled = !r.enabled; for (const q of subs) $("#" + q).disabled = !r.enabled || !r[name]; }
  $("#rg-run").disabled = !r.enabled;
  const bh = r.kind === "buried", show = (q, on) => document.querySelectorAll(`#tab-ridge ${q}`).forEach((el) => (el.style.display = on ? "" : "none"));
  show(".rg-ri", !bh); show(".rg-bh", bh); if (bh) show(".rg-pn", r.fill.blocking === "pn");
}
// show the lateral mode the design asks for, or the lowest one when the ridge does not hold it
function ridgePick() { const n = S.design.cavity.lateral_mode || 0; RG.data = RG.all.find((m) => m.results.lateral_mode === n) || RG.all[0] || null; }
// everything the 2D result depends on; the name, the notes and the mode shown do not count
function ridgeKey() { const d = stripIds(S.design); d.cavity = { ...d.cavity }; delete d.cavity.lateral_mode; delete d.cavity.grating; delete d.cavity.dbr; delete d.cavity.eam; delete d.cavity.pic; delete d.notes; delete d.name; if (d.ridge) { d.ridge = { ...d.ridge }; delete d.ridge.heat; } return JSON.stringify(d); }
const ridgeStale = () => RG.data && RG.key !== ridgeKey();
function ridgeChanged() { if ($("#tab-ridge").classList.contains("active")) renderRidge(); }

function renderRidge() {
  RG.error = ""; RG.outline = null; ridgePick();
  const on = !!(S.design.ridge && S.design.ridge.enabled);
  if (on) {
    try { const o = call("ridge_outline", designJSON()); RG.outline = o.outline; $("#rg-etch").placeholder = o.outline.etch_nm.toFixed(0); if (o.outline.cover_nm != null) $("#rg-cover").placeholder = o.outline.cover_nm.toFixed(0); }
    catch (e) { RG.error = e.message; }
  }
  $("#rg-clad-l").style.display = RG.outline && RG.outline.capped ? "" : "none";
  ridgePlot(); ridgeResults();
}
function ridgeSolve() {
  if (!(S.design.ridge && S.design.ridge.enabled)) return;
  withBusy(() => {
    renderRidge();
    const key = ridgeKey();
    try { RG.all = call("run_ridge", designJSON()).modes; RG.key = key; } catch (e) { RG.all = []; RG.error = e.message; }
    ridgePick();
    ridgePlot(); ridgeResults();
  }, "Solving the 2D modes…");
}

// color of a polygon: the layer's own color in the stack view
function ridgeColors() {
  const leaves = []; const walk = (items) => items.forEach((it) => (it.kind === "group" ? walk(it.children) : leaves.push(it))); walk(S.design.stack);
  return (p) => (p.kind === "outside" ? "#ffffff" : p.kind === "regrown" ? (p.name.startsWith("n-type") ? "#d9dde3" : layerColor({ material: p.material })) : p.kind === "insulator" || p.kind === "metal" ? layerColor({ material: p.name })
    : p.kind === "substrate" ? layerColor(S.design.substrate) : layerColor(p.node < 0 ? S.design.top : leaves[p.node] || {}));
}
function ridgePlot() {
  const el = $("#plot-ridge"), o = RG.outline;
  if (!o) { Plotly.purge(el); el.style.display = "none"; return; }
  el.style.display = "";
  const fresh = RG.data && !ridgeStale(), both = fresh && $("#rg-show").value === "both", col = ridgeColors(), k = 1e-3;
  const path = (p) => "M" + p.x.map((x, i) => `${(x * k).toFixed(5)},${(p.z[i] * k).toFixed(5)}`).join("L") + "Z";
  // with the mode shown, only outlines are drawn over it
  const shapes = o.polygons.map((p) => ({ type: "path", path: path(p), xref: "x", yref: "y", layer: both ? "above" : "below",
    fillcolor: both ? "rgba(0,0,0,0)" : col(p), line: { width: p.fill ? 0.4 : p.kind === "layer" && Math.abs(p.z[0] - p.z[2]) < 0.015 * (o.z_top - o.z_bottom) ? 0 : 0.8, color: both ? "rgba(20,30,45,0.55)" : p.fill ? col(p) : "rgba(20,30,45,0.6)" } }));
  const traces = [];
  if (both) {
    const f = RG.data.field;
    traces.push({ type: "heatmap", x: f.x.map((v) => v * k), y: f.z.map((v) => v * k), z: f.I, zsmooth: "best", zmin: 0, zmax: 1,
      colorscale: [[0, "#ffffff"], [0.08, "#e7f0fb"], [0.3, "#8fc1ec"], [0.55, "#fcc65a"], [0.8, "#e8590c"], [1, "#a61e1e"]],
      colorbar: { title: { text: "|E|² (peak = 1)", side: "right" }, thickness: 14 }, hovertemplate: "x = %{x:.3f} µm<br>z = %{y:.3f} µm<br>|E|² = %{z:.4f}<extra></extra>" });
  } else {
    // one legend entry per material around the ridge; an invisible trace keeps the axes
    const seen = new Set();
    for (const p of o.polygons) {
      const name = p.active ? "Wells" : p.kind === "regrown" ? p.name : p.kind === "insulator" || p.kind === "metal" ? (S.matByKey[p.name]?.label || p.name) : null;
      if (!name || seen.has(name)) continue; seen.add(name);
      traces.push({ type: "scatter", x: [null], y: [null], mode: "markers", name: labelHTML(name), marker: { symbol: "square", size: 12, color: col(p), line: { width: 1, color: "#555" } } });
    }
    traces.push({ type: "scatter", x: [0], y: [0], mode: "markers", marker: { opacity: 0 }, showlegend: false, hoverinfo: "skip" });
  }
  const pad = 0.06 * (o.z_top - o.z_bottom), yr = [Math.max(o.z_bottom, -o.epi_nm - 0.5 * (o.z_top - o.z_bottom - o.epi_nm)) * k, (o.z_top + pad) * k];
  const layout = { font: PLOT_FONT, margin: { l: 66, r: 20, t: 34, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", shapes, showlegend: !both,
    xaxis: { ...AXIS, showgrid: false, mirror: true, title: { text: "Lateral position x (µm)" }, range: [-o.half_nm * k, o.half_nm * k], constrain: "domain" },
    yaxis: { ...AXIS, showgrid: false, mirror: true, title: { text: "Height from the surface (µm)" }, range: yr, constrain: "domain",
      ...($("#rg-scale").checked ? { scaleanchor: "x", scaleratio: 1 } : {}) },
    legend: { orientation: "h", xref: "paper", x: 1, xanchor: "right", yref: "paper", y: 1.01, yanchor: "bottom", bgcolor: "rgba(0,0,0,0)" } };
  Plotly.react(el, traces, layout, PLOT_CONFIG);
}
function ridgeResults() {
  const k = $("#rg-kpis"), out = $("#rg-out"), st = $("#rg-state"), o = RG.outline;
  k.innerHTML = ""; out.innerHTML = ""; st.textContent = ""; ridgeGainPlot();
  if (!(S.design.ridge && S.design.ridge.enabled)) { out.innerHTML = `<p class="note" style="padding-top:12px">Switch on “Etch the stack” to give this stack a two-dimensional cross-section.</p>`; return; }
  if (RG.error) { out.innerHTML = `<ul class="rt-chk"><li class="warn">${richText(RG.error)}</li></ul>`; return; }
  const size = o ? `<p class="note" style="padding-top:8px">${o.cover_nm != null ? "Mesa" : "Ridge"} width ${fmt(o.w_top_um, 3)} µm at the top and ${fmt(o.w_floor_um, 3)} µm at the foot; pumped wells ${fmt(o.w_pumped_um, 3)} µm; etch depth ${fmt(o.etch_nm, 4)} nm of ${fmt(o.epi_nm, 4)} nm${o.cover_nm != null ? `; mesa top ${fmt(o.cover_nm, 4)} nm below the surface` : ""}.</p>` : "";
  if (!RG.data || ridgeStale()) { st.textContent = RG.data ? "The design has changed. Solve again for the new mode." : "Not solved yet."; out.innerHTML = size; return; }
  const r = RG.data.results, t = r.active_model && r.active_model.threshold, A = S.analysis && S.analysis.results;
  $("#rg-mode").innerHTML = r.modes.map((m) => `<option value="${m.order}">${m.order}${m.order ? "" : " (fundamental)"}</option>`).join(""); $("#rg-mode").value = r.lateral_mode;
  k.innerHTML = [kpi("Effective index n<sub>eff</sub>", r.n_eff.toFixed(5)), kpi("Confinement Γ (pumped wells)", fmt(100 * r.gamma, 2), "%"),
    kpi("Losses α<sub>i</sub> / α<sub>m</sub>", `${fmt(r.alpha_i, 2)} / ${fmt(r.alpha_m, 2)}`, "cm⁻¹"), kpi("Threshold gain g<sub>th</sub>", fmt(r.g_th, 2), "cm⁻¹"),
    kpi("Differential efficiency η<sub>d</sub>", r.eta_d == null ? "—" : fmt(100 * r.eta_d, 2), "%"),
    ...(t && t.I_th_mA ? [kpi("Threshold current I<sub>th</sub>", fmt(t.I_th_mA, 2), "mA")] : [])].join("");
  const pairs = [["Effective index n<sub>eff</sub>", "n_eff", 5], ["Group index n<sub>g</sub>", "n_g", 3], ["Confinement factor Γ", "gamma", 3], ["Absorption (cm⁻¹)", "alpha_absorption", 2],
    ["Leakage (cm⁻¹)", "alpha_leakage", 2], ...(r.N_wells ? [["Absorption by the wells' carriers (cm⁻¹)", "alpha_carriers", 2]] : []), ...(r.gamma_side ? [["Part of Γ from the wells beside the ridge", "gamma_side", 3]] : []), ...(r.index_change ? [["Index change of the wells under the ridge", "index_change", 3]] : []), ["Threshold gain g<sub>th</sub> (cm⁻¹)", "g_th", 2]];
  const cur = t && t.I_side_mA ? `<p class="note">Of the ${fmt(t.I_th_mA, 2)} mA at threshold, ${fmt(t.I_side_mA, 2)} mA flows beside the ridge. J<sub>th</sub> = ${fmt(t.J_th_terminal / 1000, 2)} kA/cm² for the ridge's own area.</p>` : "";
  out.innerHTML = warnHTML(r.warnings) + size + cur
    + `<table class="t"><thead><tr><th>Quantity</th><th class="r">Cross-section (2D)</th><th class="r">Stack alone (1D)</th></tr></thead><tbody>${pairs.map(([l, q, d]) =>
      `<tr><td>${l}</td><td class="n">${fmt(q === "alpha_leakage" ? Math.max(r[q], 0) : r[q], d)}</td><td class="n">${A ? fmt(A[q], d) : "—"}</td></tr>`).join("")}</tbody></table>
    <table class="t" style="margin-top:14px"><thead><tr><th>Lateral mode</th><th class="r">n<sub>eff</sub></th><th class="r">Γ (%)</th><th class="r">Loss (cm⁻¹)</th><th class="r">of which leakage</th><th class="r">Threshold gain (cm⁻¹)</th></tr></thead><tbody>${r.modes.map((m) =>
      `<tr><td>${m.order}${m.order === r.lateral_mode ? " (shown)" : ""}</td><td class="n">${m.n_eff.toFixed(5)}</td><td class="n">${fmt(100 * m.gamma, 2)}</td><td class="n">${fmt(m.loss_cm, 2)}</td><td class="n">${fmt(Math.max(m.leakage_cm, 0), 2)}</td><td class="n">${m.g_th == null ? "not reached" : fmt(m.g_th, 2)}</td></tr>`).join("")}</tbody></table>
    <table class="t" style="margin-top:14px"><thead><tr><th>Region</th><th class="r">Share of the mode (%)</th><th class="r">Modal loss (cm⁻¹)</th></tr></thead><tbody>${r.layers.map((L) =>
      `<tr><td>${subHTML(L.name)}</td><td class="n">${(100 * L.overlap).toFixed(3)}</td><td class="n">${L.alpha_cm ? fmt(L.alpha_cm, 2) : "0"}</td></tr>`).join("")}</tbody></table>`;
}
// net modal gain of the mode shown while the material gain rises (only when the carriers act on the mode)
function ridgeGainPlot() {
  const el = $("#plot-rg-gain"), r = RG.data && !RG.error && !ridgeStale() && S.design.ridge && S.design.ridge.enabled ? RG.data.results : null, c = r && r.gain_curve;
  if (!c || c.length < 2) { Plotly.purge(el); el.style.display = "none"; return; }
  el.style.display = "";
  const x = c.map((p) => p[0]), y = c.map((p) => p[1]), need = r.modal_gain_needed, lo = Math.min(0, ...y), hi = Math.max(need, ...y), pad = 0.08 * (hi - lo);
  Plotly.react(el, [
    { type: "scatter", mode: "lines+markers", x, y, name: `Lateral mode ${r.lateral_mode}`, line: { color: "#1f6fb5", width: 2.2 }, marker: { color: "#1f6fb5", size: 6 }, hovertemplate: "g = %{x:.0f} cm⁻¹<br>net modal gain = %{y:.2f} cm⁻¹<extra></extra>" },
    { type: "scatter", mode: "lines", x: [0, Math.max(...x)], y: [need, need], name: "Needed at threshold (α<sub>m</sub> + extra loss)", line: { color: "#c0392b", width: 1.6, dash: "dash" }, hoverinfo: "skip" }],
  { font: PLOT_FONT, margin: { l: 66, r: 20, t: 40, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: true,
    xaxis: { ...AXIS, mirror: true, title: { text: "Material gain of the wells under the ridge (cm⁻¹)" }, range: [0, Math.max(...x)] },
    yaxis: { ...AXIS, mirror: true, title: { text: "Net modal gain (cm⁻¹)" }, range: [lo - pad, hi + pad] },
    legend: { orientation: "h", xref: "paper", x: 1, xanchor: "right", yref: "paper", y: 1.01, yanchor: "bottom", bgcolor: "rgba(0,0,0,0)" } }, PLOT_CONFIG);
}
function ridgeCSV(field) {
  if (!RG.data || ridgeStale()) { toast("Solve the 2D mode first.", true); return; }
  const r = RG.data.results, f = RG.data.field;
  if (field) return download(`${slug()}_ridge_field.csv`, csvText([["z_um \\ x_um", ...f.x.map((x) => x / 1000)], ...f.z.map((z, i) => [z / 1000, ...f.I[i]])]));
  const flat = (o) => Object.entries(o || {}).filter(([, v]) => ["number", "string", "boolean"].includes(typeof v));
  download(`${slug()}_ridge_results.csv`, csvText([["quantity", "value"], ...flat(r), ...flat(r.active_model && r.active_model.threshold), [], ["region", "overlap", "modal_loss_cm-1"],
    ...r.layers.map((L) => [L.name, L.overlap, L.alpha_cm]), [], ["lateral_mode", "n_eff", "gamma", "loss_cm-1", "leakage_cm-1", "g_th_cm-1"], ...r.modes.map((m) => [m.order, m.n_eff, m.gamma, m.loss_cm, m.leakage_cm, m.g_th]),
    ...(r.gain_curve && r.gain_curve.length ? [[], ["material_gain_cm-1", "net_modal_gain_cm-1"], ...r.gain_curve] : [])]));
}
