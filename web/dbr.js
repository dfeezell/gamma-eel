/* DBR tab: a gain section with passive sections and grating mirrors (eel_sim/dbr.py). The settings are kept in S.design.cavity.dbr. The
 * gain section is the design itself; an up-to-date mode of the Cross-Section tab is used for it, as in the DFB tab. */
"use strict";
const DB = { data: null, key: "", error: "", map: null, mkey: "", layers: null };
const DB_DEF = { enabled: false, front: "facet", rear: "grating", front_um: 100, rear_um: 200, phase_um: 100, passive: "same", guide: null, alpha_cm: 5, joint: null,
  layer: null, depth_nm: null, shape: "rect", duty: 0.5, order: 1, period_nm: null, kappa_cm: null, R1: null, R2: 0, phase1_deg: 0, phase2_deg: 0, cavity_deg: 0,
  dn_front: 0, dn_phase: 0, dn_rear: 0, tune_loss_cm: 5, bias: 4, sweep: -0.01, align: false,
  front_bursts: 5, front_burst_um: 4, front_sample_um: 68.5, rear_bursts: 12, rear_burst_um: 6, rear_sample_um: 61.5 };
const DB_GUIDE = { material: "InGaAsP", x: 0.55, y: 0, thickness_nm: 300 };
const DB_LEN = { min: 0, max: 1e5, unit: "µm" }, DB_PH = { min: -360, max: 360, label: "Phase", unit: "°" }, DB_DN = { min: -0.1, max: 0.1, label: "Index change" };
const DB_N = { min: 1, max: 200, int: true, label: "Number of bursts" }, DB_B = { min: 0, minEx: true, max: 1e4, label: "Burst length", unit: "µm" }, DB_Z = { ...DB_B, label: "Sampling period" };
const DB_NUM = {
  "db-nfs": ["front_bursts", DB_N], "db-bf": ["front_burst_um", DB_B], "db-zf": ["front_sample_um", DB_Z], "db-nrs": ["rear_bursts", DB_N], "db-br": ["rear_burst_um", DB_B], "db-zr": ["rear_sample_um", DB_Z],
  "db-lf": ["front_um", { ...DB_LEN, minEx: true, label: "Grating length" }], "db-lr": ["rear_um", { ...DB_LEN, minEx: true, label: "Grating length" }], "db-lp": ["phase_um", { ...DB_LEN, label: "Phase section" }],
  "db-al": ["alpha_cm", { min: 0, max: 1e4, label: "Passive loss", unit: "cm⁻¹" }], "db-joint": ["joint", { min: 0, minEx: true, max: 1, label: "Joint transmission", blank: true }],
  "db-depth": ["depth_nm", { min: 0, minEx: true, max: 1e4, label: "Groove depth", unit: "nm", blank: true }], "db-duty": ["duty", { min: 0, max: 1, label: "Duty cycle" }],
  "db-order": ["order", { min: 1, max: 20, int: true, label: "Grating order" }], "db-period": ["period_nm", { min: 0, minEx: true, max: 1e5, label: "Grating period", unit: "nm", blank: true }],
  "db-kappa": ["kappa_cm", { min: 0, max: 1e5, label: "Coupling coefficient", unit: "cm⁻¹", blank: true }],
  "db-r1": ["R1", { min: 0, max: 1, label: "Facet reflectance R₁", blank: true }], "db-r2": ["R2", { min: 0, max: 1, label: "Facet reflectance R₂", blank: true }],
  "db-p1": ["phase1_deg", DB_PH], "db-p2": ["phase2_deg", DB_PH], "db-comb": ["cavity_deg", DB_PH], "db-bias": ["bias", { min: 1, minEx: true, max: 1000, label: "Current over threshold" }],
  "db-nf": ["dn_front", DB_DN], "db-np": ["dn_phase", DB_DN], "db-nr": ["dn_rear", DB_DN], "db-tl": ["tune_loss_cm", { min: 0, max: 1e4, label: "Loss added by tuning", unit: "cm⁻¹" }], "db-sweep": ["sweep", DB_DN] };
const DB_GNUM = { "db-gx": ["x", { min: 0, max: 1, label: "Composition x" }], "db-gy": ["y", { min: 0, max: 1, label: "Composition y" }], "db-gt": ["thickness_nm", { min: 0, minEx: true, max: 1e4, label: "Guide thickness", unit: "nm" }] };
const DB_SEL = { "db-front": "front", "db-rear": "rear", "db-pas": "passive", "db-layer": "layer", "db-shape": "shape" };
const DB_COLORS = { front: "#2b8a3e", rear: "#1f6fb5", modes: "#e8590c", bragg: "#8a94a6" };
const DB_SG = ["comb_nm", "peak_spacing_front_nm", "peak_spacing_rear_nm", "repeat_nm", "vernier_dn"];                 // listed for sampled gratings only
const DB_RES = [
  ["Gratings and passive sections"],
  ["Coupling coefficient κ", "kappa_cm", "cm⁻¹", "from n<sub>eff</sub> of the passive layers along one period, or entered", "Coldren Sec. 6.4"],
  ["κ × length, grating 1", "kL_front", "", "sampled: all bursts together", ""], ["κ × length, grating 2", "kL_rear", "", "sampled: all bursts together", ""],
  ["Period", "period_nm", "nm", "mλ/(2n), or entered", "Coldren Sec. 3.5"],
  ["Bragg wavelength, nothing tuned", "bragg_nm", "nm", "", ""],
  ["Middle peak of the combs, nothing tuned", "comb_nm", "nm", "", ""],
  ["Peak spacing of mirror 1", "peak_spacing_front_nm", "nm", "λ²/(2n<sub>g</sub>Z<sub>0</sub>)", "Coldren Sec. 8.2"], ["Peak spacing of mirror 2", "peak_spacing_rear_nm", "nm", "same", "Coldren Sec. 8.2"],
  ["Repeat of the Vernier effect", "repeat_nm", "nm", "where the two combs meet again", "Coldren Sec. 8.2"],
  ["Index change to the next peak", "vernier_dn", "", "of one mirror alone", "Coldren Example 8.3"],
  ["Effective index of the passive sections", "n_passive", "", "", ""],
  ["Power each joint passes on", "joint", "", "overlap of the two vertical modes, or entered", ""],
  ["Reflectance seen from the gain section, end 1", "R_front_seen", "", "at the laser's wavelength, with joints and losses", "coupled-wave equations [14]"],
  ["Reflectance seen from the gain section, end 2", "R_rear_seen", "", "same", "coupled-wave equations [14]"],
  ["Index change of the phase section", "dn_phase", "", "entered, or set for the best mode", ""],
  ["Threshold and output"],
  ["Wavelength", "wavelength", "nm", "mode that needs the least gain", ""],
  ["Mode spacing", "mode_spacing_nm", "nm", "from the round-trip delay at this wavelength", "Coldren Eq. 3.40"],
  ["Internal loss of the gain section α<sub>i</sub>", "alpha_i", "cm⁻¹", "", ""],
  ["Loss outside the gain section α<sub>m</sub>", "alpha_m", "cm⁻¹", "ln(1/|r<sub>1</sub>r<sub>2</sub>|)/L<sub>gain</sub>", "Coldren Sec. 3.6"],
  ["Threshold modal gain Γg<sub>th</sub>", "modal_gain_th", "cm⁻¹", "α<sub>i</sub> + α<sub>m</sub>", "Coldren Sec. 3.6"],
  ["Threshold material gain g<sub>th</sub>", "g_th", "cm⁻¹", "(α<sub>i</sub> + α<sub>m</sub>)/Γ", ""],
  ["Lead over the next mode", "margin_cm", "cm⁻¹", "extra modal gain that mode needs", ""],
  ["Side-mode suppression", "smsr_dB", "dB", "at the chosen current", "Coldren Eqs. 3.81, 3.85"],
  ["Differential efficiency, both ends", "eta_d", "", "photons out per electron, passive losses included", "Coldren Sec. 3.6"],
  ["Slope efficiency, facet 1", "slope_1_W_per_A", "W/A", "", ""], ["Slope efficiency, facet 2", "slope_2_W_per_A", "W/A", "", ""],
  ["Photon lifetime", "tau_p_ps", "ps", "round-trip delay over round-trip loss", "Coldren Sec. 3.6"],
];
const dbrOf = (d) => Object.assign({}, DB_DEF, (d.cavity && d.cavity.dbr) || {});

function initDbrTab() {
  const put = (fn) => {
    const g = dbrOf(S.design); fn(g); S.design.cavity = { ...S.design.cavity, dbr: g };
    // propose a layer for the grating when none is chosen or the passive layers no longer have it
    if (g.enabled) try {
      const names = call("dbr_layers", designJSON()).layers.map((l) => l.name);
      if (!g.layer || !names.includes(g.layer)) { g.layer = null; const q = call("dbr_layers", designJSON()); g.layer = q.suggested; g.depth_nm = q.suggested ? q.depth_nm : null; }
    } catch (e) { /* the message shows with the results */ }
    dbrFromDesign(); changed();
  };
  const num = (id, rule, fn) => $("#" + id).addEventListener("change", (e) => {
    const v = rule.blank && e.target.value.trim() === "" && !e.target.validity.badInput ? null : readNum(e.target, rule);
    put((g) => fn(g, v));
  });
  $("#db-gm").innerHTML = S.materials.filter((m) => ["InP", "GaAs", "GaN"].some((b) => (S.matByKey[b] || {}).category === m.category)).map((m) => `<option value="${m.key}">${esc(uniLabel(m.label))}</option>`).join("");
  $("#db-on").addEventListener("change", (e) => put((g) => (g.enabled = e.target.checked)));
  for (const [id, [k, rule]] of Object.entries(DB_NUM)) num(id, rule, (g, v) => (g[k] = v));
  for (const [id, [k, rule]] of Object.entries(DB_GNUM)) num(id, rule, (g, v) => (g.guide = { ...DB_GUIDE, ...g.guide, [k]: v }));
  $("#db-gm").addEventListener("change", (e) => put((g) => (g.guide = { ...DB_GUIDE, ...g.guide, material: e.target.value })));
  for (const [id, k] of Object.entries(DB_SEL)) $("#" + id).addEventListener("change", (e) => put((g) => {
    g[k] = e.target.value || null;
    // behind a new grating the facet starts out coated; without one it goes back to the cavity's value
    const R = { front: "R1", rear: "R2" }[k]; if (R) g[R] = g[k] === "facet" ? null : 0;
    if (g[k] === "sampled") g.align = true;
  }));
  $("#db-align").addEventListener("change", (e) => put((g) => (g.align = e.target.checked)));
  $("#db-csv").addEventListener("click", dbrCSV);
  $("#db-map-run").addEventListener("click", () => withBusy(() => {
    try { DB.map = call("run_dbr", designJSON(), JSON.stringify(dfbBase()), 24).dbr.map; DB.mkey = DB.key; } catch (e) { DB.map = null; toast(e.message, true); }
    dbrMap();
  }, "Solving the tuning map…"));
  $("#db-map-show").addEventListener("change", dbrMap);
  $("#db-map-csv").addEventListener("click", () => {
    const p = DB.map; if (!p) return;
    const mir = p.axes === "mirrors", map = (name, M) => [[`${name}; index change of the ${mir ? "mirror at end 2 \\ at end 1" : "phase section \\ of the gratings"}`, ...p.dn], ...M.map((r, i) => [p.dn[i], ...r])];
    download(`${slug()}_dbr_tuning_map.csv`, csvText([...map("wavelength in nm", p.wavelength), [], ...map("side-mode suppression in dB", p.smsr_dB)]));
  });
}
const dbrVernier = (g) => g.front !== "facet" && g.rear !== "facet" && (g.front === "sampled" || g.rear === "sampled");      // two combs against each other
function dbrFromDesign() {
  const g = dbrOf(S.design), on = !!g.enabled, c = S.design.cavity, q = { ...DB_GUIDE, ...g.guide }, show = (sel, v) => $$(sel).forEach((el) => (el.style.display = v ? "" : "none"));
  DB.layers = null; if (on) try { DB.layers = call("dbr_layers", designJSON()); } catch (e) { /* shown with the results */ }
  const names = DB.layers ? DB.layers.layers.map((l) => l.name) : []; if (g.layer && !names.includes(g.layer)) names.unshift(g.layer);
  $("#db-layer").innerHTML = `<option value="">choose…</option>` + names.map((n) => `<option value="${esc(n)}">${esc(n)}</option>`).join("");
  $("#db-on").checked = on; $("#db-la").textContent = c.length_um ?? 500;
  const fill = (id, v) => { const el = $("#" + id); el.value = v ?? ""; el.dataset.good = el.value; el.disabled = !on; };
  for (const [id, [k]] of Object.entries(DB_NUM)) fill(id, g[k]);
  for (const [id, [k]] of Object.entries(DB_GNUM)) fill(id, q[k]);
  for (const [id, k] of Object.entries(DB_SEL)) { $("#" + id).value = g[k] ?? ""; $("#" + id).disabled = !on; }
  $("#db-gm").value = q.material; $("#db-gm").disabled = !on;
  const m = S.matByKey[q.material] || {}; $("#db-gx-l span").textContent = m.x_label ? uniLabel(m.x_label) : ""; $("#db-gy-l span").textContent = m.y_label ? uniLabel(m.y_label) : "";
  show("#tab-dbr .db-butt", g.passive === "butt"); if (g.passive === "butt") { show("#db-gx-l", !!m.x_label); show("#db-gy-l", !!m.y_label); }
  const vernier = dbrVernier(g);
  show("#db-lf-l", g.front === "grating"); show("#db-lr-l", g.rear === "grating"); show("#db-sf-l", g.front === "sampled"); show("#db-sr-l", g.rear === "sampled");
  show("#db-nf-l", g.front !== "facet"); show("#db-nr-l", g.rear !== "facet"); show("#db-np-l, #db-align-l", +g.phase_um > 0);
  $("#db-align").checked = !!g.align; $("#db-align").disabled = !on; if (g.align) $("#db-np").disabled = true;
  $("#db-map-run").textContent = vernier ? "Map the two mirrors" : "Map gratings and phase section";
  show("#db-p1-l", g.front !== "facet" && (g.R1 ?? 1) > 0); show("#db-p2-l", g.rear !== "facet" && (g.R2 ?? 1) > 0);
  $("#db-duty-l").style.display = g.shape === "rect" ? "" : "none"; $("#db-map-bar").style.display = on && (vernier || +g.phase_um > 0) ? "" : "none";
  const L = DB.layers && DB.layers.layers.find((l) => l.name === g.layer); $("#db-depth").placeholder = L ? fmt(L.nm, 4) : "";
  const R0 = S.analysis ? S.analysis.results.R_plane_wave.toFixed(3) : ""; $("#db-r1").placeholder = c.R1 ?? R0; $("#db-r2").placeholder = c.R2 ?? R0;
}
function dbrChanged() { if ($("#tab-dbr").classList.contains("active")) renderDbr(); }
function renderDbr() {
  dbrFromDesign();
  const on = !!dbrOf(S.design).enabled, base = on ? dfbBase() : null; let key = "";
  if (on) { const d = stripIds(S.design); delete d.notes; delete d.name; d.cavity = { ...d.cavity }; delete d.cavity.grating; delete d.cavity.eam; delete d.cavity.pic; key = JSON.stringify([d, base]); }
  if (key !== DB.key) {
    DB.key = key; DB.error = ""; DB.data = null;
    if (on) try { DB.data = call("run_dbr", designJSON(), JSON.stringify(base)).dbr; } catch (e) { DB.error = e.message; }
  }
  const r = DB.data && DB.data.results;
  $("#db-period").placeholder = r ? r.period_nm.toFixed(2) : ""; $("#db-kappa").placeholder = r && r.calculated ? fmt(r.kappa_cm, 3) : ""; $("#db-joint").placeholder = r ? r.joint_overlap.toFixed(3) : "";
  $("#db-np").placeholder = ""; if (r && r.aligned) $("#db-np").value = +r.dn_phase.toFixed(4);
  dbrPlots(); dbrMap(); dbrResults(on);
}
function dbrPlots() {
  const a = $("#plot-dbr-s"), b = $("#plot-dbr-t"), d = DB.data;
  a.style.display = d ? "" : "none"; b.style.display = d && d.tuning ? "" : "none"; if (!d) { Plotly.purge(a); Plotly.purge(b); return; }
  const r = d.results, s = d.spectrum, legend = { orientation: "h", xref: "paper", x: 1, xanchor: "right", yref: "paper", y: 1.01, yanchor: "bottom", bgcolor: "rgba(0,0,0,0)" };
  const refl = (k, end) => ({ type: "scatter", mode: "lines", x: s.wavelength, y: s[k], name: `Reflectance of end ${end}`, line: { color: DB_COLORS[k], width: 2 }, hovertemplate: "%{x:.3f} nm<br>R = %{y:.4f}<extra></extra>" });
  const top = Math.max(...r.modes.map((m) => r.alpha_i + m.alpha_m));
  Plotly.react(a, [refl("front", 1), refl("rear", 2),
    { type: "scatter", mode: "markers", x: r.modes.map((m) => m.wavelength), y: r.modes.map((m) => r.alpha_i + m.alpha_m), name: "Modes", yaxis: "y2", cliponaxis: false,
      marker: { color: DB_COLORS.modes, size: r.modes.map((m, i) => (i ? 8 : 13)), symbol: r.modes.map((m, i) => (i ? "circle" : "star")) }, hovertemplate: "%{x:.3f} nm<br>needs Γg = %{y:.2f} cm⁻¹<extra></extra>" }],
  { font: PLOT_FONT, margin: { l: 66, r: 74, t: 40, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: true, legend,
    xaxis: { ...AXIS, mirror: true, title: { text: "Wavelength (nm)" }, range: [s.wavelength[0], s.wavelength[s.wavelength.length - 1]], tickformat: "~f" },
    yaxis: { ...AXIS, title: { text: "Power reflectance" }, range: [0, 1.02] },
    yaxis2: { overlaying: "y", side: "right", showgrid: false, zeroline: false, showline: true, linecolor: "#444", ticks: "outside", title: { text: "Threshold modal gain (cm⁻¹)", font: { color: DB_COLORS.modes } }, tickfont: { color: DB_COLORS.modes }, range: [0, 1.1 * top] } }, PLOT_CONFIG);
  const t = d.tuning; if (!t) { Plotly.purge(b); return; }
  Plotly.react(b, [{ type: "scatter", mode: "lines", x: t.dn, y: t.bragg, name: "Peak of the gratings", line: { color: DB_COLORS.bragg, width: 1.6, dash: "dash" }, hovertemplate: "%{x:.4f}<br>%{y:.3f} nm<extra></extra>" },
    { type: "scatter", mode: "markers", x: t.dn, y: t.wavelength, customdata: t.smsr_dB, name: "Laser", marker: { color: DB_COLORS.modes, size: 5 }, hovertemplate: "Δn = %{x:.4f}<br>%{y:.3f} nm<br>side-mode suppression %{customdata:.0f} dB<extra></extra>" }],
  { font: PLOT_FONT, margin: { l: 78, r: 20, t: 40, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: true, legend,
    xaxis: { ...AXIS, mirror: true, title: { text: r.aligned ? "Index change of the gratings (phase section set at every point)" : "Index change of the gratings (phase section as entered)" }, range: [0, t.dn[t.dn.length - 1]] },
    yaxis: { ...AXIS, mirror: true, title: { text: "Laser wavelength (nm)" }, tickformat: "~f" } }, PLOT_CONFIG);
}
function dbrMap() {
  const el = $("#plot-dbr-m"); if (DB.map && DB.mkey !== DB.key) DB.map = null;
  const p = DB.map, on = p && $("#db-map-bar").style.display !== "none"; $("#db-map-csv").disabled = !on;
  if (!on) { Plotly.purge(el); el.style.display = "none"; return; }
  el.style.display = "";
  const mir = p.axes === "mirrors", ax = mir ? ["mirror at end 1", "mirror at end 2"] : ["gratings", "phase section"];
  const wl = $("#db-map-show").value === "wavelength", end = p.dn[p.dn.length - 1];
  Plotly.react(el, [{ type: "heatmap", x: p.dn, y: p.dn, z: wl ? p.wavelength : p.smsr_dB, customdata: wl ? p.smsr_dB : p.wavelength, colorscale: wl ? "Viridis" : HT_SCALE, colorbar: { title: { text: wl ? "Wavelength (nm)" : "Side-mode suppression (dB)", side: "right" }, thickness: 14, tickformat: "~f" },
    hovertemplate: `${ax[0]} %{x:.4f}<br>${ax[1]} %{y:.4f}<br>${wl ? "%{z:.3f} nm<br>%{customdata:.0f} dB" : "%{z:.0f} dB<br>%{customdata:.3f} nm"}<extra></extra>` }],
  { font: PLOT_FONT, margin: { l: 82, r: 20, t: 34, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff",
    xaxis: { ...AXIS, showgrid: false, mirror: true, title: { text: `Index change of the ${ax[0]}` }, range: [0, end], constrain: "domain" },
    yaxis: { ...AXIS, showgrid: false, mirror: true, title: { text: `Index change of the ${ax[1]}` }, range: [0, end], constrain: "domain", scaleanchor: "x" } }, PLOT_CONFIG);
}
function dbrResults(on) {
  const k = $("#db-kpis"), out = $("#db-out"), d = DB.data; k.innerHTML = out.innerHTML = ""; $("#db-csv").disabled = !d;
  if (!on) { out.innerHTML = `<p class="note" style="padding-top:12px">Switch on “DBR laser” to add a phase section and grating mirrors to this gain section. Choose “sampled grating” at both ends for an SGDBR laser. The other tabs keep showing the laser without them.</p>`; return; }
  if (!d) { out.innerHTML = `<ul class="rt-chk"><li class="warn">${richText(DB.error)}</li></ul>`; return; }
  const r = d.results, t = dfbTh(r), g = r.grating;
  k.innerHTML = [kpi("Coupling κ", fmt(r.kappa_cm, 3), "cm⁻¹"), kpi("Reflectance, end 1 / 2", `${r.R_front_seen.toFixed(2)} / ${r.R_rear_seen.toFixed(2)}`), kpi("Wavelength", r.wavelength.toFixed(2), "nm"), kpi("Mode spacing", r.mode_spacing_nm.toFixed(2), "nm"),
    ...(t && t.I_th_mA ? [kpi("Threshold current I<sub>th</sub>", fmt(t.I_th_mA, 3), "mA")] : [kpi("Threshold gain g<sub>th</sub>", Math.round(r.g_th), "cm⁻¹")]),
    ...(r.smsr_dB != null ? [kpi(`Side-mode suppression at ${fmt(r.bias, 3)} I<sub>th</sub>`, r.smsr_dB.toFixed(0), "dB")] : []),
    kpi("Slope, facet 1 / 2", `${r.slope_1_W_per_A.toFixed(2)} / ${r.slope_2_W_per_A.toFixed(2)}`, "W/A")].join("");
  const src = r.two_d ? "The gain section uses the 2D mode shown in the Cross-Section tab." : heatRidgeOn() ? "The 2D mode is not solved, so the gain section uses the stack alone. Solve it in the Cross-Section tab to use it here." : "The gain section uses the stack alone.";
  const gr = g ? ` The grooves are ${fmt(g.depth_nm, 3)} nm deep in ${g.layers.map(esc).join(", ")} and filled with ${esc(g.fill)}.` : "";
  out.innerHTML = warnHTML(r.warnings) + `<p class="note">${src}${gr}</p>` + resTable(DB_RES.filter(([, k]) => !DB_SG.includes(k) || r[k] != null), (q) => r[q])
    + `<table class="t" style="margin-top:14px"><thead><tr><th>Mode, by threshold</th><th class="r">Wavelength (nm)</th><th class="r">Loss outside the gain section (cm⁻¹)</th><th class="r">Threshold gain g<sub>th</sub> (cm⁻¹)</th></tr></thead><tbody>${r.modes.map((m, i) =>
      `<tr><td>${i + 1}</td><td class="n">${m.wavelength.toFixed(3)}</td><td class="n">${m.alpha_m.toFixed(2)}</td><td class="n">${Math.round(m.g_th)}</td></tr>`).join("")}</tbody></table>
    <p class="note" style="padding-top:8px">The method and its limits are under Help.</p>`;
}
function dbrCSV() {
  const d = DB.data; if (!d) return; const r = d.results, t = dfbTh(r), s = d.spectrum, u = d.tuning;
  const plain = Object.entries(r).filter(([, v]) => v == null || ["number", "string", "boolean"].includes(typeof v));
  download(`${slug()}_dbr.csv`, csvText([["quantity", "value"], ...plain, ...(t && t.I_th_mA ? [["I_th_mA", t.I_th_mA]] : []), ...(r.grating ? Object.entries(r.grating).map(([k, v]) => [k, Array.isArray(v) ? v.join("; ") : v]) : []), [],
    ["mode", "wavelength_nm", "loss_outside_per_cm", "threshold_gain_per_cm", "efficiency_facet_1", "efficiency_facet_2"], ...r.modes.map((m, i) => [i + 1, m.wavelength, m.alpha_m, m.g_th, m.eta_1, m.eta_2]), [],
    ...(u ? [["index_change_of_gratings", "wavelength_nm", "side_mode_suppression_dB", "bragg_nm"], ...u.dn.map((x, i) => [x, u.wavelength[i], u.smsr_dB[i], u.bragg[i]]), []] : []),
    ["wavelength_nm", "reflectance_end_1", "reflectance_end_2"], ...s.wavelength.map((w, i) => [w, s.front[i], s.rear[i]])]));
}
