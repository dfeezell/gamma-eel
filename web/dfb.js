/* DFB tab: coupling coefficient, modes, spectrum and power along a DFB laser (eel_sim/grating.py). The settings are kept in
 * S.design.cavity.grating. When the Cross-Section tab holds an up-to-date mode, its gain, losses and index are used. */
"use strict";
const DF = { data: null, key: "", error: "", phases: null, pkey: "" };
const DF_DEF = { enabled: false, layer: null, depth_nm: null, shape: "rect", duty: 0.5, order: 1, period_nm: null, kappa_cm: null, shift: 0.25, shift_at: 0.5, R1: 0, R2: 0, phase1_deg: 0, phase2_deg: 0, bias: 4 };
const DF_NUM = {
  "df-depth": ["depth_nm", { min: 0, minEx: true, max: 1e4, label: "Groove depth", unit: "nm", blank: true }],
  "df-duty": ["duty", { min: 0, max: 1, label: "Duty cycle" }], "df-order": ["order", { min: 1, max: 20, int: true, label: "Grating order" }],
  "df-period": ["period_nm", { min: 0, minEx: true, max: 1e5, label: "Grating period", unit: "nm", blank: true }],
  "df-kappa": ["kappa_cm", { min: 0, max: 1e5, label: "Coupling coefficient", unit: "cm⁻¹", blank: true }],
  "df-shift": ["shift", { min: -1, max: 1, label: "Phase shift", unit: "λ" }], "df-at": ["shift_at", { min: 0, max: 1, label: "Position of the phase shift" }],
  "df-r1": ["R1", { min: 0, max: 1, label: "Facet reflectance R₁", blank: true }], "df-r2": ["R2", { min: 0, max: 1, label: "Facet reflectance R₂", blank: true }],
  "df-p1": ["phase1_deg", { min: -360, max: 360, label: "Facet phase", unit: "°" }], "df-p2": ["phase2_deg", { min: -360, max: 360, label: "Facet phase", unit: "°" }],
  "df-bias": ["bias", { min: 1, minEx: true, max: 1000, label: "Current over threshold" }] };
const DF_SEL = { "df-layer": "layer", "df-shape": "shape" };
const DF_COLORS = { total: "#18202b", forward: "#1f6fb5", backward: "#e8590c", line: "#1f6fb5" };
const DF_RES = [
  ["Grating"],
  ["Coupling coefficient κ", "kappa_cm", "cm⁻¹", "from n<sub>eff</sub> along one period, or entered", "Coldren Sec. 6.4"],
  ["κL", "kL", "", "", ""],
  ["Period", "period_nm", "nm", "mλ/(2n), or entered", "Coldren Sec. 3.7"],
  ["Mean effective index", "n_mean", "", "over one period", ""],
  ["Bragg wavelength", "bragg_nm", "nm", "with the group index", ""],
  ["Splitting of the two stop-band modes", "stopband_nm", "nm", "nearest modes on the two sides of the Bragg wavelength", ""],
  ["Threshold and output"],
  ["Wavelength of the laser mode", "wavelength", "nm", "mode with the lowest threshold gain", "coupled-wave equations [14]"],
  ["Mirror loss α<sub>m</sub> (net modal gain needed)", "alpha_m", "cm⁻¹", "", "coupled-wave equations [14]"],
  ["Internal loss α<sub>i</sub>", "alpha_i", "cm⁻¹", "same as without the grating, except for the carriers' part", ""],
  ["Threshold modal gain Γg<sub>th</sub>", "modal_gain_th", "cm⁻¹", "α<sub>i</sub> + α<sub>m</sub>", "Coldren Eq. 2.25"],
  ["Threshold material gain g<sub>th</sub>", "g_th", "cm⁻¹", "(α<sub>i</sub> + α<sub>m</sub>)/Γ", "Coldren Eq. 2.25"],
  ["Lead over the next mode", "margin_cm", "cm⁻¹", "extra modal gain that mode needs", ""],
  ["Side-mode suppression", "smsr_dB", "dB", "at the chosen current", "Coldren Eqs. 3.85, 3.89"],
  ["Differential efficiency η<sub>d</sub> (both facets)", "eta_d", "", "η<sub>i</sub>α<sub>m</sub>/(α<sub>i</sub> + α<sub>m</sub>)", "Coldren Ch. 2"],
  ["Share of the output from facet 1, F<sub>1</sub>", "F1", "", "from the waves at the facets", ""],
  ["Slope efficiency, facet 1", "slope_1_W_per_A", "W/A", "F<sub>1</sub>η<sub>d</sub>hν/q", ""],
  ["Slope efficiency, facet 2", "slope_2_W_per_A", "W/A", "(1 − F<sub>1</sub>)η<sub>d</sub>hν/q", ""],
  ["Peak power density over the average", "peak_to_mean", "", "along the laser", ""],
];
const dfbOf = (d) => Object.assign({}, DF_DEF, (d.cavity && d.cavity.grating) || {});
const dfbBase = () => { const r = ffRidge(); if (!r) return null; const b = { ...r }; delete b.far_field; return b; };
const dfbTh = (r) => (r.active_model && r.active_model.threshold) || null;

function initDfbTab() {
  const edit = (fn) => { const g = dfbOf(S.design); fn(g); S.design.cavity = { ...S.design.cavity, grating: g }; dfbFromDesign(); changed(); };
  $("#df-on").addEventListener("change", (e) => edit((g) => {
    g.enabled = e.target.checked;
    if (g.enabled && !g.layer) { const q = DF.layers; if (q && q.suggested) { g.layer = q.suggested; g.depth_nm = q.depth_nm; } }
  }));
  for (const [id, [k, rule]] of Object.entries(DF_NUM)) $("#" + id).addEventListener("change", (e) => {
    const v = rule.blank && e.target.value.trim() === "" && !e.target.validity.badInput ? null : readNum(e.target, rule);
    edit((g) => (g[k] = v));
  });
  for (const [id, k] of Object.entries(DF_SEL)) $("#" + id).addEventListener("change", (e) => edit((g) => (g[k] = e.target.value || null)));
  $("#df-csv").addEventListener("click", dfbCSV);
  $("#df-ph-run").addEventListener("click", () => withBusy(() => {
    const key = dfbPhaseKey();
    try { DF.phases = call("run_dfb", designJSON(), JSON.stringify(dfbBase()), 16).dfb.phases; DF.pkey = key; } catch (e) { DF.phases = null; toast(e.message, true); }
    dfbPhases();
  }, "Solving all facet phases…"));
  $("#df-ph-csv").addEventListener("click", () => {
    const p = DF.phases; if (!p) return;
    const map = (name, M) => [[`${name}; phase at facet 1 (deg) \\ phase at facet 2 (deg)`, ...p.deg], ...M.map((r, i) => [p.deg[i], ...r])];
    download(`${slug()}_dfb_facet_phases.csv`, csvText([...map("lead over the next mode in 1/cm", p.margin_cm), [], ...map("wavelength in nm", p.wavelength)]));
  });
}
function dfbFromDesign() {
  const g = dfbOf(S.design), on = !!g.enabled, c = S.design.cavity;
  DF.layers = null; try { DF.layers = call("grating_layers", designJSON()); } catch (e) { /* the message shows with the results */ }
  const names = DF.layers ? DF.layers.layers.map((l) => l.name) : []; if (g.layer && !names.includes(g.layer)) names.unshift(g.layer);
  $("#df-layer").innerHTML = `<option value="">choose…</option>` + names.map((n) => `<option value="${esc(n)}">${esc(n)}</option>`).join("");
  $("#df-on").checked = on;
  for (const [id, [k]] of Object.entries(DF_NUM)) { const el = $("#" + id); el.value = g[k] ?? ""; el.dataset.good = el.value; el.disabled = !on; }
  for (const [id, k] of Object.entries(DF_SEL)) { $("#" + id).value = g[k] ?? ""; $("#" + id).disabled = !on; }
  const L = DF.layers && DF.layers.layers.find((l) => l.name === g.layer); $("#df-depth").placeholder = L ? fmt(L.nm, 1) : "";
  $("#df-duty-l").style.display = g.shape === "rect" ? "" : "none";
  const R0 = S.analysis ? S.analysis.results.R_plane_wave.toFixed(3) : "";
  $("#df-r1").placeholder = c.R1 ?? R0; $("#df-r2").placeholder = c.R2 ?? R0;
  const cut = (g.R1 ?? 1) > 0 || (g.R2 ?? 1) > 0;
  $$("#tab-dfb .df-ph").forEach((el) => (el.style.display = cut ? "" : "none")); $("#df-ph-bar").style.display = on && cut ? "" : "none";
}
function dfbPhaseKey() { const d = JSON.parse(stripKey()); delete d.cavity.grating.phase1_deg; delete d.cavity.grating.phase2_deg; delete d.cavity.grating.bias; return JSON.stringify([d, dfbBase()]); }
function stripKey() { const d = stripIds(S.design); d.cavity = { ...d.cavity, grating: { ...dfbOf(S.design) } }; delete d.cavity.eam; delete d.cavity.pic; delete d.notes; delete d.name; return JSON.stringify(d); }
function dfbChanged() { if ($("#tab-dfb").classList.contains("active")) renderDfb(); }
function renderDfb() {
  dfbFromDesign();
  const on = dfbOf(S.design).enabled, base = on ? dfbBase() : null, key = on ? stripKey() + JSON.stringify(base) : "";
  if (key !== DF.key) {
    DF.key = key; DF.error = ""; DF.data = null;
    if (on) try { DF.data = call("run_dfb", designJSON(), JSON.stringify(base)).dfb; } catch (e) { DF.error = e.message; }
  }
  const r = DF.data && DF.data.results;
  $("#df-period").placeholder = r ? r.period_nm.toFixed(2) : ""; $("#df-kappa").placeholder = r && r.calculated ? fmt(r.kappa_cm, 1) : "";
  dfbPlots(); dfbResults(on); dfbPhases();
}
function dfbPlots() {
  const a = $("#plot-dfb-s"), b = $("#plot-dfb-z"), d = DF.data;
  a.style.display = b.style.display = d ? "" : "none"; if (!d) { Plotly.purge(a); Plotly.purge(b); return; }
  const r = d.results, s = d.spectrum, legend = { orientation: "h", xref: "paper", x: 1, xanchor: "right", yref: "paper", y: 1.01, yanchor: "bottom", bgcolor: "rgba(0,0,0,0)" };
  Plotly.react(a, [{ type: "scatter", mode: "lines", x: s.wavelength, y: s.dB, line: { color: DF_COLORS.line, width: 2 }, hovertemplate: "%{x:.3f} nm<br>%{y:.1f} dB<extra></extra>" }],
  { font: PLOT_FONT, margin: { l: 66, r: 20, t: 34, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: false,
    shapes: [{ type: "line", xref: "x", yref: "paper", x0: r.bragg_nm, x1: r.bragg_nm, y0: 0, y1: 1, line: { color: "#8a94a6", width: 1.2, dash: "dash" } }],
    annotations: [{ xref: "x", yref: "paper", x: r.bragg_nm, y: 1, yanchor: "bottom", text: "Bragg wavelength", showarrow: false, font: { size: 12, color: "#4a5566" } }],
    xaxis: { ...AXIS, mirror: true, title: { text: "Wavelength (nm)" }, range: [s.wavelength[0], s.wavelength[s.wavelength.length - 1]], tickformat: "~f", hoverformat: ".3f" },
    yaxis: { ...AXIS, mirror: true, title: { text: "Transmission at 98% of threshold (dB)" } } }, PLOT_CONFIG);
  const p = d.profile, line = (k, name, dash) => ({ type: "scatter", mode: "lines", x: p.z_um, y: p[k], name, line: { color: DF_COLORS[k], width: 2.2, dash }, hovertemplate: "%{x:.1f} µm<br>%{y:.3f}<extra></extra>" });
  Plotly.react(b, [line("total", "Both waves", "solid"), line("forward", "Toward facet 2", "solid"), line("backward", "Toward facet 1", "solid")],
  { font: PLOT_FONT, margin: { l: 66, r: 20, t: 40, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: true, legend,
    xaxis: { ...AXIS, mirror: true, title: { text: "Position along the laser from facet 1 (µm)" }, range: [0, r.length_um] },
    yaxis: { ...AXIS, mirror: true, title: { text: "Power (average of both = 1)" }, rangemode: "tozero" } }, PLOT_CONFIG);
}
function dfbResults(on) {
  const k = $("#df-kpis"), out = $("#df-out"), d = DF.data; k.innerHTML = out.innerHTML = ""; $("#df-csv").disabled = !d;
  if (!on) { out.innerHTML = `<p class="note" style="padding-top:12px">Switch on “DFB grating” to etch a grating into a layer of the stack and solve the laser's modes. The other tabs keep showing the laser without a grating.</p>`; return; }
  if (!d) { out.innerHTML = `<ul class="rt-chk"><li class="warn">${richText(DF.error)}</li></ul>`; return; }
  const r = d.results, t = dfbTh(r), g = r.grating;
  k.innerHTML = [kpi("Coupling κ", fmt(r.kappa_cm, 1), "cm⁻¹"), kpi("κL", r.kL.toFixed(2)), kpi("Wavelength", r.wavelength.toFixed(2), "nm"), kpi("Mirror loss α<sub>m</sub>", r.alpha_m.toFixed(1), "cm⁻¹"),
    ...(t && t.I_th_mA ? [kpi("Threshold current I<sub>th</sub>", fmt(t.I_th_mA, 1), "mA")] : [kpi("Threshold gain g<sub>th</sub>", Math.round(r.g_th), "cm⁻¹")]),
    ...(r.margin_cm != null ? [kpi("Lead over the next mode", r.margin_cm.toFixed(1), "cm⁻¹"), kpi(`Side-mode suppression at ${fmt(r.bias, 1)} I<sub>th</sub>`, r.smsr_dB == null ? "—" : r.smsr_dB.toFixed(0), "dB")] : []),
    kpi("Slope, facet 1 / 2", `${r.slope_1_W_per_A.toFixed(2)} / ${r.slope_2_W_per_A.toFixed(2)}`, "W/A")].join("");
  const src = r.two_d ? "Gain, losses and index are those of the 2D mode shown in the Cross-Section tab." : heatRidgeOn() ? "The 2D mode is not solved, so the stack alone is used. Solve it in the Cross-Section tab to use it here." : "Gain, losses and index are those of the stack alone.";
  const gr = g ? ` The grooves are ${fmt(g.depth_nm, 1)} nm deep in ${g.layers.map(esc).join(", ")} and filled with ${esc(g.fill)}; n<sub>eff</sub> is ${g.n_crest.toFixed(4)} at a crest and ${g.n_groove.toFixed(4)} ${dfbOf(S.design).shape === "rect" ? "in" : "at the bottom of"} a groove.` : "";
  out.innerHTML = warnHTML(r.warnings) + `<p class="note">${src}${gr}</p>` + resTable(DF_RES, (q) => r[q])
    + `<table class="t" style="margin-top:14px"><thead><tr><th>Mode, by threshold</th><th class="r">Wavelength (nm)</th><th class="r">Mirror loss (cm⁻¹)</th><th class="r">Threshold gain g<sub>th</sub> (cm⁻¹)</th><th class="r">Share from facet 1 (%)</th></tr></thead><tbody>${r.modes.map((m, i) =>
      `<tr><td>${i + 1}</td><td class="n">${m.wavelength.toFixed(3)}</td><td class="n">${m.alpha_m.toFixed(2)}</td><td class="n">${Math.round(m.g_th)}</td><td class="n">${(100 * m.F1).toFixed(1)}</td></tr>`).join("")}</tbody></table>
    <p class="note" style="padding-top:8px">The method and its limits are under Help.</p>`;
}
function dfbPhases() {
  const el = $("#plot-dfb-p"), note = $("#df-ph-note"), g = dfbOf(S.design);
  if (DF.phases && (!DF.data || DF.pkey !== dfbPhaseKey())) DF.phases = null;
  const p = DF.phases, show = p && $("#df-ph-bar").style.display !== "none"; $("#df-ph-csv").disabled = !show;
  if (!show) { Plotly.purge(el); el.style.display = "none"; note.textContent = "Solves 16 × 16 combinations, which takes some seconds."; return; }
  el.style.display = "";
  const v = p.margin_cm.flat().filter((x) => x != null).sort((a, b) => a - b), part = (x) => Math.round((100 * v.filter((y) => y >= x).length) / v.length);
  note.textContent = `Lead over the next mode: median ${fmt(v[Math.floor(v.length / 2)], 1)} cm⁻¹; at least 1 cm⁻¹ for ${part(1)}% and 5 cm⁻¹ for ${part(5)}% of the phases.`;
  const ax = [...p.deg, 360], wrap = (M) => [...M, M[0]].map((r) => [...r, r[0]]), w = (x) => ((x % 360) + 360) % 360;
  Plotly.react(el, [{ type: "heatmap", x: ax, y: ax, z: wrap(p.margin_cm), customdata: wrap(p.wavelength), zsmooth: "best", colorscale: HT_SCALE, zmin: 0, colorbar: { title: { text: "Lead over the next mode (cm⁻¹)", side: "right" }, thickness: 14 },
    hovertemplate: "facet 1: %{y}°<br>facet 2: %{x}°<br>lead = %{z:.2f} cm⁻¹<br>%{customdata:.2f} nm<extra></extra>" },
  { type: "scatter", mode: "markers", cliponaxis: false, x: [w(g.phase2_deg)], y: [w(g.phase1_deg)], marker: { symbol: "circle-open", size: 13, color: "#18202b", line: { width: 2.5 } }, hovertemplate: "phases entered above<extra></extra>" }],
  { font: PLOT_FONT, margin: { l: 66, r: 20, t: 34, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: false,
    xaxis: { ...AXIS, showgrid: false, mirror: true, range: [0, 360], title: { text: "Phase at facet 2 (°)" }, dtick: 90, constrain: "domain" },
    yaxis: { ...AXIS, showgrid: false, mirror: true, range: [0, 360], title: { text: "Phase at facet 1 (°)" }, dtick: 90, constrain: "domain", scaleanchor: "x" } }, PLOT_CONFIG);
}
function dfbCSV() {
  const d = DF.data; if (!d) return; const r = d.results, t = dfbTh(r), p = d.profile, s = d.spectrum;
  const plain = Object.entries(r).filter(([, v]) => v == null || ["number", "string", "boolean"].includes(typeof v));
  download(`${slug()}_dfb.csv`, csvText([["quantity", "value"], ...plain, ...(t && t.I_th_mA ? [["I_th_mA", t.I_th_mA]] : []), ...(r.grating ? Object.entries(r.grating).map(([k, v]) => [k, Array.isArray(v) ? v.join("; ") : v]) : []), [],
    ["mode", "wavelength_nm", "delta_L", "mirror_loss_per_cm", "threshold_gain_per_cm", "share_facet_1"], ...r.modes.map((m, i) => [i + 1, m.wavelength, m.delta_L, m.alpha_m, m.g_th, m.F1]), [],
    ["z_um", "power_both", "power_toward_facet_2", "power_toward_facet_1"], ...p.z_um.map((z, i) => [z, p.total[i], p.forward[i], p.backward[i]]), [],
    ["wavelength_nm", "transmission_dB"], ...s.wavelength.map((w, i) => [w, s.dB[i]])]));
}
