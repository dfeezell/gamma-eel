/* Modulator tab: an electroabsorption or Mach-Zehnder modulator behind the laser's output (eel_sim/eam.py). The settings are kept in
 * S.design.cavity.eam. The light comes from the DBR or DFB tab's laser. */
"use strict";
const EA = { data: null, key: "", error: "" };
const EA_DEF = { enabled: false, length_um: 200, gap_um: 50, alpha_cm: 5, passive: null, guide: null, T_facet: 1, type: "ea", r41_pm_V: 0, model: "fk", table: null, urbach_meV: 6, Vbi: 0.8, V_on: 0, V_off: 3, V_max: 5, width_um: null, R_ohm: 50, C_pad_pF: 0.05, I_mA: null };
const EA_NUM = {
  "ea-len": ["length_um", { min: 0, minEx: true, max: 1e5, label: "Length of the modulator", unit: "µm" }], "ea-gap": ["gap_um", { min: 0, max: 1e5, label: "Length of the passive guide", unit: "µm" }],
  "ea-loss": ["alpha_cm", { min: 0, max: 1e4, label: "Passive loss", unit: "cm⁻¹" }], "ea-tf": ["T_facet", { min: 0, minEx: true, max: 1, label: "Transmission of the facet" }],
  "ea-r41": ["r41_pm_V", { min: -100, max: 100, label: "Electro-optic coefficient", unit: "pm/V" }], "ea-urb": ["urbach_meV", { min: 0.5, max: 50, label: "Width of the absorption tail", unit: "meV" }],
  "ea-vbi": ["Vbi", { min: 0, max: 5, label: "Built-in voltage", unit: "V" }], "ea-von": ["V_on", { min: 0, max: 50, label: "Voltage of the on state", unit: "V" }],
  "ea-voff": ["V_off", { min: 0, max: 50, label: "Voltage of the off state", unit: "V" }], "ea-vmax": ["V_max", { min: 0, minEx: true, max: 50, label: "Highest voltage", unit: "V" }],
  "ea-w": ["width_um", { min: 0, minEx: true, max: 1e4, label: "Width of the junction", unit: "µm", blank: true }], "ea-r": ["R_ohm", { min: 0, minEx: true, max: 1e5, label: "Resistance", unit: "Ω" }],
  "ea-c": ["C_pad_pF", { min: 0, max: 1e4, label: "Capacitance of the pad", unit: "pF" }], "ea-i": ["I_mA", { min: 0, max: 1e5, label: "Current of the laser", unit: "mA", blank: true }] };
const EA_SEL = { "ea-type": "type", "ea-model": "model", "ea-pas": "passive" };
const EA_COLORS = { main: "#1f6fb5", second: "#e8590c", on: "#2b8a3e", off: "#c92a2a" };
const EA_SRC = "Coldren Sec. 8.2.4";
const EA_RES = [
  ["Modulator"],
  ["Wavelength", "wavelength", "nm", "of the laser, or the design wavelength", ""],
  ["Loss in the on state", "insertion_dB", "dB", "absorption, passive loss and facet", EA_SRC],
  ["Extinction between on and off", "extinction_dB", "dB", "ratio of the two output powers", EA_SRC],
  ["Steepest slope", "slope_max", "dB/V", "along the curve", ""],
  ["Voltage of the steepest slope", "V_slope", "V", "reverse voltage", ""],
  ["Voltage for a phase of π", "V_pi", "V", "one arm driven from the on state", EA_SRC],
  ["Modal absorption, on", "alpha_on", "cm⁻¹", "without the passive loss", ""],
  ["Modal absorption, off", "alpha_off", "cm⁻¹", "without the passive loss", ""],
  ["Change of the effective index, on to off", "dn_off", "", "absorption, swept-out carriers, electro-optic effect", "Morrison 2007 [19], Bennett 1990 [20]"],
  ["Chirp parameter, on to off", "chirp", "", "−2Δφ/Δln P", "Morrison 2007 [19]"],
  ["Junction"],
  ["Share of the mode in absorbing layers", "confinement", "", "modal per material absorption", ""],
  ["Highest field, off", "F_max_kV_cm", "kV/cm", "from the doping, depletion approximation", ""],
  ["Depleted width, off", "depletion_nm", "nm", "", ""],
  ["Capacitance, off", "C_pF", "pF", "junction and pad", "Coldren Example 8.7"],
  ["3 dB bandwidth, off", "f3dB_GHz", "GHz", "1/(2πRC)", "Coldren Example 8.7"],
  ["Light"],
  ["Laser current", "I_mA", "mA", "", ""],
  ["Power from the laser", "power_in_mW", "mW", "slope × (I − I<sub>th</sub>), end 1", ""],
  ["Output power, on", "power_on_mW", "mW", "", ""],
  ["Output power, off", "power_off_mW", "mW", "", ""],
  ["Photocurrent of the modulator, on", "photocurrent_on_mA", "mA", "one electron per absorbed photon", ""],
  ["Photocurrent of the modulator, off", "photocurrent_off_mA", "mA", "one electron per absorbed photon", ""],
];
const eamOf = (d) => Object.assign({}, EA_DEF, (d.cavity && d.cavity.eam) || {});

function initEamTab() {
  const edit = (fn) => { const g = eamOf(S.design); fn(g); S.design.cavity = { ...S.design.cavity, eam: g }; eamFromDesign(); changed(); };
  $("#ea-on").addEventListener("change", (e) => edit((g) => (g.enabled = e.target.checked)));
  for (const [id, [k, rule]] of Object.entries(EA_NUM)) $("#" + id).addEventListener("change", (e) => {
    const v = rule.blank && e.target.value.trim() === "" && !e.target.validity.badInput ? null : readNum(e.target, rule);
    edit((g) => (g[k] = v));
  });
  for (const [id, k] of Object.entries(EA_SEL)) $("#" + id).addEventListener("change", (e) => edit((g) => { g[k] = e.target.value || null; if (g.type === "mz") g.model = "fk"; }));
  $("#ea-table").addEventListener("change", (e) => {
    const rows = e.target.value.split(/\n/).map((l) => l.trim()).filter(Boolean).map((l) => l.split(/[\s,;]+/).map(Number));
    const bad = rows.findIndex((r) => r.length !== 2 || r.some((v) => !Number.isFinite(v) || v < 0));
    if (bad >= 0) { toast(`Line ${bad + 1} needs two positive numbers: reverse voltage and modal absorption.`, true); return; }
    edit((g) => (g.table = rows));
  });
  $("#ea-csv").addEventListener("click", eamCSV);
}
function eamFromDesign() {
  const g = eamOf(S.design), on = !!g.enabled, show = (sel, v) => $$(sel).forEach((el) => (el.style.display = v ? "" : "none"));
  $("#ea-on").checked = on;
  for (const [id, [k]] of Object.entries(EA_NUM)) { const el = $("#" + id); el.value = g[k] ?? ""; el.dataset.good = el.value; el.disabled = !on; }
  for (const [id, k] of Object.entries(EA_SEL)) { $("#" + id).value = g[k] ?? ""; $("#" + id).disabled = !on; }
  $("#ea-table").value = (g.table || []).map((r) => r.join(", ")).join("\n"); $("#ea-table").disabled = !on;
  $("#ea-model").disabled = !on || g.type === "mz";
  show("#ea-table-row", g.model === "table"); show(".ea-fk", g.model === "fk");
  $("#ea-w").placeholder = S.design.cavity.width_um ?? "";
}
function eamChanged() { if ($("#tab-eam").classList.contains("active")) renderEam(); }
function renderEam() {
  eamFromDesign();
  const on = !!eamOf(S.design).enabled, base = on ? dfbBase() : null; let key = "";
  if (on) { const d = stripIds(S.design); delete d.notes; delete d.name; d.cavity = { ...d.cavity }; delete d.cavity.pic; key = JSON.stringify([d, base]); }
  if (key !== EA.key) {
    EA.key = key; EA.error = ""; EA.data = null;
    if (on) try { EA.data = call("run_eam", designJSON(), JSON.stringify(base)).eam; } catch (e) { EA.error = e.message; }
  }
  $("#ea-i").placeholder = EA.data && EA.data.results.I_mA != null ? fmt(EA.data.results.I_mA, 3) : "";
  eamPlots(); eamResults(on);
}
function eamPlots() {
  const d = EA.data, [a, b, c, f] = ["#plot-eam-t", "#plot-eam-c", "#plot-eam-a", "#plot-eam-f"].map((q) => $(q));
  const have = [d, d && d.curve.dn, d && d.spectrum, d && d.field];
  [a, b, c, f].forEach((el, i) => { el.style.display = have[i] ? "" : "none"; if (!have[i]) Plotly.purge(el); });
  if (!d) return;
  const r = d.results, v = d.curve, end = v.V[v.V.length - 1], legend = { orientation: "h", xref: "paper", x: 1, xanchor: "right", yref: "paper", y: 1.01, yanchor: "bottom", bgcolor: "rgba(0,0,0,0)" };
  const base = { font: PLOT_FONT, margin: { l: 72, r: 20, t: 40, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: true, legend };
  const volts = { ...AXIS, title: { text: "Reverse voltage (V)" }, range: [v.V[0], end] };
  const at = (V) => v.V.reduce((q, x, i) => (Math.abs(x - V) < Math.abs(v.V[q] - V) ? i : q), 0), line = (x, y, name, color, extra) => ({ type: "scatter", mode: "lines", x, y, name, line: { color, width: 2.2 }, ...extra });
  const dot = (V, name, color) => ({ type: "scatter", mode: "markers", cliponaxis: false, x: [v.V[at(V)]], y: [v.transmission_dB[at(V)]], name, marker: { color, size: 11 }, hovertemplate: `${name}: %{x:.2f} V<br>%{y:.2f} dB<extra></extra>` });
  Plotly.react(a, [line(v.V, v.transmission_dB, "Transmission", EA_COLORS.main, { hovertemplate: "%{x:.2f} V<br>%{y:.2f} dB<extra></extra>" }), dot(r.V_on, "On", EA_COLORS.on), dot(r.V_off, "Off", EA_COLORS.off)],
    { ...base, xaxis: { ...volts, mirror: true }, yaxis: { ...AXIS, mirror: true, title: { text: "Transmission, laser to output (dB)" } } }, PLOT_CONFIG);
  if (have[1]) {
    const vis = v.chirp.filter((x) => x != null).map((x) => Math.max(-10, Math.min(10, x))), lo = Math.min(0, ...vis), hi = Math.max(0, ...vis), pad = 0.08 * (hi - lo || 1);
    Plotly.react(b, [line(v.V, v.chirp, "Chirp parameter", EA_COLORS.main, { hovertemplate: "%{x:.2f} V<br>%{y:.2f}<extra></extra>" }), line(v.V, v.dn.map((x) => 1e3 * x), "Index change", EA_COLORS.second, { yaxis: "y2", hovertemplate: "%{x:.2f} V<br>%{y:.3f} × 10⁻³<extra></extra>" })],
      { ...base, margin: { ...base.margin, r: 74 }, xaxis: { ...volts, mirror: true }, yaxis: { ...AXIS, title: { text: "Small-signal chirp parameter", font: { color: EA_COLORS.main } }, tickfont: { color: EA_COLORS.main }, range: [lo - (lo < 0 ? pad : 0), hi + pad] },
        yaxis2: { overlaying: "y", side: "right", showgrid: false, zeroline: false, showline: true, linecolor: "#444", ticks: "outside", title: { text: "Change of n<sub>eff</sub> (10⁻³)", font: { color: EA_COLORS.second } }, tickfont: { color: EA_COLORS.second }, rangemode: "tozero" } }, PLOT_CONFIG);
  }
  if (have[2]) {
    const s = d.spectrum, n = s.V.length, mix = (i) => { const t = i / (n - 1), p = [[165, 200, 230], [31, 111, 181], [16, 42, 92]], k = t < 0.5 ? 0 : 1, u = 2 * t - k; return `rgb(${p[k].map((q, j) => Math.round(q + u * (p[k + 1][j] - q))).join(",")})`; };
    Plotly.react(c, s.V.map((V, i) => line(s.wavelength, s.alpha[i], `${fmt(V, 2)} V`, mix(i), { hovertemplate: `${fmt(V, 2)} V<br>%{x:.1f} nm<br>%{y:.1f} cm⁻¹<extra></extra>` })),
      { ...base, shapes: [{ type: "line", xref: "x", yref: "paper", x0: r.wavelength, x1: r.wavelength, y0: 0, y1: 1, line: { color: "#8a94a6", width: 1.2, dash: "dash" } }],
        xaxis: { ...AXIS, mirror: true, title: { text: `Wavelength (nm); dashed: ${r.laser ? "laser" : "design wavelength"}` }, range: [r.wavelength - 60, r.wavelength + 60], tickformat: "~f" }, yaxis: { ...AXIS, mirror: true, title: { text: "Modal absorption (cm⁻¹)" }, rangemode: "tozero" } }, PLOT_CONFIG);
  }
  if (have[3]) {
    const q = d.field, L = q.z.length - 1;
    Plotly.react(f, [line(q.z, q.on, `On, ${fmt(q.V_on, 2)} V`, EA_COLORS.on, { hovertemplate: "%{x:.0f} nm<br>%{y:.0f} kV/cm<extra></extra>" }), line(q.z, q.off, `Off, ${fmt(q.V_off, 2)} V`, EA_COLORS.off, { hovertemplate: "%{x:.0f} nm<br>%{y:.0f} kV/cm<extra></extra>" })],
      { ...base, xaxis: { ...AXIS, mirror: true, title: { text: "Depth from the top of the passive stack (nm)" }, range: [q.z[0], q.z[L]] }, yaxis: { ...AXIS, mirror: true, title: { text: "Field (kV/cm)" }, rangemode: "tozero" } }, PLOT_CONFIG);
  }
}
function eamResults(on) {
  const k = $("#ea-kpis"), out = $("#ea-out"), d = EA.data; k.innerHTML = out.innerHTML = ""; $("#ea-csv").disabled = !d;
  if (!on) { out.innerHTML = `<p class="note" style="padding-top:12px">Switch on “Modulator” to put a reverse-biased section behind end 1 of the DBR or DFB laser. The other tabs keep showing the laser without it.</p>`; return; }
  if (!d) { out.innerHTML = `<ul class="rt-chk"><li class="warn">${richText(EA.error)}</li></ul>`; return; }
  const r = d.results, one = (v, u, n = 1) => (v == null ? "—" : v.toFixed(n));
  k.innerHTML = [kpi("Extinction", one(r.extinction_dB), "dB"), kpi("Loss when on", one(r.insertion_dB), "dB"), ...(r.type === "mz" ? [kpi("V<sub>π</sub>", one(r.V_pi, "", 2), r.V_pi == null ? "" : "V")] : []),
    ...(r.chirp != null ? [kpi("Chirp, on to off", r.chirp.toFixed(2))] : []), ...(r.f3dB_GHz != null ? [kpi("3 dB bandwidth", one(r.f3dB_GHz), "GHz")] : []),
    ...(r.power_on_mW != null ? [kpi("Output on / off", `${fmt(r.power_on_mW, 2)} / ${fmt(r.power_off_mW, 2)}`, "mW")] : [])].join("");
  const src = r.laser ? `The light comes from end 1 of the ${r.laser} laser${r.power_in_mW == null ? ". Its power needs a gain curve and a stripe width" : ""}.` : "";
  out.innerHTML = warnHTML(r.warnings) + (src ? `<p class="note">${src}</p>` : "") + resTable(EA_RES.filter(([, q]) => q === undefined || r[q] != null).filter((x, i, l) => x[1] !== undefined || (l[i + 1] && l[i + 1][1] !== undefined)), (q) => r[q])
    + `<p class="note" style="padding-top:8px">The method and its limits are under Help.</p>`;
}
function eamCSV() {
  const d = EA.data; if (!d) return; const r = d.results, v = d.curve, s = d.spectrum, f = d.field, p = v.dn_parts, cols = [["reverse_V", v.V], ["transmission_dB", v.transmission_dB], ["modal_absorption_per_cm", v.alpha], ["slope_dB_per_V", v.slope_dB_per_V],
    ...(v.dn ? [["index_change", v.dn], ...Object.entries(p).map(([k, q]) => [`index_change_${k.replace("-", "_")}`, q]), ["chirp", v.chirp]] : []), ...(v.f3dB_GHz ? [["bandwidth_GHz", v.f3dB_GHz]] : [])];
  const plain = Object.entries(r).filter(([, q]) => q == null || ["number", "string", "boolean"].includes(typeof q));
  download(`${slug()}_modulator.csv`, csvText([["quantity", "value"], ...plain, [], cols.map((c) => c[0]), ...v.V.map((_, i) => cols.map((c) => c[1][i])),
    ...(s ? [[], ["wavelength_nm", ...s.V.map((V) => `modal_absorption_per_cm_at_${+V.toFixed(3)}_V`)], ...s.wavelength.map((w, i) => [w, ...s.alpha.map((a) => a[i])])] : []),
    ...(f ? [[], ["depth_nm", "field_on_kV_per_cm", "field_off_kV_per_cm"], ...f.z.map((z, i) => [z, f.on[i], f.off[i]])] : [])]));
}
