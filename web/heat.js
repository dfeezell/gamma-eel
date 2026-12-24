/* Heat tab: temperature in the cross-section for p-side up or p-side down mounting (eel_sim/heat.py) and, once the 2D mode is solved, the
 * output power with self-heating. The settings are kept in S.design.ridge.heat. */
"use strict";
const HT = { data: null, outline: null, key: "", error: "" };
const HT_DEF = { enabled: false, mount: "n", substrate_um: 100, chip_um: 300, solder: { material: "AuSn", thickness_um: 3 }, fill_sides: true,
  submount: { material: "AlN_ceramic", thickness_um: 0, width_um: null }, extra_K_per_W: 0, sink_C: null, conductivity: {},
  current_mA: null, voltage_V: null, series_ohm: 0, T0_K: null, T1_K: null };
const HT_NUM = {
  "ht-chip": [(h) => h.chip_um, (h, v) => (h.chip_um = v), { min: 0, minEx: true, max: 1e5, label: "Chip width", unit: "µm" }],
  "ht-tsub": [(h) => h.substrate_um, (h, v) => (h.substrate_um = v), { min: 0, minEx: true, max: 1e4, label: "Substrate thickness", unit: "µm" }],
  "ht-tsol": [(h) => h.solder.thickness_um, (h, v) => (h.solder.thickness_um = v), { min: 0, max: 1000, label: "Solder thickness", unit: "µm" }],
  "ht-tsm": [(h) => h.submount.thickness_um, (h, v) => (h.submount.thickness_um = v), { min: 0, max: 1e5, label: "Submount thickness", unit: "µm" }],
  "ht-wsm": [(h) => h.submount.width_um, (h, v) => (h.submount.width_um = v), { min: 0, minEx: true, max: 1e6, label: "Submount width", unit: "µm", blank: true }],
  "ht-ext": [(h) => h.extra_K_per_W, (h, v) => (h.extra_K_per_W = v), { min: 0, max: 1e4, label: "Package resistance", unit: "K/W" }],
  "ht-sink": [(h) => h.sink_C, (h, v) => (h.sink_C = v), { min: -273, max: 1000, label: "Heat sink temperature", unit: "°C", blank: true }],
  "ht-i": [(h) => h.current_mA, (h, v) => (h.current_mA = v), { min: 0, minEx: true, max: 1e6, label: "Current", unit: "mA", blank: true }],
  "ht-v": [(h) => h.voltage_V, (h, v) => (h.voltage_V = v), { min: 0, minEx: true, max: 100, label: "Diode voltage", unit: "V", blank: true }],
  "ht-rs": [(h) => h.series_ohm, (h, v) => (h.series_ohm = v), { min: 0, max: 1e4, label: "Series resistance", unit: "Ω" }],
  "ht-t0": [(h) => h.T0_K, (h, v) => (h.T0_K = v), { min: 0, minEx: true, max: 1e5, label: "T₀", unit: "K", blank: true }],
  "ht-t1": [(h) => h.T1_K, (h, v) => (h.T1_K = v), { min: 0, minEx: true, max: 1e5, label: "T₁", unit: "K", blank: true }] };
const HT_SEL = { "ht-mount": [(h) => h.mount, (h, v) => (h.mount = v)], "ht-sol": [(h) => h.solder.material, (h, v) => (h.solder.material = v)],
  "ht-sm": [(h) => h.submount.material, (h, v) => (h.submount.material = v)] };
const HT_SCALE = [[0, "#ffffff"], [0.08, "#e7f0fb"], [0.3, "#8fc1ec"], [0.55, "#fcc65a"], [0.8, "#e8590c"], [1, "#a61e1e"]];

function heatOf(d) {
  const h = Object.assign(JSON.parse(JSON.stringify(HT_DEF)), JSON.parse(JSON.stringify((d.ridge && d.ridge.heat) || {})));
  h.solder = Object.assign({}, HT_DEF.solder, h.solder); h.submount = Object.assign({}, HT_DEF.submount, h.submount); h.conductivity = h.conductivity || {};
  return h;
}
const heatRidgeOn = () => !!(S.design.ridge && S.design.ridge.enabled);
// threshold and slope of the lateral mode shown in the Cross-Section tab, when it is up to date
function heatLaser() {
  const r = RG.data && !ridgeStale() ? RG.data.results : null, t = r && r.active_model && r.active_model.threshold;
  return t && t.I_th_mA && r.slope_1_W_per_A != null ? { I_th_mA: t.I_th_mA, slope_W_per_A: r.slope_1_W_per_A + r.slope_2_W_per_A } : null;
}
function initHeatTab() {
  const opts = call("heat_materials").mounts.map((m) => `<option value="${m.key}">${esc(m.label)}</option>`).join("");
  $("#ht-sol").innerHTML = $("#ht-sm").innerHTML = opts;
  const edit = (fn) => { const r = ridgeOf(S.design), h = heatOf(S.design); fn(h); r.heat = h; S.design.ridge = r; heatFromDesign(); changed(); };
  HT.edit = edit;
  $("#ht-on").addEventListener("change", (e) => edit((h) => (h.enabled = e.target.checked)));
  $("#ht-fill").addEventListener("change", (e) => edit((h) => (h.fill_sides = e.target.checked)));
  for (const [id, [, put, rule]] of Object.entries(HT_NUM)) $("#" + id).addEventListener("change", (e) => {
    const v = rule.blank && e.target.value.trim() === "" && !e.target.validity.badInput ? null : readNum(e.target, rule);
    edit((h) => put(h, v));
  });
  for (const [id, [, put]] of Object.entries(HT_SEL)) $("#" + id).addEventListener("change", (e) => edit((h) => put(h, e.target.value)));
  $("#ht-view").addEventListener("change", heatMap);
  $("#ht-csv").addEventListener("click", () => heatCSV(false)); $("#ht-csv-f").addEventListener("click", () => heatCSV(true));
  $("#ht-out").addEventListener("change", (e) => {                    // a conductivity typed into the table
    const m = e.target.dataset && e.target.dataset.k; if (!m) return;
    const v = e.target.value.trim() === "" ? null : readNum(e.target, { min: 0, minEx: true, max: 1e5, label: "Thermal conductivity", unit: "W/(m K)" });
    edit((h) => { if (v == null) delete h.conductivity[m]; else h.conductivity[m] = v; });
  });
}
function heatFromDesign() {
  const h = heatOf(S.design), ridge = heatRidgeOn(), on = ridge && h.enabled; $("#ht-on").checked = h.enabled && ridge; $("#ht-on").disabled = !ridge;
  for (const [id, [get]] of Object.entries(HT_NUM)) { const el = $("#" + id); el.value = get(h) ?? ""; el.dataset.good = el.value; el.disabled = !on; }
  for (const [id, [get]] of Object.entries(HT_SEL)) { $("#" + id).value = get(h); $("#" + id).disabled = !on; }
  $("#ht-fill").checked = !!h.fill_sides; $("#ht-fill").disabled = !on; $("#ht-fill-l").style.display = h.mount === "p" ? "" : "none";
  $("#ht-sink").placeholder = S.design.temperature ?? ""; $("#ht-wsm").placeholder = h.chip_um;
  $("#ht-v").placeholder = (1239.84 / S.design.design_wavelength).toFixed(2);
}
function heatChanged() { if ($("#tab-heat").classList.contains("active")) renderHeat(); }
function renderHeat() {
  heatFromDesign();
  const h = heatOf(S.design), on = heatRidgeOn() && h.enabled, laser = on ? heatLaser() : null, key = JSON.stringify([stripIds(S.design), laser]);
  if (!on) { HT.data = null; HT.key = ""; HT.error = ""; }
  else if (key !== HT.key) {
    HT.key = key; HT.error = ""; HT.data = null;
    try { HT.data = call("run_heat", designJSON(), JSON.stringify(laser)).heat; HT.outline = call("ridge_outline", designJSON()).outline; } catch (e) { HT.error = e.message; }
  }
  $("#ht-i").placeholder = laser ? fmt(2 * laser.I_th_mA, 1) : "2 Iₜₕ";
  heatMap(); heatPower(); heatResults(on);
}
function heatMap() {
  const el = $("#plot-heat"), d = HT.data; if (!d) { Plotly.purge(el); el.style.display = "none"; return; }
  el.style.display = "";
  const near = $("#ht-view").value === "near", m = d.maps[near ? "near" : "all"], k = 1e-3, down = d.mount === "p", b = d.box;
  const f = d.op ? d.op.heat_mW / 1000 : 1, add = d.op ? d.sink_C + d.R_extra * f : 0;   // °C at the current, or K per W
  const z = m.T.map((r) => r.map((v) => (v == null ? null : add + v * f)));
  const line = { width: 0.8, color: "rgba(20,30,45,0.55)" }, rect = (x, y0, y1) => ({ type: "rect", xref: "x", yref: "y", x0: -x * k, x1: x * k, y0: y0 * k, y1: y1 * k, line, layer: "above" });
  const shapes = [rect(b.chip, b.base, b.top)];
  if (b.solder) shapes.push(down ? rect(b.chip, b.top, b.top + b.solder) : rect(b.chip, b.base - b.solder, b.base));
  if (near && HT.outline) shapes.push(...HT.outline.polygons.filter((p) => p.kind !== "outside" && !(p.kind === "layer" && Math.abs(p.z[0] - p.z[2]) < 20 && !p.active)).map((p) =>
    ({ type: "path", path: "M" + p.x.map((x, i) => `${((Math.abs(x) >= HT.outline.half_nm - 1e-6 ? Math.sign(x) * m.x[m.x.length - 1] : x) * k).toFixed(5)},${(p.z[i] * k).toFixed(5)}`).join("L") + "Z", xref: "x", yref: "y", layer: "above", line: { ...line, width: 0.6 } })));
  const xr = [m.x[0] * k, m.x[m.x.length - 1] * k], yr = [m.z[0] * k, m.z[m.z.length - 1] * k], unit = d.op ? "°C" : "K/W";
  Plotly.react(el, [{ type: "heatmap", x: m.x.map((v) => v * k), y: m.z.map((v) => v * k), z, zsmooth: "best", colorscale: HT_SCALE, colorbar: { title: { text: d.op ? "Temperature (°C)" : "Temperature rise (K per W of heat)", side: "right" }, thickness: 14 },
    hovertemplate: `x = %{x:.2f} µm<br>z = %{y:.2f} µm<br>%{z:.2f} ${unit}<extra></extra>` }],
  { font: PLOT_FONT, margin: { l: 66, r: 20, t: 34, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", shapes,
    xaxis: { ...AXIS, showgrid: false, mirror: true, title: { text: "Lateral position x (µm)" }, range: xr, constrain: "domain" },
    yaxis: { ...AXIS, showgrid: false, mirror: true, title: { text: "Height from the surface (µm)" }, range: down ? [yr[1], yr[0]] : yr, constrain: "domain", scaleanchor: "x", scaleratio: 1 } }, PLOT_CONFIG);
}
function heatPower() {
  const el = $("#plot-ht-li"), d = HT.data, c = d && d.cw; el.style.display = c ? "" : "none"; if (!c) { Plotly.purge(el); return; }
  const top = Math.max(...c.P, 1e-6), hasT = d.op.P_mW > 0;
  Plotly.react(el, [{ type: "scatter", mode: "lines", x: c.I, y: c.P, name: "Continuous, with heating", line: { color: "#e8590c", width: 2.4 }, customdata: c.dT, hovertemplate: "%{x:.1f} mA<br>%{y:.2f} mW<br>wells %{customdata:.1f} K above the heat sink<extra></extra>" },
    { type: "scatter", mode: "lines", x: c.I, y: c.P0, name: "Without heating", line: { color: "#1f6fb5", width: 2, dash: "dash" }, hovertemplate: "%{x:.1f} mA<br>%{y:.2f} mW<extra></extra>" },
    ...(hasT ? [{ type: "scatter", mode: "markers", x: [d.op.I_mA], y: [d.op.P_mW], name: "Chosen current", marker: { color: "#a61e1e", size: 9 }, hovertemplate: "%{x:.1f} mA<br>%{y:.2f} mW<extra></extra>" }] : [])],
  { font: PLOT_FONT, margin: { l: 66, r: 20, t: 40, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: true,
    xaxis: { ...AXIS, mirror: true, title: { text: "Current (mA)" }, range: [0, c.I[c.I.length - 1]] },
    yaxis: { ...AXIS, mirror: true, title: { text: "Output power, both facets (mW)" }, range: [0, Math.min(1.6 * top, 1.05 * Math.max(...c.P0)) || 1] },
    legend: { orientation: "h", xref: "paper", x: 1, xanchor: "right", yref: "paper", y: 1.01, yanchor: "bottom", bgcolor: "rgba(0,0,0,0)" } }, PLOT_CONFIG);
}
function heatResults(on) {
  const k = $("#ht-kpis"), out = $("#ht-out"), d = HT.data; k.innerHTML = out.innerHTML = "";
  $("#ht-csv").disabled = $("#ht-csv-f").disabled = !d;
  if (!heatRidgeOn()) { out.innerHTML = `<p class="note" style="padding-top:12px">Set up a ridge or buried heterostructure in the Cross-Section (2D) tab first. Heat is solved in that cross-section.</p>`; return; }
  if (!on) { out.innerHTML = `<p class="note" style="padding-top:12px">Switch on “Calculate heat flow” to get the thermal resistance and the temperature in the cross-section.</p>`; return; }
  if (!d) { out.innerHTML = `<ul class="rt-chk"><li class="warn">${richText(HT.error)}</li></ul>`; return; }
  const o = d.op, c = d.cw;
  k.innerHTML = [kpi("Thermal resistance R<sub>th</sub>", fmt(d.R_th, 1), "K/W"),
    ...(o ? [kpi(`Wells above the heat sink at ${fmt(o.I_mA, 1)} mA`, fmt(o.dT, 1), "K"), kpi("Well temperature", fmt(o.T_well_C, 1), "°C"), kpi("Output power", fmt(o.P_mW, 2), "mW"), kpi("Wall-plug efficiency", fmt(100 * o.wall_plug, 1), "%"),
      kpi(c.rolls_over ? "Highest power" : "Power at the end of the curve", c.P_max_mW > 0 ? `${fmt(c.P_max_mW, 1)} mW at ${fmt(c.I_max_mA, 0)}` : "—", c.P_max_mW > 0 ? "mA" : "")] : [])].join("");
  const note = o ? "" : "The output power with heating needs a threshold current: solve the 2D modes in the Cross-Section tab, with a gain curve chosen. Until then the map shows kelvin per watt of heat.";
  const rows = [["Chip, solder and submount", d.R_chip], ["Heat sink and package (entered)", d.R_extra], ["Total, average of the pumped wells", d.R_th], ["Total, hottest point of the wells", d.R_peak]];
  out.innerHTML = (note ? `<p class="note">${note}</p>` : "") + warnHTML(d.warnings)
    + `<table class="t"><thead><tr><th>Thermal resistance, ${d.mount === "p" ? "p-side down" : "p-side up"}</th><th class="r">K/W</th></tr></thead><tbody>${rows.map(([a, v]) => `<tr><td>${a}</td><td class="n">${fmt(v, 2)}</td></tr>`).join("")}
      ${c && c.I_th_mA ? `<tr><td>Threshold current in continuous operation (mA)</td><td class="n">${fmt(c.I_th_mA, 1)}</td></tr>` : ""}</tbody></table>
    <table class="t" style="margin-top:14px"><thead><tr><th>Part</th><th>Material</th><th class="r">Thermal conductivity (W/(m K))</th><th>Source</th></tr></thead><tbody>${d.materials.map((m) => `<tr><td>${subHTML(m.name)}</td><td>${labelHTML((S.matByKey[m.material] || {}).label || (m.material.startsWith("Generic") ? "Fixed index" : m.material))}</td>
      <td class="n"><input type="number" step="any" data-k="${esc(m.material)}" value="${+(+m.k).toPrecision(4)}" title="Type a value to replace this one for every layer of this material; clear it to go back" style="width:84px;text-align:right"></td><td class="def">${m.assumed ? "<b>Assumed.</b> No source found" : esc(m.source)}</td></tr>`).join("")}</tbody></table>
    <p class="note" style="padding-top:8px">A value typed here applies to every layer of that material, or to the one named layer if its index is fixed. The method, its checks and its limits are under Help.</p>`;
}
function heatCSV(map) {
  const d = HT.data; if (!d) return;
  if (map) { const m = d.maps[$("#ht-view").value]; return download(`${slug()}_temperature_rise.csv`, csvText([["rise above the heat sink in K per W, without the package; z_um \\ x_um", ...m.x.map((v) => v / 1000)], ...m.z.map((z, i) => [z / 1000, ...m.T[i]])])); }
  const o = d.op, c = d.cw;
  download(`${slug()}_heat.csv`, csvText([["quantity", "value"], ["mounting", d.mount === "p" ? "p-side down" : "p-side up"], ["R_th_K_per_W", d.R_th], ["R_chip_K_per_W", d.R_chip], ["R_package_K_per_W", d.R_extra], ["R_hottest_K_per_W", d.R_peak], ["heat_sink_C", d.sink_C],
    ...(o ? Object.entries(o) : []), [], ["part", "material", "conductivity_W_per_mK", "source"], ...d.materials.map((m) => [m.name, m.material, m.k, m.assumed ? "assumed" : m.source]),
    ...(c ? [[], ["current_mA", "power_mW", "rise_K", "power_without_heating_mW"], ...c.I.map((v, i) => [v, c.P[i], c.dT[i], c.P0[i]])] : [])]));
}
