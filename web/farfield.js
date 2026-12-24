/* Far Field tab: the vertical far field of the stack's mode (run_analysis) and, once the cross-section is solved, both cuts and the
 * map of the lateral mode shown in the Cross-Section tab. */
"use strict";
const FF_COLORS = { v1: "#1f6fb5", v2: "#e8590c", l2: "#2b8a3e" };
const ffRidge = () => (RG.data && !RG.error && !ridgeStale() && S.design.ridge && S.design.ridge.enabled ? RG.data.results : null);
function ffCurves() {
  const A = S.analysis, r = ffRidge(), out = [];
  if (A && A.far_field) out.push({ key: "v1", label: "Vertical, stack alone (1D)", theta: A.far_field.theta, ...A.far_field });
  if (r) {
    const f = r.far_field;
    out.push({ key: "v2", label: "Vertical, cross-section (2D)", theta: f.theta, ...f.vertical }, { key: "l2", label: "Lateral, cross-section (2D)", theta: f.theta, ...f.lateral });
  }
  return out;
}
function renderFar() {
  const el = $("#plot-ff"), mapEl = $("#plot-ff-map"), out = $("#ff-out"), c = ffCurves(), r = ffRidge(), A = S.analysis;
  $("#ff-csv").disabled = !c.length;
  if (!c.length) { Plotly.purge(el); Plotly.purge(mapEl); el.style.display = mapEl.style.display = "none"; out.innerHTML = `<p class="note" style="padding-top:12px">${richText(S.error || "")}</p>`; return; }
  el.style.display = "";
  const top = Math.min(90, Math.max(30, Math.ceil(Math.max(...c.map((x) => x.power95_deg)) / 20 + 1) * 10));
  Plotly.react(el, c.map((x) => ({ type: "scatter", mode: "lines", x: x.theta, y: x.I, name: x.label, line: { color: FF_COLORS[x.key], width: 2.2, dash: x.key === "v1" && r ? "dash" : "solid" },
    hovertemplate: "%{x:.2f}°<br>intensity = %{y:.3f}<extra></extra>" })),
  { font: PLOT_FONT, margin: { l: 66, r: 20, t: 40, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: true,
    xaxis: { ...AXIS, mirror: true, title: { text: "Angle in air from the facet normal (°)" }, range: [-top, top] },
    yaxis: { ...AXIS, mirror: true, title: { text: "Far-field intensity (peak = 1)" }, range: [0, 1.05] },
    legend: { orientation: "h", xref: "paper", x: 1, xanchor: "right", yref: "paper", y: 1.01, yanchor: "bottom", bgcolor: "rgba(0,0,0,0)" } }, PLOT_CONFIG);
  mapEl.style.display = r ? "" : "none";
  if (r) {
    const m = r.far_field.map;
    Plotly.react(mapEl, [{ type: "heatmap", x: m.theta, y: m.theta, z: m.I, zsmooth: "best", zmin: 0, zmax: 1,
      colorscale: [[0, "#ffffff"], [0.08, "#e7f0fb"], [0.3, "#8fc1ec"], [0.55, "#fcc65a"], [0.8, "#e8590c"], [1, "#a61e1e"]],
      colorbar: { title: { text: "Intensity (peak = 1)", side: "right" }, thickness: 14 }, hovertemplate: "lateral %{x:.0f}°<br>vertical %{y:.0f}°<br>intensity = %{z:.3f}<extra></extra>" }],
    { font: PLOT_FONT, margin: { l: 66, r: 20, t: 34, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff",
      xaxis: { ...AXIS, showgrid: false, mirror: true, title: { text: "Lateral angle (°)" }, range: [-top, top], constrain: "domain" },
      yaxis: { ...AXIS, showgrid: false, mirror: true, title: { text: "Vertical angle (°)" }, range: [-top, top], constrain: "domain", scaleanchor: "x" } }, PLOT_CONFIG);
  } else Plotly.purge(mapEl);
  const notes = [];
  if ((A && A.results.leaky) || (r && r.alpha_leakage > 0.01)) notes.push("This mode leaks into an outer layer. The light that leaves the facet from that layer is not included; it can add a narrow peak at a larger angle.");
  if (!r) notes.push("For the lateral far field, set up the ridge or buried heterostructure in the Cross-Section (2D) tab and solve it.");
  out.innerHTML = warnHTML(notes) + `<table class="t"><thead><tr><th>Cut through the peak</th><th class="r">Full width at half maximum (°)</th><th class="r">Full width at 1/e² (°)</th><th class="r">Angle with 95% of the power (°)</th><th class="r">Peak at (°)</th></tr></thead><tbody>${c.map((x) =>
    `<tr><td>${x.label}</td><td class="n">${x.fwhm_deg.toFixed(1)}</td><td class="n">${x.e2_deg.toFixed(1)}</td><td class="n">${x.power95_deg.toFixed(1)}</td><td class="n">${(Math.abs(x.peak_deg) < 0.05 ? 0 : x.peak_deg).toFixed(1)}</td></tr>`).join("")}</tbody></table>
    <p class="note" style="padding-top:8px">${r ? `2D curves: lateral mode ${r.lateral_mode}, chosen in the Cross-Section tab. ` : ""}Positive vertical angles point toward the top of the stack. With several lobes, a width runs from the outer edge of the first to that of the last. The method and its limits are under Help.</p>`;
}
function farChanged() { if ($("#tab-far").classList.contains("active")) renderFar(); }
function initFarTab() {
  $("#ff-csv").addEventListener("click", () => {
    const c = ffCurves(); if (!c.length) return;
    download(`${slug()}_far_field.csv`, csvText([["quantity", ...c.map((x) => x.label)], ["fwhm_deg", ...c.map((x) => x.fwhm_deg)], ["width_1_e2_deg", ...c.map((x) => x.e2_deg)], ["angle_95_percent_deg", ...c.map((x) => x.power95_deg)], [],
      ["angle_deg", ...c.map((x) => x.label)], ...c[0].theta.map((t, i) => [t, ...c.map((x) => x.I[i])])]));
  });
}
