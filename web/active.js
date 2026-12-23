/* Gain & Current tab. Adapted from GAMMA-VCSEL (web/active.js, version 3.133).
 * It reads and writes S.design.active_region and shows S.analysis.results.active_model, which eel_sim/gain.py adds after
 * the optical analysis. With the gain curve off, nothing here changes any other result. */
"use strict";

const AR = { cat: null };
const arEl = (id) => document.getElementById(id);
const AR_NUM = ["ar-ntr", "ar-ns", "ar-g0n", "ar-jtr", "ar-js", "ar-g0j", "ar-wellnm", "ar-a", "ar-b", "ar-c", "ar-bias", "ar-eps", "ar-g0", "ar-peak", "ar-fwhm", "ar-dldt", "ar-tref"];

function initActiveTab() {
  AR.cat = call("gain_catalog").curves;
  const groups = {};
  for (const c of AR.cat) (groups[c.system] = groups[c.system] || []).push(c);
  arEl("ar-curve").innerHTML = ["InP", ...Object.keys(groups).filter((g) => g !== "InP")].map((g) => `<optgroup label="${esc(g)}-based">${groups[g].map((c) => `<option value="${c.key}">${esc(uniLabel(c.label))}</option>`).join("")}</optgroup>`).join("")
    + `<optgroup label="Other"><option value="custom">Custom (enter fit parameters)</option></optgroup>`;
  ["ar-on", "ar-curve", "ar-jalt", "ar-route", "ar-spec-mode", "ar-shape", ...AR_NUM].map(arEl).forEach((el) => el.addEventListener("change", () => {
    if (el.type === "number" && el.value.trim() === "" && el.validity.badInput) { toast("That is not a number. Kept the previous value.", true); arFromDesign(); return; }
    arToDesign(); arSyncControls(); changed();
  }));
  arEl("ar-fit-open").addEventListener("click", () => { const f = arEl("ar-fit"); f.style.display = f.style.display === "none" ? "" : "none"; });
  arEl("ar-fit-go").addEventListener("click", arFitPoints);
  arEl("ar-spec-load").addEventListener("click", () => arEl("ar-spec-file").click());
  arEl("ar-spec-file").addEventListener("change", arLoadSpectrum);
}

// controls -> S.design.active_region
function arToDesign() {
  if (!S.design) return;
  const num = (id) => { const v = arEl(id).value.trim(); return v === "" ? null : Number(v); };
  const key = arEl("ar-curve").value;
  const curve = key === "custom"
    ? { custom: { label: "Custom gain curve", well_nm: num("ar-wellnm"),
        N: num("ar-ntr") != null && num("ar-g0n") != null ? [num("ar-ntr"), num("ar-ns") || 0, num("ar-g0n")] : null,
        J: num("ar-jtr") != null && num("ar-g0j") != null ? [num("ar-jtr"), num("ar-js") || 0, num("ar-g0j")] : null } }
    : { key, current: arEl("ar-jalt").value };
  S.design.active_region = { enabled: arEl("ar-on").checked, curve, route: arEl("ar-route").value,
    abc: [num("ar-a") || 0, num("ar-b") || 0, num("ar-c") || 0], spectrum: arSpecSpec(num),
    bias_mA: num("ar-bias"), eps: num("ar-eps") ?? 1.5e-17, gamma0: (num("ar-g0") || 0) * 1e9 };
}

// S.design.active_region -> controls (on load)
function arFromDesign() {
  const a = (S.design && S.design.active_region) || {};
  const set = (id, v) => { arEl(id).value = v == null ? "" : v; };
  arEl("ar-on").checked = !!a.enabled;
  const c = a.curve || {};
  if (c.custom) {
    arEl("ar-curve").value = "custom";
    const N = c.custom.N || [], J = c.custom.J || [];
    set("ar-ntr", N[0]); set("ar-ns", N[1]); set("ar-g0n", N[2]); set("ar-jtr", J[0]); set("ar-js", J[1]); set("ar-g0j", J[2]); set("ar-wellnm", c.custom.well_nm);
  } else {
    arEl("ar-curve").value = c.key || arDefaultCurve();
    arEl("ar-jalt").value = c.current === "J_alt" ? "J_alt" : "J";
  }
  arEl("ar-route").value = a.route === "N" ? "N" : "J";
  const sp = a.spectrum || {};
  arEl("ar-spec-mode").value = sp.mode || "off"; AR.meas = sp.mode === "measured" || sp.lam ? { lam: sp.lam, g: sp.g, name: sp.name } : null;
  set("ar-peak", sp.peak_nm); set("ar-fwhm", sp.fwhm_nm); arEl("ar-shape").value = sp.shape === "lorentzian" ? "lorentzian" : "parabolic";
  set("ar-dldt", sp.dlam_dT); set("ar-tref", sp.T_ref ?? 23);
  const abc = a.abc || [];
  set("ar-a", abc[0] || ""); set("ar-b", abc[1] || ""); set("ar-c", abc[2] || "");
  set("ar-bias", a.bias_mA);
  set("ar-eps", a.eps ?? 1.5e-17); set("ar-g0", a.gamma0 ? a.gamma0 / 1e9 : 0);
  arSyncControls();
}

// a first choice for the design's wavelength (the user picks the actual curve)
function arDefaultCurve() {
  const lam = S.design?.design_wavelength || 1550;
  return lam < 600 ? "ingan_25A_ryu" : lam < 900 ? "gaas_algaas_80A" : lam < 1200 ? "ingaas_gaas_80A" : "ingaasp_65A";
}

function arSyncControls() {
  const key = arEl("ar-curve").value, c = AR.cat.find((x) => x.key === key);
  arEl("ar-custom").style.display = key === "custom" ? "" : "none";
  if (key !== "custom") arEl("ar-fit").style.display = "none";
  arEl("ar-jalt-l").style.display = c && c.J_alt ? "" : "none";
  arEl("ar-abc").style.display = arEl("ar-route").value === "N" ? "" : "none";
  const sm = arEl("ar-spec-mode").value;
  arEl("ar-spec-meas").style.display = sm === "measured" ? "" : "none";
  arEl("ar-spec-shape").style.display = sm === "shape" ? "" : "none";
  arEl("ar-spec-t").style.display = sm === "off" ? "none" : "";
  arEl("ar-spec-name").textContent = AR.meas && AR.meas.lam ? `${AR.meas.name || "spectrum"}: ${AR.meas.lam.length} points, ${fmt(Math.min(...AR.meas.lam), 4)}–${fmt(Math.max(...AR.meas.lam), 4)} nm` : "no spectrum loaded";
  const off = !arEl("ar-on").checked;
  $$("#tab-active .plot-opts").forEach((r, i) => { if (i > 0) r.style.opacity = off ? 0.55 : 1; });
}

const AR_ROWS = [
  ["Threshold"],
  ["Threshold material gain g<sub>th</sub> (each well)", "g_th", "cm⁻¹", "from the optical solution (Results tab)", "Coldren Eq. 2.25"],
  ["Peak gain needed g<sub>th</sub>/S", "g_peak", "cm⁻¹", "S = gain at λ / peak gain; 1 without a gain spectrum", ""],
  ["Threshold carrier density N<sub>th</sub>", "N_th", "cm⁻³", "(N<sub>tr</sub> + N<sub>s</sub>)e<sup>g/g0</sup> − N<sub>s</sub>", "Coldren Table 4.4"],
  ["Differential gain a = dg/dN", "a", "cm²", "S g<sub>0N</sub>/(N<sub>th</sub> + N<sub>s</sub>)", "Coldren Table 4.4"],
  ["Current density per well J<sub>w</sub>", "J_w", "A/cm²", "g(J) fit: (J<sub>tr</sub> + J<sub>s</sub>)e<sup>g/g0</sup> − J<sub>s</sub>; g(N) route: qd(AN + BN² + CN³)", "Coldren Table 4.5, Eq. 5.18"],
  ["Transparency current density J<sub>tr</sub>", "J_tr", "A/cm²", "all wells together", "Coldren Table 4.5"],
  ["Threshold current density J<sub>th</sub>", "J_th", "A/cm²", "N<sub>w</sub>J<sub>w</sub>; Coldren's J = η<sub>i</sub>I/A, the current reaching the wells", "Coldren Sec. 4.6"],
  ["Terminal current density I<sub>th</sub>/A", "J_th_terminal", "A/cm²", "J<sub>th</sub>/η<sub>i</sub>", ""],
  ["Threshold current I<sub>th</sub>", "I_th_mA", "mA", "J<sub>th</sub>wL/η<sub>i</sub>, uniform current under the stripe", "Coldren Eq. 5.18"],
  ["At the bias current"],
  ["Power from facet 1", "P1_mW", "mW", "F<sub>1</sub>η<sub>d</sub>(hν/q)(I − I<sub>th</sub>), no heating", "Coldren Eq. 5.17"],
  ["Power from facet 2", "P2_mW", "mW", "same for facet 2", "Coldren Eq. 5.17"],
  ["Modulation (first order, no transport or parasitics)"],
  ["Relaxation resonance f<sub>R</sub> at bias", "f_R_GHz", "GHz", "ω<sub>R</sub>² = v<sub>g</sub>aN<sub>p</sub>/τ<sub>p</sub>, a = a<sub>0</sub>/(1 + εN<sub>p</sub>)", "Coldren Eq. 5.51"],
  ["D-factor", "D_GHz_per_sqrt_mA", "GHz/√mA", "f<sub>R</sub> = D√(I − I<sub>th</sub>) without gain compression", "Coldren Eq. 5.58"],
  ["K-factor", "K_ns", "ns", "4π²(τ<sub>p</sub> + ε/(v<sub>g</sub>a))", "Coldren Eq. 5.53"],
  ["f<sub>3dB</sub> at bias", "f3dB_GHz", "GHz", "from ω<sub>R</sub> and the damping Kf<sub>R</sub>² + γ<sub>0</sub>", "Coldren Eq. 5.52, Fig. 5.4"],
  ["Damping-limited f<sub>3dB,max</sub>", "f3dB_max_GHz", "GHz", "2√2 π/K", "Coldren Eq. 5.55"],
];
function renderActive() {
  const out = arEl("ar-out"), on = !!(S.design.active_region && S.design.active_region.enabled);
  const am = S.analysis && S.analysis.results.active_model;
  arPlots(am && am.threshold ? am : null);
  if (!on) { out.innerHTML = `<p class="note" style="padding-top:10px">Tick <b>Use a gain curve</b> to turn the threshold gain into carrier density, current density and current.</p>`; return; }
  if (!am) { out.innerHTML = `<p class="note" style="padding-top:10px">${richText(S.error || "")}</p>`; return; }
  if (am.error) { out.innerHTML = warnHTML([am.error]); return; }
  const t = am.threshold, all = { ...am.modulation, ...am.bias, ...t }, notes = [...t.warnings];
  if (!t.area_um2 && !t.needs_abc) notes.push("Enter a stripe width to get the threshold current.");
  if (t.I_th_mA && !am.bias) notes.push("Enter a bias current for output power" + (t.a ? " and modulation response." : "."));
  if (am.bias && am.bias.I_mA <= t.I_th_mA) notes.push("The bias current is below threshold.");
  if (!t.a) notes.push("This curve has no carrier-density fit, so there is no differential gain or modulation estimate.");
  out.innerHTML = warnHTML(notes) + resTable(AR_ROWS, (k) => all[k])
    + `<p class="note" style="padding-top:8px">Gain curve: <b>${richText(t.label)}</b>${t.J_kind ? `; current fit: ${richText(t.J_kind)}` : ""}. Source: ${richText(t.ref)}. The model assumes ${t.n_wells} identical, equally pumped wells and no heating.</p>`;
}

function arPlots(am) {
  const g = arEl("plot-ar-gain"), l = arEl("plot-ar-li");
  const show = (el, on) => { el.parentElement.style.display = on ? "" : "none"; if (!on) Plotly.purge(el); };
  show(g, !!am); show(l, !!(am && am.curves)); if (!am) return;
  const t = am.threshold, routeN = t.route === "N", c = AR.cat.find((x) => x.key === arEl("ar-curve").value), cu = S.design.active_region.curve.custom;
  const F = cu ? (routeN ? cu.N : cu.J) : routeN ? c.N : (arEl("ar-jalt").value === "J_alt" && c.J_alt) || c.J;
  const xOp = routeN ? (t.N_th != null ? t.N_th / 1e18 : null) : t.J_w;
  const ax = (title) => ({ ...AXIS, mirror: true, title: { text: title } });
  const title = (text) => ({ text, font: { size: 13 }, x: 0.01, xanchor: "left" });
  if (F && xOp != null) {
    const [Xtr, Xs, g0] = F.length === 3 ? F : [F[0], 0, F[1]], top = Math.max(3 * xOp, 4 * Xtr), xs = [], ys = [];
    const gmin = -0.25 * Math.max(g0 * Math.log((top + Xs) / (Xtr + Xs)), t.g_peak);
    for (let k = 1; k <= 300; k++) { const x = top * k / 300, v = g0 * Math.log((x + Xs) / (Xtr + Xs)); if (Number.isFinite(v) && v >= gmin) { xs.push(x); ys.push(v); } }
    // the curve and its operating point are one data set: one color
    Plotly.react(g, [{ x: xs, y: ys, name: routeN ? "g(N)" : "g(J)", line: { color: "#1f5fae", width: 2 } },
      { x: [xOp], y: [t.g_peak], mode: "markers", name: "threshold", marker: { color: "#1f5fae", size: 10 } }],
    { font: PLOT_FONT, margin: { l: 70, r: 20, t: 30, b: 54 }, title: title("Gain of one well"), showlegend: true,
      xaxis: ax(routeN ? "Carrier density N (10¹⁸ cm⁻³)" : "Current density in the well J<sub>w</sub> (A/cm²)"), yaxis: ax("Material gain (cm⁻¹)"),
      legend: { x: 0.99, xanchor: "right", y: 0.03, yanchor: "bottom", bgcolor: "rgba(255,255,255,0.85)" } }, PLOT_CONFIG);
    g._autoLegend = true;
  } else show(g, false);
  if (!am.curves) return;
  const v = am.curves, same = Math.abs(S.analysis.results.F1 - 0.5) < 1e-9;
  const tr = [{ x: v.I_mA, y: v.P1_mW, name: same ? "each facet" : "facet 1", line: { color: "#d9480f", width: 2 } }];
  if (!same) tr.push({ x: v.I_mA, y: v.P2_mW, name: "facet 2", line: { color: "#2b8a3e", width: 2 } });
  Plotly.react(l, tr, { font: PLOT_FONT, margin: { l: 70, r: 20, t: 30, b: 54 }, title: title("Output power, no heating"), showlegend: true,
    xaxis: ax("Current (mA)"), yaxis: ax("Power (mW)"), legend: { x: 0.01, xanchor: "left", y: 0.98, yanchor: "top", bgcolor: "rgba(255,255,255,0.85)" } }, PLOT_CONFIG);
  l._autoLegend = true;
}

function arFitPoints() {
  const x = [], g = [];
  for (const line of arEl("ar-fit-text").value.split(/\r?\n/)) {
    const v = line.trim().split(/[\s,;]+/).map(Number);
    if (v.length >= 2 && Number.isFinite(v[0]) && Number.isFinite(v[1])) { x.push(v[0]); g.push(v[1]); }
  }
  let r; try { r = call("fit_gain_points", JSON.stringify({ x, g })); } catch (e) { arEl("ar-fit-out").textContent = e.message; return; }
  const kind = arEl("ar-fit-kind").value, [Xtr, Xs, g0] = r.fit;
  const ids = kind === "N" ? ["ar-ntr", "ar-ns", "ar-g0n"] : ["ar-jtr", "ar-js", "ar-g0j"];
  [Xtr, Xs, g0].forEach((v, i) => { arEl(ids[i]).value = +v.toPrecision(5); });
  const u = kind === "N" ? "×10¹⁸ cm⁻³" : "A/cm²";
  arEl("ar-fit-out").innerHTML = `${x.length} points. Three-parameter: ${kind}<sub>tr</sub> = ${fmt(Xtr, 4)}, ${kind}<sub>s</sub> = ${fmt(Xs, 4)} ${u}, g<sub>0</sub> = ${fmt(g0, 4)} cm⁻¹, rms error ${fmt(r.rms, 3)} cm⁻¹ (entered above).`
    + ` Two-parameter: ${kind}<sub>tr</sub> = ${fmt(r.two[0], 4)}, g<sub>0</sub> = ${fmt(r.two[1], 4)}, rms ${fmt(r.rms_two, 3)} cm⁻¹.`;
  arToDesign(); arSyncControls(); changed();
}

// gain-spectrum settings (a measured spectrum is stored with the design)
function arSpecSpec(num) {
  const mode = arEl("ar-spec-mode").value;
  const sp = { mode, dlam_dT: num("ar-dldt"), T_ref: num("ar-tref") ?? 23 };
  if (mode === "shape") Object.assign(sp, { peak_nm: num("ar-peak"), fwhm_nm: num("ar-fwhm"), shape: arEl("ar-shape").value });
  if (AR.meas && AR.meas.lam) Object.assign(sp, { lam: AR.meas.lam, g: AR.meas.g, name: AR.meas.name });
  if (mode === "shape" && (sp.peak_nm == null || !(sp.fwhm_nm > 0))) sp.mode = "off";       // incomplete: treat as off
  if (mode === "measured" && !(AR.meas && AR.meas.lam)) sp.mode = "off";
  return sp;
}
function arLoadSpectrum(e) {
  const f = e.target.files && e.target.files[0]; if (!f) return;
  const rd = new FileReader();
  rd.onload = () => {
    let L = [], G = [];
    for (const line of String(rd.result).split(/\r?\n/)) {
      const v = line.trim().split(/[\s,;]+/).map(Number);
      if (v.length >= 2 && Number.isFinite(v[0]) && Number.isFinite(v[1])) { L.push(v[0]); G.push(v[1]); }
    }
    if (L.length < 3) { toast("The file needs at least three rows of wavelength (nm), gain.", true); return; }
    if (L.length > 1000) { const k = Math.ceil(L.length / 1000); L = L.filter((_, i) => i % k === 0); G = G.filter((_, i) => i % k === 0); }
    AR.meas = { lam: L, g: G, name: f.name };
    arEl("ar-spec-mode").value = "measured";
    arToDesign(); arSyncControls(); changed();
    toast(`Loaded ${L.length} points from ${f.name}.`);
  };
  rd.readAsText(f); e.target.value = "";
}
boot();
