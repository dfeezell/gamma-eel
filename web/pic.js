/* Circuit tab: a schematic of waveguides, couplers, rings, modulators and lasers, solved in eel_sim/pic.py. The circuit is kept in
 * S.design.cavity.pic. Click a port and then another port to connect them. */
"use strict";
const PC = { meta: null, data: null, key: "", error: "", sel: null, port: null, wire: null, drag: null, view: null, ms: 0 };
const PC_W = 96, PC_H = 48;
const PC_COLORS = ["#1f6fb5", "#e8590c", "#2b8a3e", "#7048e8", "#c2255c", "#0c8599", "#5f3dc4", "#846358"];
const PC_FIELD = {   // label, unit, blank allowed, shown when blank, tooltip
  power_mW: ["Power", "mW", true, "of the design's laser, or 1", ""], wavelength: ["Wavelength", "nm", true, "laser's", ""], A_per_W: ["Responsivity", "A/W"],
  length_um: ["Length", "µm"], radius_um: ["Radius", "µm"], angle_deg: ["Angle", "°"], deep: ["Outer side etched deeply", "check"], phase_deg: ["Phase", "°"], V: ["Reverse voltage", "V", false, "", "Absorption and index change come from the Modulator tab"],
  gain_dB: ["Gain", "dB", false, "", "Fixed: it does not saturate"], kappa_cm: ["Coupling κ", "cm⁻¹"], R: ["Reflectance", ""], gap_um: ["Gap", "µm"], gap_etch_nm: ["Etch depth in the gap", "nm", true, "as beside", "A narrow gap is often etched less deeply, which raises the coupling a lot"],
  kappa: ["Power coupling", "", true, "calculated", "Type a measured value to use it instead of the calculation"], loss_dB: ["Extra loss", "dB"], width_um: ["Width", "µm"], spacing_um: ["Spacing of the guides", "µm", true, "best", ""], ideal: ["Ideal, no calculation", "check"] };
const PC_GUIDE = { "pc-w": ["width_um", { min: 0.1, max: 50, label: "Width of the waveguide", unit: "µm" }], "pc-etch": ["etch_nm", { min: 0, minEx: true, max: 2e4, label: "Etch depth", unit: "nm", blank: true }],
  "pc-fill": ["n_fill", { min: 1, max: 5, label: "Index beside the waveguide" }], "pc-loss": ["loss_dB_cm", { min: 0, max: 1e4, label: "Propagation loss", unit: "dB/cm" }] };
const PC_LEN = new Set(["mmi12", "mmi22"]);   // a blank length means the best one
const PC_ICON = {
  laser: '<path d="M30 24h22M52 24l-7-5M52 24l-7 5"/><rect x="26" y="14" width="34" height="20" rx="3"/>', output: '<path d="M34 12v24l22-12z"/>', guide: '<path d="M14 24h68" stroke-width="4"/>',
  bend: '<path d="M16 34h22c22 0 22-20 42-20" stroke-width="3.5"/>', phase: '<path d="M14 24h68" stroke-width="3"/><circle cx="48" cy="24" r="11" fill="#fff"/><path d="M48 9v30"/>',
  modulator: '<path d="M14 28h68" stroke-width="3"/><path d="M24 20h48M48 20V9M42 9h12"/>', amplifier: '<path d="M32 9v30l32-15z"/>', grating: '<path d="M14 28h68" stroke-width="3"/><path d="M24 22v-8h6v8h6v-8h6v8h6v-8h6v8h6v-8h6v8"/>',
  mirror: '<path d="M14 24h28M54 24h28"/><path d="M48 8v32" stroke-width="4"/>', coupler: '<path d="M6 12h16c8 0 8 8 16 8h20c8 0 8-8 16-8h16M6 36h16c8 0 8-8 16-8h20c8 0 8 8 16 8h16" stroke-width="2.6"/>',
  mmi12: '<path d="M6 24h18M72 12h18M72 36h18" stroke-width="2.6"/><rect x="24" y="8" width="48" height="32" fill="#fff"/>', mmi22: '<path d="M6 12h18M6 36h18M72 12h18M72 36h18" stroke-width="2.6"/><rect x="24" y="8" width="48" height="32" fill="#fff"/>',
  uturn: '<path d="M4 36h38a12 12 0 0 0 0-24H4" stroke-width="3.5"/>' };
const picOf = (d) => Object.assign({ enabled: false, guide: null, span_nm: 10, points: 2001, sweep: null, parts: [], wires: [] }, (d.cavity && d.cavity.pic) || {});
const picEdit = (fn) => { const p = JSON.parse(JSON.stringify(picOf(S.design))); fn(p); p.enabled = p.parts.length > 0; S.design.cavity = { ...S.design.cavity, pic: p }; changed(); };
const picPart = (p, id) => p.parts.find((q) => q.id === id);
const picName = (q) => q.name || PC.meta.names[q.type];
const picVal = (q, k) => (q[k] === undefined ? PC.meta.parts[q.type][k] : q[k]);
const uTurn = (q) => q.type === "bend" && picVal(q, "angle_deg") >= 135;

/* Position of a port and the direction in which light leaves it. */
function picPort(q, i) {
  let left, y;
  if (uTurn(q)) { left = true; y = i ? 12 : 36; } else {
    const [a, b] = PC.meta.sides[q.type]; left = i < a; const n = left ? a : b, k = left ? i : i - a; y = n === 1 ? 24 : k ? 36 : 12;
  }
  const side = left !== !!q.flip;
  return { x: q.x + (side ? 0 : PC_W), y: q.y + y, d: side ? -1 : 1 };
}
const picPorts = (q) => { const [a, b] = PC.meta.sides[q.type]; return a + b; };

function initPicTab() {
  PC.meta = call("pic_parts");
  $("#pc-add").innerHTML = Object.keys(PC.meta.parts).map((t) => `<button class="btn sm" data-add="${t}" title="Add: ${esc(PC.meta.names[t])}"><svg viewBox="0 0 96 48" width="38" height="19" class="pc-ico">${PC_ICON[t]}</svg>${esc(PC.meta.names[t])}</button>`).join("");
  $("#pc-ex").innerHTML = `<option value="">choose…</option>` + PC.meta.examples.map((e) => `<option value="${e.key}">${esc(e.name)}</option>`).join("");
  $("#pc-add").addEventListener("click", (e) => { const b = e.target.closest("[data-add]"); if (b) picAdd(b.dataset.add); });
  $("#pc-ex").addEventListener("change", (e) => {
    const x = PC.meta.examples.find((q) => q.key === e.target.value); e.target.value = ""; if (!x) return;
    const guide = picOf(S.design).guide; PC.sel = PC.wire = PC.port = null;
    picEdit((p) => { const c = JSON.parse(JSON.stringify(x.circuit)); Object.assign(p, c, { guide }); });
    toast("Example loaded. Undo brings the previous circuit back.");
  });
  for (const [id, [k, rule]] of Object.entries(PC_GUIDE)) $("#" + id).addEventListener("change", (e) => {
    const v = rule.blank && e.target.value.trim() === "" && !e.target.validity.badInput ? null : readNum(e.target, rule);
    picEdit((p) => (p.guide = { ...PC.meta.guide, ...p.guide, [k]: v }));
  });
  $("#pc-stack").addEventListener("change", (e) => picEdit((p) => (p.guide = { ...PC.meta.guide, ...p.guide, stack: e.target.value || null })));
  $("#pc-span").addEventListener("change", (e) => { const v = readNum(e.target, { min: 0, minEx: true, max: 100, label: "Width of the spectrum", unit: "nm" }); picEdit((p) => (p.span_nm = v)); });
  $("#pc-pts").addEventListener("change", (e) => { const v = readNum(e.target, { min: 11, max: 10001, int: true, label: "Number of wavelengths" }); picEdit((p) => (p.points = v)); });
  $("#pc-del").addEventListener("click", picDelete);
  $("#pc-flip").addEventListener("click", () => picEdit((p) => { const q = picPart(p, PC.sel); q.flip = !q.flip; }));
  $("#pc-dup").addEventListener("click", () => picEdit((p) => { const id = picNewId(p); p.parts.push({ ...picPart(p, PC.sel), id, x: picPart(p, PC.sel).x + 24, y: picPart(p, PC.sel).y + 60 }); PC.sel = id; }));
  $("#pc-run").addEventListener("click", () => withBusy(picSolve, "Solving the waveguides and the circuit…"));
  $("#pc-svg").addEventListener("click", () => picFigure("svg")); $("#pc-png").addEventListener("click", () => picFigure("png"));
  $("#pc-csv").addEventListener("click", picCSV);
  for (const id of ["pc-sw-part", "pc-sw-par", "pc-sw-a", "pc-sw-b"]) $("#" + id).addEventListener("change", picSweepEdit);
  const cv = $("#pc-canvas");
  cv.addEventListener("pointerdown", picDown); cv.addEventListener("pointermove", picMove);
  cv.addEventListener("pointerup", picUp); cv.addEventListener("pointercancel", () => { PC.drag = null; picDraw(); });
  cv.addEventListener("keydown", (e) => {
    if ((e.key === "Delete" || e.key === "Backspace") && (PC.sel != null || PC.wire != null)) { e.preventDefault(); e.stopPropagation(); picDelete(); }
    if (e.key === "Escape") { PC.sel = PC.wire = PC.port = null; picDraw(); picForm(); }
  });
}
const picNewId = (p) => 1 + Math.max(0, ...p.parts.map((q) => q.id));
function picAdd(type) {
  picEdit((p) => {
    const id = picNewId(p), s = picPart(p, PC.sel), at = s ? { x: s.x + 170, y: s.y } : { x: 40, y: 150 };
    while (p.parts.some((q) => Math.abs(q.x - at.x) < 100 && Math.abs(q.y - at.y) < 62)) at.y += 80;
    p.parts.push({ id, type, ...at });
    // join the new part to the free right-hand port of the selected one
    if (s) {
      const used = new Set(p.wires.flat().map((q) => q.join("/"))), n = p.parts[p.parts.length - 1];
      const from = [...Array(picPorts(s)).keys()].find((i) => !used.has(`${s.id}/${i}`) && picPort(s, i).d > 0), to = [...Array(picPorts(n)).keys()].find((i) => picPort(n, i).d < 0);
      if (from !== undefined && to !== undefined) p.wires.push([[s.id, from], [id, to]]);
    }
    PC.sel = id; PC.wire = PC.port = null;
  });
}
function picDelete() {
  const w = PC.wire, id = PC.sel; PC.sel = PC.wire = PC.port = null; if (w == null && id == null) return;
  picEdit((p) => { if (w != null) p.wires.splice(w, 1); else { p.parts = p.parts.filter((q) => q.id !== id); p.wires = p.wires.filter((q) => q[0][0] !== id && q[1][0] !== id); if (p.sweep && p.sweep.part === id) p.sweep = null; } });
}
/* ---------------------------------------------------------------- drawing */
function picPoint(e) { const cv = $("#pc-canvas"), m = cv.getScreenCTM().inverse(), q = cv.createSVGPoint(); q.x = e.clientX; q.y = e.clientY; return q.matrixTransform(m); }
function picDown(e) {
  const g = e.target.closest("[data-port]"), b = e.target.closest("[data-part]"), w = e.target.closest("[data-wire]"); $("#pc-canvas").focus({ preventScroll: true });
  if (g) {
    const at = g.dataset.port.split("/").map(Number), from = PC.port; PC.sel = PC.wire = null;
    if (from && (from[0] !== at[0] || from[1] !== at[1])) {
      PC.port = null;
      picEdit((p) => { const hit = (q) => [at, from].some((r) => r[0] === q[0] && r[1] === q[1]); p.wires = p.wires.filter((x) => !hit(x[0]) && !hit(x[1])); p.wires.push([from, at]); });
      return;
    }
    PC.port = from ? null : at;
  } else if (b) {
    const id = +b.dataset.part, q = picPart(picOf(S.design), id), o = picPoint(e); PC.sel = id; PC.wire = PC.port = null; PC.drag = { id, dx: o.x - q.x, dy: o.y - q.y, x: q.x, y: q.y, moved: false };
    $("#pc-canvas").setPointerCapture(e.pointerId);
  } else { PC.sel = PC.port = null; PC.wire = w ? +w.dataset.wire : null; }
  picDraw(); picForm();
}
function picMove(e) {
  const d = PC.drag; if (!d) return; const o = picPoint(e), x = Math.max(0, Math.round((o.x - d.dx) / 10) * 10), y = Math.max(0, Math.round((o.y - d.dy) / 10) * 10);
  if (x !== d.x || y !== d.y) { d.x = x; d.y = y; d.moved = true; picDraw(); }
}
function picUp() {
  const d = PC.drag; PC.drag = null; if (d && d.moved) picEdit((p) => Object.assign(picPart(p, d.id), { x: d.x, y: d.y }));
}
function picSVG(p, live) {
  const r = PC.data && !live.stale ? PC.data : null, out = [], F = 'font-family="Inter, Helvetica, Arial, sans-serif"';
  p.wires.forEach((w, i) => {
    const [a, b] = w.map(([id, k]) => { const q = picPart(p, id); return q ? picPort(q, k) : null; }); if (!a || !b) return;
    const s = Math.max(24, Math.hypot(a.x - b.x, a.y - b.y) * 0.42), path = `M${a.x} ${a.y}C${a.x + a.d * s} ${a.y} ${b.x + b.d * s} ${b.y} ${b.x} ${b.y}`, on = live.wire === i;
    out.push(`<path d="${path}" fill="none" stroke="${on ? "#c92a2a" : "#4a5566"}" stroke-width="${on ? 3.4 : 2.2}"/>` + (live.edit ? `<path d="${path}" data-wire="${i}" fill="none" stroke="transparent" stroke-width="14" style="cursor:pointer"/>` : ""));
    if (r) {
      const mw = Math.max(...r.wires[i].mW), x = (a.x + b.x) / 2 + (0.375 * s * (a.d + b.d)), y = (a.y + b.y) / 2;
      out.push(`<text x="${x}" y="${y - 6}" ${F} font-size="10.5" text-anchor="middle" fill="#1f5fae" stroke="#fff" stroke-width="3" paint-order="stroke" pointer-events="none">${picPower(mw)}</text>`);
    }
  });
  for (const q of p.parts) {
    const on = live.sel === q.id, t = uTurn(q) ? "uturn" : q.type, v = picCaption(q);
    out.push(`<g transform="translate(${q.x} ${q.y})"${live.edit ? ` data-part="${q.id}" style="cursor:move"` : ""}><rect width="${PC_W}" height="${PC_H}" rx="7" fill="${on ? "#e8f0fb" : "#fff"}" stroke="${on ? "#1f5fae" : "#aeb7c5"}" stroke-width="${on ? 2.2 : 1.3}"/>`
      + `<g fill="none" stroke="#18202b" stroke-width="1.8" stroke-linejoin="round"${q.flip ? ` transform="translate(${PC_W} 0) scale(-1 1)"` : ""}>${PC_ICON[t]}</g>`
      + `<text x="${PC_W / 2}" y="${PC_H + 13}" ${F} font-size="11" font-weight="600" text-anchor="middle" fill="#18202b">${esc(picName(q))}</text>${v ? `<text x="${PC_W / 2}" y="${PC_H + 26}" ${F} font-size="10.5" text-anchor="middle" fill="#4a5566">${esc(v)}</text>` : ""}</g>`);
    for (let i = 0; i < picPorts(q); i++) {
      const c = picPort(q, i), tied = p.wires.some((w) => w.some((z) => z[0] === q.id && z[1] === i)), hot = live.port && live.port[0] === q.id && live.port[1] === i;
      out.push(`<circle cx="${c.x}" cy="${c.y}" r="${hot ? 7 : 5}" fill="${hot ? "#e8590c" : tied ? "#4a5566" : "#fff"}" stroke="${hot ? "#e8590c" : "#4a5566"}" stroke-width="1.6"/>` + (live.edit ? `<circle cx="${c.x}" cy="${c.y}" r="11" fill="transparent" data-port="${q.id}/${i}" style="cursor:crosshair"/>` : ""));
    }
  }
  return out.join("");
}
const picPower = (mw) => (mw < 5e-7 ? "0" : mw < 1e-3 ? `${+(mw * 1e6).toPrecision(3)} nW` : mw < 0.1 ? `${+(mw * 1e3).toPrecision(3)} µW` : `${+mw.toPrecision(3)} mW`);
function picCaption(q) {
  const v = (k) => picVal(q, k), n = (x) => +(+x).toPrecision(4), r = PC.data && PC.data.parts.find((x) => x.id === q.id), len = (k) => (v(k) == null ? "best length" : `${n(v(k))} µm`);
  return { laser: () => (v("power_mW") == null ? "" : `${n(v("power_mW"))} mW`), output: () => "", guide: () => len("length_um"), bend: () => `R ${n(v("radius_um"))} µm, ${n(v("angle_deg"))}°`, phase: () => `${n(v("phase_deg"))}°`, modulator: () => `${len("length_um")}, ${n(v("V"))} V`,
    amplifier: () => `${n(v("gain_dB"))} dB`, grating: () => `κ ${n(v("kappa_cm"))} cm⁻¹, ${len("length_um")}`, mirror: () => `R = ${n(v("R"))}`, coupler: () => (v("kappa") == null ? `gap ${n(v("gap_um"))} µm` : `coupling ${n(v("kappa"))}`),
    mmi12: () => (v("ideal") ? "ideal" : `${n(v("width_um"))} µm wide`), mmi22: () => (v("ideal") ? "ideal" : `${n(v("width_um"))} µm wide`) }[q.type](r);
}
function picBox(p) {
  const x = p.parts.map((q) => q.x), y = p.parts.map((q) => q.y);
  return { w: Math.max(800, ...x.map((v) => v + PC_W + 40)), h: Math.max(300, ...y.map((v) => v + PC_H + 46)) };
}
function picDraw() {
  const p = picOf(S.design), cv = $("#pc-canvas"), d = PC.drag; if (d) p.parts = p.parts.map((q) => (q.id === d.id ? { ...q, x: d.x, y: d.y } : q));
  if (!d) PC.view = picBox(p);
  cv.setAttribute("viewBox", `0 0 ${PC.view.w} ${PC.view.h}`); cv.style.aspectRatio = `${PC.view.w} / ${PC.view.h}`;
  cv.innerHTML = picSVG(p, { edit: true, sel: PC.sel, wire: PC.wire, port: PC.port, stale: PC.key !== picKey() })
    + (p.parts.length ? "" : `<text x="400" y="140" text-anchor="middle" font-size="15" fill="#4a5566">Choose an example, or add parts with the buttons above.</text><text x="400" y="164" text-anchor="middle" font-size="13" fill="#8a94a6">Then click a port and another port to connect them.</text>`);
  $("#pc-del").disabled = PC.sel == null && PC.wire == null; $("#pc-flip").disabled = $("#pc-dup").disabled = PC.sel == null;
  $("#pc-svg").disabled = $("#pc-png").disabled = !p.parts.length;
}
function picFigure(kind) {
  const p = picOf(S.design), b = picBox(p), svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${b.w}" height="${b.h}" viewBox="0 0 ${b.w} ${b.h}"><rect width="100%" height="100%" fill="#fff"/>${picSVG(p, { stale: PC.key !== picKey() })}</svg>`;
  if (kind === "svg") return download(`${slug()}_circuit.svg`, svg, "image/svg+xml");
  const img = new Image(); img.onload = () => { const c = document.createElement("canvas"); c.width = b.w * 3; c.height = b.h * 3; const g = c.getContext("2d"); g.scale(3, 3); g.drawImage(img, 0, 0); c.toBlob((x) => download(`${slug()}_circuit.png`, x, "image/png"), "image/png"); };
  img.onerror = () => toast("Could not render the PNG; try SVG", true); img.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(svg);
}
/* ---------------------------------------------------------------- values of the selected part */
function picForm() {
  const box = $("#pc-form"), p = picOf(S.design), q = PC.sel == null ? null : picPart(p, PC.sel); if (!q) { box.innerHTML = `<span class="hint">${PC.port ? "Now click the port to connect it to." : PC.wire != null ? "Connection selected. Delete removes it." : p.parts.length ? "Click a part to change its values, or drag it. Click two ports to connect them." : ""}</span>`; return; }
  box.innerHTML = `<label>Name <input type="text" id="pc-name" style="width:130px" value="${esc(q.name || "")}" placeholder="${esc(PC.meta.names[q.type])}"></label>` + Object.keys(PC.meta.parts[q.type]).map((k) => {
    const [lab, unit, blank, ph, tip] = PC_FIELD[k], v = picVal(q, k), b = blank || (k === "length_um" && PC_LEN.has(q.type)), t = tip ? ` title="${esc(tip)}"` : "", off = picVal(q, "ideal") && /width|spacing/.test(k) ? " disabled" : "";
    return unit === "check" ? `<label${t}><input type="checkbox" data-k="${k}"${v ? " checked" : ""}> ${lab}</label>`
      : `<label${t}>${lab} <input type="number" step="any" data-k="${k}" value="${v ?? ""}" placeholder="${b ? (k === "length_um" ? "best" : ph) : ""}" style="width:${b ? 92 : 72}px"${off}> ${unit}</label>`;
  }).join("");
  $("#pc-name").addEventListener("change", (e) => picEdit((c) => { picPart(c, q.id).name = e.target.value.trim() || undefined; }));
  box.querySelectorAll("[data-k]").forEach((el) => { el.dataset.good = el.value; el.addEventListener("change", (e) => {
    const k = el.dataset.k, [lab, unit, blank] = PC_FIELD[k], b = blank || (k === "length_um" && PC_LEN.has(q.type)), lim = PC.meta.limits[k];
    const v = el.type === "checkbox" ? el.checked : b && el.value.trim() === "" && !el.validity.badInput ? null : readNum(el, { min: lim[0], max: lim[1], label: lab, unit });
    picEdit((c) => (picPart(c, q.id)[k] = v));
  }); });
}
function picSweepEdit(e) {
  const id = +$("#pc-sw-part").value, k = $("#pc-sw-par").value;
  picEdit((p) => {
    if (!id) { p.sweep = null; return; }
    const q = picPart(p, id), ks = Object.keys(PC.meta.parts[q.type]).filter((x) => PC.meta.sweeps.includes(x));
    const s = { part: id, param: ks.includes(k) ? k : ks[0] }, old = p.sweep || {}, lim = PC.meta.limits[s.param], v = picVal(q, s.param) ?? (s.param === "wavelength" ? S.design.design_wavelength : 0);
    if (old.part === id && old.param === s.param) {
      s.from = readNum("#pc-sw-a", { min: lim[0], max: lim[1], label: "Start of the sweep" }); s.to = readNum("#pc-sw-b", { min: lim[0], max: lim[1], label: "End of the sweep" });
    } else Object.assign(s, { V: { from: 0, to: 4 }, phase_deg: { from: 0, to: 360 }, kappa: { from: 0, to: 1 }, R: { from: 0, to: 1 }, gain_dB: { from: 0, to: 20 }, wavelength: { from: v - 5, to: v + 5 }, loss_dB: { from: 0, to: 3 } }[s.param] || { from: +(v * 0.5).toPrecision(4), to: +(v * 1.5 || 1).toPrecision(4) });
    p.sweep = s;
  });
}
/* ---------------------------------------------------------------- solve and show */
function picKey() {
  const p = picOf(S.design); if (!p.parts.length) return "";
  const d = stripIds(S.design); delete d.notes; delete d.name; d.cavity = { ...d.cavity, pic: { ...p, parts: p.parts.map((q) => ({ ...q, x: 0, y: 0, flip: 0 })) } };
  return JSON.stringify([d, dfbBase()]);
}
function picSolve() {
  const t = performance.now(), key = picKey(); PC.key = key; PC.error = ""; PC.data = null;
  try { PC.data = call("run_pic", designJSON(), JSON.stringify(dfbBase())).pic; } catch (e) { PC.error = e.message; }
  PC.ms = performance.now() - t; renderPic();
}
function picChanged() { if ($("#tab-pic").classList.contains("active")) renderPic(); }
function renderPic() {
  const p = picOf(S.design), g = { ...PC.meta.guide, ...p.guide }, has = p.parts.length > 0;
  if (PC.sel != null && !picPart(p, PC.sel)) PC.sel = null; if (PC.wire != null && !p.wires[PC.wire]) PC.wire = null; if (PC.port && !picPart(p, PC.port[0])) PC.port = null;
  for (const [id, [k]] of Object.entries(PC_GUIDE)) { const el = $("#" + id); el.value = g[k] ?? ""; el.dataset.good = el.value; }
  $("#pc-stack").value = g.stack || ""; $("#pc-span").value = p.span_nm; $("#pc-span").dataset.good = p.span_nm; $("#pc-pts").value = p.points; $("#pc-pts").dataset.good = p.points; $("#pc-run").disabled = !has;
  const sw = p.sweep || {}, q = sw.part ? picPart(p, sw.part) : null, ks = q ? Object.keys(PC.meta.parts[q.type]).filter((k) => PC.meta.sweeps.includes(k)) : [];
  $("#pc-sw-part").innerHTML = `<option value="">nothing</option>` + p.parts.filter((x) => Object.keys(PC.meta.parts[x.type]).some((k) => PC.meta.sweeps.includes(k))).map((x) => `<option value="${x.id}">${esc(picName(x))} (${x.id})</option>`).join("");
  $("#pc-sw-part").value = q ? q.id : ""; $("#pc-sw-par").innerHTML = ks.map((k) => `<option value="${k}">${PC_FIELD[k][0].toLowerCase()}</option>`).join(""); $("#pc-sw-par").value = sw.param || "";
  $("#pc-sw-a").value = sw.from ?? ""; $("#pc-sw-b").value = sw.to ?? ""; for (const id of ["pc-sw-a", "pc-sw-b"]) $("#" + id).dataset.good = $("#" + id).value;
  $$("#tab-pic .pc-sw").forEach((el) => (el.style.display = q ? "" : "none")); $("#pc-sw-u").textContent = q ? PC_FIELD[sw.param][1] : "";
  picDraw(); picForm(); picResults(PC.data && PC.key === picKey() ? PC.data : null, has);
}
function picResults(d, has) {
  const k = $("#pc-kpis"), out = $("#pc-out"), a = $("#plot-pic-s"), b = $("#plot-pic-w"); k.innerHTML = out.innerHTML = ""; $("#pc-csv").disabled = !d;
  a.style.display = d ? "" : "none"; b.style.display = d && d.sweep ? "" : "none"; if (!d) Plotly.purge(a); if (!d || !d.sweep) Plotly.purge(b);
  if (!d) {
    out.innerHTML = PC.error && PC.key === picKey() ? `<ul class="rt-chk"><li class="warn">${richText(PC.error)}</li></ul>` : has ? `<p class="note" style="padding-top:12px">Press “Solve circuit”. The first time takes some seconds, because every kind of waveguide part is solved in 2D. Later changes are quicker.</p>` : "";
    return;
  }
  const r = d.results, one = d.outputs, big = one.filter((o) => o.fsr_nm != null && o.contrast_dB > 1)[0];
  k.innerHTML = [...one.slice(0, 4).map((o) => kpi(esc(o.name), picPower(o.power_mW).split(" ")[0], picPower(o.power_mW).split(" ")[1] || "")), r.total_dB >= 0 ? kpi("Total loss", r.total_dB.toFixed(2), "dB") : kpi("Total gain", (-r.total_dB).toFixed(2), "dB"),
    ...(big ? [kpi(`Spacing of the resonances`, `${big.fsr_nm.toFixed(3)} nm / ${((299792458 * big.fsr_nm) / r.wavelength ** 2).toPrecision(3)}`, "GHz"), kpi("Their width, half maximum", big.fwhm_nm.toFixed(3), "nm"), kpi(`Contrast, ${esc(big.name)}`, big.contrast_dB.toFixed(1), "dB")] : [])].join("");
  const base = { font: PLOT_FONT, margin: { l: 72, r: 20, t: 40, b: 52 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", showlegend: true, legend: { orientation: "h", xref: "paper", x: 1, xanchor: "right", yref: "paper", y: 1.01, yanchor: "bottom", bgcolor: "rgba(0,0,0,0)" } }, w = d.spectrum.wavelength;
  const lines = one.map((o, i) => ({ type: "scatter", mode: "lines", x: w, y: o.dB, name: o.name, line: { color: PC_COLORS[i % 8], width: 2 }, hovertemplate: "%{x:.4f} nm<br>%{y:.2f} dB<extra></extra>" }));
  if (Math.max(...d.spectrum.back_dB) > -60) lines.push({ type: "scatter", mode: "lines", x: w, y: d.spectrum.back_dB, name: "Back to the laser", line: { color: "#868e96", width: 1.8 }, hovertemplate: "%{x:.4f} nm<br>%{y:.2f} dB<extra></extra>" });
  const ys = lines.flatMap((l) => l.y).filter((v) => v > -80), lo = Math.min(...ys), hi = Math.max(...ys), pad = Math.max(0.5, 0.06 * (hi - lo));
  Plotly.react(a, lines, { ...base, shapes: [{ type: "line", xref: "x", yref: "paper", x0: r.wavelength, x1: r.wavelength, y0: 0, y1: 1, line: { color: "#8a94a6", width: 1.2, dash: "dash" } }],
    xaxis: { ...AXIS, mirror: true, title: { text: "Wavelength (nm); dashed: laser" }, range: [w[0], w[w.length - 1]], tickformat: "~f" }, yaxis: { ...AXIS, mirror: true, title: { text: "Power, relative to the laser (dB)" }, range: ys.length ? [lo - pad, hi + pad] : [-60, 0] } }, PLOT_CONFIG);
  if (d.sweep) {
    const s = d.sweep, f = PC_FIELD[s.param];
    Plotly.react(b, s.outputs.map((o) => { const i = one.findIndex((x) => x.id === o.id); return { type: "scatter", mode: s.x.length < 20 ? "lines+markers" : "lines", x: s.x, y: o.power_mW, name: o.name, line: { color: PC_COLORS[i % 8], width: 2.2 }, hovertemplate: "%{x:.4~g}<br>%{y:.4~g} mW<extra></extra>" }; }),
      { ...base, xaxis: { ...AXIS, mirror: true, title: { text: `${s.name}: ${f[0].toLowerCase()}${f[1] ? ` (${f[1]})` : ""}` }, range: [s.x[0], s.x[s.x.length - 1]] }, yaxis: { ...AXIS, mirror: true, title: { text: "Output power (mW)" }, rangemode: "tozero" } }, PLOT_CONFIG);
  }
  const src = r.source ? `${r.source.kind} laser of this design${r.source.I_mA ? ` at ${fmt(r.source.I_mA, 3)} mA` : ""}` : "entered values";
  const info = (n) => Object.entries(n).map(([q, v]) => `${esc(q.replace(/ \(([^)]*)\)$/, ""))} ${fmt(v, 3)}${(/ \(([^)]*)\)$/.exec(q) || [, ""])[1] ? " " + / \(([^)]*)\)$/.exec(q)[1] : ""}`).join("; ");
  out.innerHTML = warnHTML(r.warnings) + `<p class="note" style="padding-top:8px">Light: ${fmt(r.power_mW, 3)} mW at ${r.wavelength.toFixed(3)} nm (${src}). Waveguide: n<sub>eff</sub> ${r.n_eff.toFixed(4)}, group index ${r.n_g.toFixed(3)}, etched ${Math.round(r.etch_nm)} nm deep.</p>
    <table class="t"><thead><tr><th>Output</th><th class="r">Power (mW)</th><th class="r">Relative to the laser (dB)</th><th class="r">Photocurrent (mA)</th><th class="r">Contrast in the spectrum (dB)</th></tr></thead><tbody>${one.map((o) => `<tr><td>${esc(o.name)}</td><td class="n">${fmt(o.power_mW, 4)}</td><td class="n">${o.T_dB <= -119 ? "—" : o.T_dB.toFixed(2)}</td><td class="n">${fmt(o.current_mA, 4)}</td><td class="n">${o.contrast_dB.toFixed(2)}</td></tr>`).join("")}</tbody></table>
    <table class="t" style="margin-top:14px"><thead><tr><th>Part, at the laser's wavelength</th><th class="r">Power entering (mW)</th><th class="r">Lost in it (mW)</th><th>Details</th></tr></thead><tbody>${d.parts.map((q) => `<tr><td>${esc(q.name)}</td><td class="n">${fmt(q.in_mW, 4)}</td><td class="n">${fmt(Math.abs(q.lost_mW) < 1e-12 ? 0 : q.lost_mW, 4)}</td><td class="def">${info(q.notes)}</td></tr>`).join("")}</tbody></table>
    <p class="note" style="padding-top:8px">Negative loss is gain. The method and its limits are under Help.</p>`;
}
function picCSV() {
  const d = PC.data; if (!d) return; const r = d.results, w = d.spectrum, plain = Object.entries(r).filter(([, v]) => v == null || ["number", "string"].includes(typeof v));
  download(`${slug()}_circuit.csv`, csvText([["quantity", "value"], ...plain, [], ["output", "power_mW", "relative_to_laser_dB", "photocurrent_mA", "contrast_dB", "fsr_nm", "fwhm_nm"], ...d.outputs.map((o) => [o.name, o.power_mW, o.T_dB, o.current_mA, o.contrast_dB, o.fsr_nm, o.fwhm_nm]), [],
    ["part", "power_in_mW", "lost_mW", "details"], ...d.parts.map((q) => [q.name, q.in_mW, q.lost_mW, Object.entries(q.notes).map(([k, v]) => `${k} = ${v}`).join("; ")]), [],
    ...(d.sweep ? [[`${d.sweep.name}: ${d.sweep.param}`, ...d.sweep.outputs.map((o) => `${o.name}_mW`)], ...d.sweep.x.map((x, i) => [x, ...d.sweep.outputs.map((o) => o.power_mW[i])]), []] : []),
    ["wavelength_nm", ...d.outputs.map((o) => `${o.name}_dB`), "back_to_laser_dB"], ...w.wavelength.map((x, i) => [x, ...d.outputs.map((o) => o.dB[i]), w.back_dB[i]])]));
}
