/* Browser check of the single-file tool with the real Python engine.
 *   python build_single.py /tmp/GAMMA-EEL.html
 *   node tests/browser/ui_test.js /tmp/GAMMA-EEL.html [folder for screenshots]
 * Needs Playwright. Behind a firewall set PYODIDE_DIR and PLOTLY_JS to local copies of what the page loads from the CDN. */
const { chromium } = require("playwright"); const fs = require("fs"), path = require("path"), assert = require("assert");
(async () => {
  const file = path.resolve(process.argv[2]), shots = process.argv[3], T0 = Date.now();
  const br = await chromium.launch(); const pg = await br.newPage({ viewport: { width: 1500, height: 900 } });
  const errors = []; pg.on("pageerror", (e) => errors.push(String(e))); pg.on("console", (m) => { if (["error", "warning"].includes(m.type())) errors.push(m.text()); });
  if (process.env.PYODIDE_DIR) await pg.route("https://cdn.jsdelivr.net/**", (r) => {
    const u = new URL(r.request().url()), p = u.pathname.includes("plotly") ? process.env.PLOTLY_JS : path.join(process.env.PYODIDE_DIR, path.basename(u.pathname));
    const type = { ".js": "text/javascript", ".wasm": "application/wasm", ".json": "application/json" }[path.extname(p)] || "application/octet-stream";
    return r.fulfill({ body: fs.readFileSync(p), contentType: type, headers: { "access-control-allow-origin": "*" } });
  });
  if (process.env.PYODIDE_DIR) await pg.route("https://fonts.googleapis.com/**", (r) => r.fulfill({ body: "", contentType: "text/css" }));
  const shot = async (n) => { if (shots) await pg.screenshot({ path: path.join(shots, n + ".png") }); };
  const R = () => pg.evaluate(() => S.analysis && S.analysis.results);
  const settle = async () => { await pg.waitForTimeout(350); await pg.waitForFunction(() => !BUSY.n); await pg.waitForTimeout(150); };
  const set = async (sel, v) => { await pg.fill(sel, String(v)); await pg.dispatchEvent(sel, "change"); await settle(); };
  const tab = async (t) => { await pg.click(`[data-tab=${t}]`); await pg.waitForTimeout(250); };
  const act = async (a) => { await pg.click("[data-menu=file]"); const dl = /^(save|csv)/.test(a) ? pg.waitForEvent("download") : null; await pg.click(`#menu-file [data-act="${a}"]`); return dl; };
  await pg.goto("file://" + file); await pg.waitForSelector("#loading.hidden", { state: "attached", timeout: 90000 }); await settle();
  await pg.evaluate(() => { window.showSaveFilePicker = undefined; });
  console.log("started in", Date.now() - T0, "ms; one analysis", await pg.evaluate(() => { const t = performance.now(); runAnalysis(); return Math.round(performance.now() - t); }), "ms");

  let r = await R(); assert(Math.abs(r.gamma - 0.0780) < 5e-4 && Math.abs(r.alpha_m - 47.32) < 0.01 && r.n_wells === 6);
  await shot("1-field");
  await tab("results"); await shot("2-results");
  await tab("active"); await set("#ar-bias", 300); r = await R(); assert(r.active_model.bias.P1_mW > 30); await shot("3-gain");
  await set("#c-len", 1018); assert(Math.abs((await R()).alpha_m - 12.505) < 0.01);
  await set("#c-len", "abc".length ? -5 : 0); assert.equal(await pg.inputValue("#c-len"), "1018");            // refused, old value kept
  await set("#c-r1", ""); r = await R(); assert(Math.abs(r.R1 - r.R_plane_wave) < 1e-12);
  await pg.click("#btn-undo"); await settle(); assert.equal((await R()).R1, 0.28);
  // edit a layer in the editor: thicker wells raise the confinement
  const g0 = (await R()).gamma; await tab("field"); await pg.click('.dg-layer[data-path="stack,3,0"]'); await pg.waitForTimeout(100);
  await shot("4-editor"); await set('#props [data-f="thickness"]', 8); assert((await R()).gamma > g0 * 1.1); await pg.keyboard.press("Escape");
  await pg.selectOption("#c-pol", "TM"); await settle(); assert((await R()).polarization === "TM"); await pg.selectOption("#c-pol", "TE"); await settle();
  // save, change, reopen: the same results come back
  const before = await R(), d = await act("save"), f = "/tmp/_eel_test.eel.json"; await d.saveAs(f); assert.equal(JSON.parse(fs.readFileSync(f)).version, 2);
  await act("new-blank"); await settle(); assert.equal((await R()).n_wells, 1); await shot("5-blank");
  await pg.setInputFiles("#file-input", f); await settle(); assert(Math.abs((await R()).g_th - before.g_th) < 1e-9);
  for (const c of ["structure", "index_profile", "field", "results", "gain"]) { const x = await act("csv-" + c); await x.saveAs("/tmp/_eel.csv"); const t = fs.readFileSync("/tmp/_eel.csv", "utf8"); assert(t.split("\n").length > 5 && !/undefined|NaN/.test(t), c); }
  // absorption by the carriers in the wells: off by default, saved with the design, refused without inputs for GaN
  await act("tpl-inp_1550nm_6qw_ucsb1999"); await settle(); assert((await R()).alpha_carriers === 0 && !(await pg.isVisible("#cl-k")));
  await pg.click("#c-cl"); await set("#c-extra", 0); r = await R(); assert(r.alpha_carriers > 10 && r.alpha_carriers < 12 && Math.abs(r.alpha_i - r.alpha_carriers) < 0.01);
  await set("#cl-k", 150); assert((await R()).alpha_carriers > 19); await tab("results"); await shot("7-carriers");
  const cd = await act("save"); await cd.saveAs(f); assert.equal(JSON.parse(fs.readFileSync(f)).version, 4);
  await set("#cl-k", ""); await pg.setInputFiles("#file-input", f); await settle(); assert((await R()).alpha_carriers > 19 && (await pg.inputValue("#cl-k")) === "150");
  await act("tpl-gan_405nm_kawaguchi2016"); await settle(); r = await R(); assert(r.leaky && r.warnings.length); await tab("results"); await shot("6-gan");
  // ridge: off by default, drawn on every edit, solved on request, saved with the design
  await act("tpl-inp_1550nm_6qw_ucsb1999"); await settle(); await tab("ridge"); await shot("9-ridge-off");
  const box = async (sel) => { await pg.click(sel); await settle(); };
  await box("#rg-on"); await set("#rg-width", 3); await set("#rg-al", 80); await shot("9-ridge-drawn");
  const t1 = Date.now(); await pg.click("#rg-run"); await pg.waitForTimeout(300); await pg.waitForFunction(() => !BUSY.n, null, { timeout: 120000 }); await pg.waitForTimeout(300);
  console.log("ridge solved in", Date.now() - t1, "ms");
  const q = await pg.evaluate(() => ({ err: RG.error, r: RG.data && RG.data.results })); assert.equal(q.err, "");
  assert(q.r.lateral_mode === 0 && q.r.n_eff < q.r.slab_n_eff && q.r.gamma > 0.05 && q.r.gamma < 0.09); await shot("9-ridge-solved");
  // the other lateral mode is there already: shown at once, not solved again
  const sw = await pg.evaluate(() => { const t = performance.now(), s = document.querySelector("#rg-mode"), all = RG.all; s.value = "1"; s.dispatchEvent(new Event("change"));
    return { ms: performance.now() - t, same: all === RG.all, stale: ridgeStale(), busy: BUSY.n, mode: RG.data.results.lateral_mode, text: document.querySelector("#rg-kpis").textContent, n: RG.data.results.n_eff.toFixed(5) }; });
  assert(sw.same && !sw.stale && !sw.busy && sw.mode === 1 && sw.text.includes(sw.n) && sw.ms < 1000, JSON.stringify(sw)); await settle(); await shot("9-ridge-mode1");
  console.log("mode switched in", Math.round(sw.ms), "ms");
  await pg.selectOption("#rg-mode", "0"); await settle();
  await pg.evaluate(() => { document.querySelector("#rg-out").scrollIntoView(); }); await shot("9-ridge-table");
  await pg.setViewportSize({ width: 900, height: 800 }); await settle(); await shot("9-ridge-narrow"); await pg.setViewportSize({ width: 1500, height: 900 });
  // far field: the stack's vertical curve, and both directions of the solved cross-section
  await tab("far"); const ff = await pg.evaluate(() => ({ n: ffCurves().map((c) => c.fwhm_deg), t: document.querySelector("#ff-out").textContent, m: document.querySelector("#plot-ff-map").data.length }));
  assert(ff.n.length === 3 && Math.abs(ff.n[0] - 40.6) < 0.5 && Math.abs(ff.n[1] - ff.n[0]) < 4 && ff.n[2] < ff.n[1] && ff.m === 1, JSON.stringify(ff)); await shot("8-far"); await pg.evaluate(() => document.querySelector("#plot-ff-map").scrollIntoView({ block: "end" })); await shot("8-far-map");
  { const dl = pg.waitForEvent("download"); await pg.click("#ff-csv"); await (await dl).saveAs("/tmp/_eel.csv"); assert(fs.readFileSync("/tmp/_eel.csv", "utf8").split("\n").length > 700); } 
  // heat: off, then p-side up and down with the power curve of the solved mode
  await tab("heat"); assert(await pg.evaluate(() => !HT.data)); await pg.click("#ht-on"); await settle();
  for (const [id, v] of [["#ht-t0", "60"], ["#ht-t1", "120"], ["#ht-rs", "4"]]) { await pg.fill(id, v); await pg.dispatchEvent(id, "change"); }
  await settle(); const ht = () => pg.evaluate(() => ({ e: HT.error, R: HT.data && HT.data.R_th, cw: !!(HT.data && HT.data.cw), stale: !!ridgeStale() }));
  const up = await ht(); await shot("8-heat-up"); await pg.selectOption("#ht-mount", "p"); await settle(); const dn = await ht(); await shot("8-heat-down");
  assert(up.cw && dn.cw && !dn.stale && dn.R < up.R, JSON.stringify([up, dn]));
  await pg.evaluate(() => document.querySelector("#plot-ht-li").scrollIntoView({ block: "end" })); await shot("8-heat-power");
  await pg.evaluate(() => document.querySelector("#ht-out").scrollIntoView({ block: "end" })); await shot("8-heat-table");
  { const dl = pg.waitForEvent("download"); await pg.click("#ht-csv"); await (await dl).saveAs("/tmp/_eel.csv"); assert(fs.readFileSync("/tmp/_eel.csv", "utf8").includes("R_th_K_per_W")); }
  await pg.click("#ht-on"); await settle(); await tab("ridge");
  // DFB grating: off by default, a first layer and depth are proposed, the solved 2D mode is used and stays valid
  await tab("dfb"); assert(await pg.evaluate(() => !DF.data)); await box("#df-on"); await shot("8-dfb");
  const df = () => pg.evaluate(() => ({ e: DF.error, r: DF.data && DF.data.results, stale: !!ridgeStale() })); let dq = await df();
  assert(!dq.e && dq.r.two_d && !dq.stale && dq.r.kappa_cm > 1 && Math.abs(dq.r.wavelength - dq.r.bragg_nm) < 1e-3, JSON.stringify(dq));
  await pg.evaluate(() => document.querySelector("#df-out").scrollIntoView()); await shot("8-dfb-table");
  await set("#df-kappa", 40); await set("#df-shift", 0); await set("#df-r2", 0.9); assert(await pg.isVisible("#df-p2")); await shot("8-dfb-hr");
  const t3 = Date.now(); await pg.click("#df-ph-run"); await pg.waitForTimeout(300); await pg.waitForFunction(() => !BUSY.n, null, { timeout: 60000 }); console.log("facet phases in", Date.now() - t3, "ms");
  assert(await pg.evaluate(() => DF.phases.margin_cm.length === 16)); await pg.evaluate(() => document.querySelector("#plot-dfb-p").scrollIntoView({ block: "end" })); await shot("8-dfb-phases");
  { const dl = pg.waitForEvent("download"); await pg.click("#df-csv"); await (await dl).saveAs("/tmp/_eel.csv"); const x = fs.readFileSync("/tmp/_eel.csv", "utf8"); assert(x.includes("kappa_cm") && x.split("\n").length > 1500 && !/undefined|NaN/.test(x)); }
  { const dl = pg.waitForEvent("download"); await pg.click("#df-ph-csv"); await (await dl).saveAs("/tmp/_eel.csv"); assert(fs.readFileSync("/tmp/_eel.csv", "utf8").split("\n").length > 34); }
  const dg = await act("save"); await dg.saveAs(f); assert.equal(JSON.parse(fs.readFileSync(f)).version, 6); await box("#df-on"); assert(await pg.evaluate(() => !DF.data));
  // DBR laser on the same design, then the published one; the solved 2D mode stays valid
  await tab("dbr"); assert(await pg.evaluate(() => !DB.data)); await box("#db-on"); await shot("8-dbr");
  const db = () => pg.evaluate(() => ({ e: DB.error, r: DB.data && DB.data.results, stale: !!ridgeStale() })); let bq = await db();
  assert(!bq.e && bq.r.two_d && !bq.stale && bq.r.kappa_cm > 1 && Math.abs(bq.r.wavelength - bq.r.bragg_nm) < 1e-3, JSON.stringify(bq));
  await pg.selectOption("#db-front", "grating"); await settle(); await pg.selectOption("#db-pas", "butt"); await settle(); bq = await db(); assert(!bq.e && bq.r.kL_front > 0 && bq.r.joint < 1 && bq.r.R1 === 0 && Math.abs(bq.r.wavelength - bq.r.bragg_nm) < 1e-3 && await pg.isVisible("#db-gm"), JSON.stringify(bq)); await shot("8-dbr-butt");
  await set("#db-np", -0.003); assert(Math.abs((await db()).r.wavelength - bq.r.wavelength) > 0.05);
  const t4 = Date.now(); await pg.click("#db-map-run"); await pg.waitForTimeout(300); await pg.waitForFunction(() => !BUSY.n, null, { timeout: 60000 }); console.log("tuning map in", Date.now() - t4, "ms");
  assert(await pg.evaluate(() => DB.map.wavelength.length === 24)); await pg.evaluate(() => document.querySelector("#plot-dbr-m").scrollIntoView({ block: "end" })); await shot("8-dbr-map");
  { const dl = pg.waitForEvent("download"); await pg.click("#db-csv"); await (await dl).saveAs("/tmp/_eel.csv"); const x = fs.readFileSync("/tmp/_eel.csv", "utf8"); assert(x.includes("index_change_of_gratings") && x.split("\n").length > 1200 && !/undefined|NaN/.test(x)); }
  { const dl = pg.waitForEvent("download"); await pg.click("#db-map-csv"); await (await dl).saveAs("/tmp/_eel.csv"); assert(fs.readFileSync("/tmp/_eel.csv", "utf8").split("\n").length > 50); }
  const bg = await act("save"); await bg.saveAs(f); assert.equal(JSON.parse(fs.readFileSync(f)).version, 7); await box("#db-on"); assert(await pg.evaluate(() => !DB.data)); await tab("ridge");
  const rd = await act("save"); await rd.saveAs(f); assert.equal(JSON.parse(fs.readFileSync(f)).version, 3);
  await act("new-blank"); await settle(); assert(!(await pg.isChecked("#rg-on")));
  // buried heterostructure
  await act("tpl-inp_1300nm_ridge_pdown_1990"); await settle(); await tab("heat");       // no 2D mode solved: resistance and map only
  const pd = await pg.evaluate(() => [HT.data && HT.data.R_th, !!(HT.data && HT.data.cw), HT.outline && HT.outline.polygons.length]);
  assert(Math.abs(pd[0] - 52.6) < 0.5 && !pd[1] && pd[2] > 5, JSON.stringify(pd)); await shot("8-heat-template");
  await act("tpl-inp_1310nm_dbr_etri2019"); await settle(); await tab("dbr"); await shot("8-dbr-template"); const et = await db();
  assert(!et.e && Math.abs(et.r.slope_1_W_per_A - 0.25) < 0.02 && et.r.smsr_dB > 40, JSON.stringify(et)); await pg.evaluate(() => document.querySelector("#plot-dbr-t").scrollIntoView({ block: "end" })); await shot("8-dbr-tuning"); await pg.evaluate(() => document.querySelector("#db-out").scrollIntoView()); await shot("8-dbr-table");
  // sampled gratings: the published SGDBR laser, its two-mirror map, and one mirror changed by hand
  await act("tpl-inp_1550nm_sgdbr_ucsb"); await settle(); await tab("dbr"); await pg.evaluate(() => document.querySelector("#db-on").scrollIntoView({ block: "center" })); await shot("8-sgdbr"); const sg = await db();
  assert(!sg.e && Math.abs(sg.r.wavelength - sg.r.comb_nm) < 0.1 && Math.abs(sg.r.repeat_nm - 45.4) < 0.5 && await pg.isVisible("#db-nfs") && !(await pg.isVisible("#db-lf")) && await pg.isDisabled("#db-np"), JSON.stringify(sg));
  const t5 = Date.now(); await pg.click("#db-map-run"); await pg.waitForTimeout(300); await pg.waitForFunction(() => !BUSY.n, null, { timeout: 90000 }); console.log("two-mirror map in", Date.now() - t5, "ms");
  assert(await pg.evaluate(() => DB.map.axes === "mirrors" && Math.max(...DB.map.wavelength.flat()) - Math.min(...DB.map.wavelength.flat()) > 35));
  await pg.evaluate(() => document.querySelector("#plot-dbr-m").scrollIntoView({ block: "end" })); await shot("8-sgdbr-map"); await pg.evaluate(() => document.querySelector("#db-out").scrollIntoView()); await shot("8-sgdbr-table");
  { const dl = pg.waitForEvent("download"); await pg.click("#db-map-csv"); await (await dl).saveAs("/tmp/_eel.csv"); assert(fs.readFileSync("/tmp/_eel.csv", "utf8").includes("mirror at end 2")); }
  { const dl = pg.waitForEvent("download"); await pg.click("#db-csv"); await (await dl).saveAs("/tmp/_eel.csv"); const x = fs.readFileSync("/tmp/_eel.csv", "utf8"); assert(x.includes("rear_sample_um") && !/undefined|NaN/.test(x)); }
  await set("#db-nf", -0.00131); assert(Math.abs(Math.abs((await db()).r.wavelength - sg.r.wavelength) - 5.2) < 0.3); await box("#db-align"); assert(!(await pg.isDisabled("#db-np")));
  const sf = await act("save"); await sf.saveAs("/tmp/_eel8.json"); assert.equal(JSON.parse(fs.readFileSync("/tmp/_eel8.json")).version, 9);
  // the modulator behind that laser: calculated, Mach-Zehnder, measured table, CSV
  await act("tpl-inp_1550nm_sgdbr_ucsb"); await settle(); await tab("eam"); await settle(); await shot("8-eam"); const ea = () => pg.evaluate(() => ({ e: EA.error, r: EA.data && EA.data.results })); const e1 = await ea();
  assert(!e1.e && e1.r.laser === "DBR" && e1.r.extinction_dB > 11 && e1.r.extinction_dB < 16 && Math.abs(e1.r.f3dB_GHz - 4) < 0.5, JSON.stringify(e1));
  await pg.evaluate(() => document.querySelector("#plot-eam-a").scrollIntoView({ block: "end" })); await shot("8-eam-2"); await pg.evaluate(() => document.querySelector("#ea-out").scrollIntoView()); await shot("8-eam-table");
  { const dl = pg.waitForEvent("download"); await pg.click("#ea-csv"); await (await dl).saveAs("/tmp/_eel.csv"); const x = fs.readFileSync("/tmp/_eel.csv", "utf8"); assert(x.includes("transmission_dB") && x.includes("index_change_carriers") && !/undefined|NaN/.test(x)); }
  await pg.selectOption("#ea-type", "mz"); await settle(); await set("#ea-len", 1000); const e2 = await ea(); assert(!e2.e && e2.r.V_pi > 1.5 && e2.r.V_pi < 3.5 && await pg.isDisabled("#ea-model"), JSON.stringify(e2)); await pg.evaluate(() => document.querySelector("#ea-on").scrollIntoView({ block: "center" })); await shot("8-eam-mz");
  await pg.selectOption("#ea-type", "ea"); await settle(); await pg.selectOption("#ea-model", "table"); await settle(); assert(/two or more points/.test((await ea()).e));
  await pg.evaluate(() => { const b = document.querySelector("#ea-table"); b.value = "0, 5\n2, 60\n5, 150"; b.dispatchEvent(new Event("change")); }); await settle(); const e3 = await ea(); assert(!e3.e && Math.abs(e3.r.alpha_off - 90) < 0.1, JSON.stringify(e3)); await shot("8-eam-measured");
  // circuits: the published ring filter, an example, and editing the schematic by hand
  const pc = () => pg.evaluate(() => ({ e: PC.error, r: PC.data && PC.data.results, o: PC.data && PC.data.outputs.map((x) => ({ ...x, dB: 0 })), n: picOf(S.design).parts.length, w: picOf(S.design).wires.length, stale: PC.key !== picKey() }));
  const solve = async () => { await pg.click("#pc-run"); await pg.waitForTimeout(300); await pg.waitForFunction(() => !BUSY.n, null, { timeout: 120000 }); };
  await act("tpl-inp_1550nm_ring_hhi2002"); await settle(); await tab("pic"); await shot("8-pic-ring"); const t6 = Date.now(); await solve(); console.log("ring circuit in", Date.now() - t6, "ms"); const c1 = await pc();
  assert(!c1.e && Math.abs(c1.o[0].fsr_nm - 0.383) < 0.004 && Math.abs(c1.o[0].fwhm_nm - 0.04) < 0.002, JSON.stringify(c1)); await shot("8-pic-ring-solved");
  await pg.evaluate(() => document.querySelector("#plot-pic-s").scrollIntoView({ block: "start" })); await shot("8-pic-ring-plot");
  await act("tpl-inp_1550nm_sgdbr_ucsb"); await settle(); await tab("pic"); await pg.selectOption("#pc-ex", "mzm"); await settle(); const t7 = Date.now(); await solve(); console.log("Mach-Zehnder circuit in", Date.now() - t7, "ms"); const c2 = await pc();
  assert(!c2.e && c2.r.source.kind === "DBR" && c2.r.total_dB > 1 && c2.r.total_dB < 3 && c2.n === 6, JSON.stringify(c2)); await pg.evaluate(() => document.querySelector("#pc-ex").scrollIntoView({ block: "center" })); await shot("8-pic-mzm"); await pg.evaluate(() => document.querySelector("#plot-pic-w").scrollIntoView({ block: "center" })); await shot("8-pic-mzm-sweep");
  { const dl = pg.waitForEvent("download"); await pg.click("#pc-csv"); await (await dl).saveAs("/tmp/_eel.csv"); const x = fs.readFileSync("/tmp/_eel.csv", "utf8"); assert(x.includes("Arm 1") && x.includes("back_to_laser_dB") && !/undefined|NaN/.test(x)); }
  { const dl = pg.waitForEvent("download"); await pg.click("#pc-svg"); await (await dl).saveAs("/tmp/_eel.svg"); const x = fs.readFileSync("/tmp/_eel.svg", "utf8"); assert(x.startsWith("<svg") && x.includes("Arm 2") && !/undefined|NaN/.test(x)); }
  await pg.evaluate(() => document.querySelector("#pc-canvas").scrollIntoView({ block: "center" }));
  const hit = async (sel) => { const b = await pg.locator(sel).boundingBox(); await pg.mouse.click(b.x + b.width / 2, b.y + b.height / 2); };
  await hit('[data-part="5"] > rect'); await pg.click("#pc-del"); await settle(); let c3 = await pc(); assert(c3.n === 5 && c3.w === 3 && c3.stale, JSON.stringify(c3));
  await hit('[data-port="3/1"]'); await hit('[data-port="6/0"]'); await settle(); c3 = await pc(); assert(c3.w === 4); 
  { const b = await pg.locator('[data-part="6"] > rect').boundingBox(); await pg.mouse.move(b.x + b.width / 2, b.y + b.height / 2); await pg.mouse.down(); await pg.mouse.move(b.x + b.width / 2 + 60, b.y + b.height / 2 + 40, { steps: 4 }); await pg.mouse.up(); await settle(); }
  assert(await pg.evaluate(() => { const q = picOf(S.design).parts.find((x) => x.id === 6); return q.x > 770 && q.y > 150; }));
  await hit('[data-part="3"] > rect'); await pg.click('[data-add="mirror"]'); await settle(); await solve(); c3 = await pc(); assert(!c3.e && c3.n === 6 && c3.r.warnings.some((x) => /open ports/.test(x)), JSON.stringify(c3)); await shot("8-pic-edited");
  const sp = await act("save"); await sp.saveAs("/tmp/_eel10.json"); assert.equal(JSON.parse(fs.readFileSync("/tmp/_eel10.json")).version, 10);
  await act("tpl-inp_1300nm_8qw_buried_att1991"); await settle(); await tab("ridge"); await shot("9-buried-drawn");
  assert((await pg.inputValue("#rg-kind")) === "buried" && !(await pg.isVisible("#rg-ins")) && await pg.isVisible("#rg-fill") && !(await pg.isVisible("#rg-low")));
  await pg.selectOption("#rg-show", "both"); await pg.click("#rg-run"); await pg.waitForTimeout(300); await pg.waitForFunction(() => !BUSY.n, null, { timeout: 120000 }); await pg.waitForTimeout(300);
  const bh = await pg.evaluate(() => ({ e: RG.error, I: RG.data && RG.data.results.active_model.threshold.I_th_mA, w: RG.data && RG.data.results.width_um }));
  assert(bh.I > 9 && bh.I < 11 && bh.w === 1.5, JSON.stringify(bh)); await shot("9-buried-solved");
  await pg.selectOption("#rg-block", "pn"); await settle(); assert(await pg.isVisible("#rg-low") && (await pg.inputValue("#rg-dop")) === "1e18"); await shot("9-buried-pn");
  await pg.selectOption("#rg-kind", "ridge"); await settle(); assert(await pg.isVisible("#rg-ins") && (await pg.inputValue("#rg-at")) === "top");
  // current spreading and antiguiding: the mode is followed to threshold
  await act("tpl-gan_440nm_4qw_ridge_fbh2015"); await settle(); await tab("ridge"); assert(await pg.isChecked("#rg-cs") && await pg.isChecked("#rg-ag"));
  const t2 = Date.now(); await pg.click("#rg-run"); await pg.waitForTimeout(300); await pg.waitForFunction(() => !BUSY.n, null, { timeout: 120000 }); await pg.waitForTimeout(300);
  console.log("ridge with carriers solved in", Date.now() - t2, "ms");
  const cur = await pg.evaluate(() => ({ e: RG.error, I: RG.data && RG.data.results.active_model.threshold.I_th_mA, plot: document.querySelector("#plot-rg-gain").style.display }));
  assert(cur.I > 90 && cur.I < 110 && cur.plot === "", JSON.stringify(cur)); await shot("9-ridge-carriers");
  await pg.evaluate(() => { document.querySelector("#plot-rg-gain").scrollIntoView(); }); await shot("9-ridge-gain");
  await pg.evaluate(() => { const b = document.querySelector("#rg-cs"); b.checked = false; b.dispatchEvent(new Event("change")); }); assert(await pg.isDisabled("#rg-csw") && !(await pg.isDisabled("#rg-r")));
  await act("new-blank"); await settle();
  await pg.setInputFiles("#file-input", f); await settle(); await tab("ridge"); assert(await pg.isChecked("#rg-on")); assert.equal(await pg.inputValue("#rg-al"), "80");
  for (const t of ["layers", "materials", "notes", "about"]) { await tab(t); await shot("7-" + t); }
  await tab("field"); await pg.setViewportSize({ width: 900, height: 800 }); await settle(); await shot("8-narrow");
  assert.deepEqual(errors, []); console.log("browser checks passed"); await br.close();
})().catch((e) => { console.error(e); process.exit(1); });
