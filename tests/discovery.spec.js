// benchsiDE CI: the Discovery screen's CAMERA settings, its module heatmap, and row names of the Autopilot heatmap.
// The reference p-values are limma::camera (limma 3.68.5) on the same log-expression matrix and modules:
// inter.gene.cor = 0.01 (limma's default) and inter.gene.cor = NA (estimated per module; the app's default).
const { test, expect } = require("@playwright/test");
const path = require("path");
const fs = require("fs");

const ROOT = path.resolve(__dirname, "..");
const PAGE = "file://" + path.join(ROOT, "index.html");
const read = (p) => fs.readFileSync(path.join(ROOT, p), "utf8");
const LIMMA = [
  { name: "V-type ATPase subunits", n: 19, p_fixed: 4.24469021405464e-05, p_est: 0.038569723920673, cor: 0.0637868020108085 },
  { name: "Ceacam*", n: 6, p_fixed: 4.79025539505012e-05, p_est: 0.0431952870481895, cor: 0.207079436828732 },
  { name: "Laminin subunits", n: 11, p_fixed: 0.000202441901188118, p_est: 0.115259034789917, cor: 0.277602893184739 },
  { name: "Synaptotagmin like tandem C2 proteins", n: 8, p_fixed: 0.00378061174865857, p_est: 0.048639295401925, cor: 0.0202973896585887 },
  { name: "Relaxin family", n: 3, p_fixed: 0.105153801019625, p_est: 0.212346071938457, cor: 0.109349200090355 },
];

async function loadDemo(page) {
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => { el("species").value = "mouse"; useBuiltinAnno(); loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow(); },
    [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.waitForFunction(() => typeof nG !== "undefined" && nG > 0 && document.querySelector("#p_pca .main-svg"), null, { timeout: 120000 });
}

test("Discovery: CAMERA with estimated and with fixed inter-gene correlation equals limma; the fixed setting carries its warning", async ({ page }) => {
  test.setTimeout(240000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  await loadDemo(page);
  const run = (cor) => page.evaluate((cor) => {
    switchTab("disco"); el("selA").value = "Basal"; el("selB").value = "LP"; el("dscgmt").checked = false; el("dsccor").value = cor; discoveryRun(["Basal", "LP"]);
    const d = DISCO, by = {}; d.rows.forEach((r) => { by[r.name] = { n: r.m, p: r.p, pEst: r.pEst, cor: r.cor, q: r.q, qEst: r.qEst }; });
    return { cor: d.cor, n: d.rows.length, by, info: el("dscinfo").innerText, warn: !!document.querySelector("#dscinfo .warnchip"), cards: el("dscout").innerText.slice(0, 4000) };
  }, cor);
  expect(await page.evaluate(() => el("dsccor").value)).toBe("est");   // the estimated correlation is the default
  const est = await run("est");
  expect(est.cor).toBe("est"); expect(est.warn).toBe(false); expect(est.info).toMatch(/adjusted for the inter-gene correlation of its members/);
  const fix = await run("fixed");
  expect(fix.cor).toBe("fixed"); expect(fix.n).toBe(est.n); expect(fix.warn).toBe(true);
  expect(fix.info).toMatch(/inter-gene correlation fixed at 0\.01 \(limma's default\)/); expect(fix.info).toMatch(/calls too many modules/);
  expect(fix.info).toMatch(/With the estimated correlation, \d+ modules? reach(es)? FDR ≤ 0\.05/); expect(fix.info).toMatch(/as a ranking, not as tested findings/);
  expect(fix.cards).toMatch(/\(estimated correlation: p [^,]+, FDR [^)]+\)/);
  for (const r of LIMMA) {
    const e = est.by[r.name], f = fix.by[r.name];
    expect(e, r.name).toBeTruthy(); expect(e.n).toBe(r.n);
    expect(Math.abs(Math.log10(e.p / r.p_est)), r.name + " estimated").toBeLessThan(1e-6);
    expect(Math.abs(Math.log10(f.p / r.p_fixed)), r.name + " fixed").toBeLessThan(1e-6);
    expect(Math.abs(e.cor - r.cor)).toBeLessThan(1e-8);
    expect(e.p).toBe(e.pEst); expect(f.pEst).toBe(e.p);   // the fixed run reports the estimated-correlation p beside its own
  }
  // export, caption wording, methods text and session carry the setting
  const csv = await page.evaluate(async () => { let t = null; const o = downloadCSV; downloadCSV = (x) => { t = x; }; try { el("dscexport").click(); await new Promise((r) => setTimeout(r, 300)); } finally { downloadCSV = o; } return t; });
  expect(csv.split("\n")[0]).toContain("test,p,FDR,p_estimated_correlation,FDR_estimated_correlation,n_individually_significant");
  expect(csv.split("\n")[1]).toContain("CAMERA (inter-gene correlation fixed at 0.01)");
  expect(await page.evaluate(() => discoTestName(DISCO.rows[0]))).toBe("CAMERA competitive test with the inter-gene correlation fixed at 0.01");
  expect(await page.evaluate(() => { genMethods(); return el("methodstext").textContent; })).toMatch(/inter-gene correlation fixed at 0\.01 for every module \(limma's default/);
  const ss = await page.evaluate(() => { const s = JSON.parse(JSON.stringify(sessionState())); el("dsccor").value = "est"; applySession(s); return [s.disco.cor, el("dsccor").value]; });
  expect(ss).toEqual(["fixed", "fixed"]);
  expect(errors).toEqual([]);
});

test("Discovery module heatmap: the columns are ordered by group and the axis is labelled; Autopilot heatmap names every row", async ({ page }) => {
  test.setTimeout(240000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  await loadDemo(page);
  const ov = await page.evaluate(async () => {
    switchTab("disco"); el("selA").value = "Basal"; el("selB").value = "LP"; el("dscgmt").checked = false; el("dsccor").value = "est"; discoveryRun();
    await new Promise((r) => setTimeout(r, 400));
    const g = el("p_modoverview"), a = { tt: g.layout.xaxis.ticktext.slice(), nx: g.data[0].x.length, cd: g.data[0].customdata[0].slice(), rev: g._fullLayout.yaxis.range[0] > g._fullLayout.yaxis.range[1], y0: g.data[0].y[0], top: DISCO.rows[0].name, nsh: (g.layout.shapes || []).length };
    drawModuleOverview(true); await new Promise((r) => setTimeout(r, 300));
    const g2 = el("p_modoverview"); a.grp = g2.layout.xaxis.ticktext.slice(); a.ang = g2.layout.xaxis.tickangle;
    a.groupsOrdered = a.cd.map((id) => S.find((s) => s.id === id).group);
    a.drawn = [...g2.querySelectorAll(".xtick text")].map((t) => t.textContent);
    return a;
  });
  // nine samples: every sample is named, in group order; the leading module is the top row
  expect(ov.nx).toBe(9); expect(ov.tt).toEqual(ov.cd); expect(ov.tt.every((t) => t.length > 0)).toBe(true);
  expect(ov.groupsOrdered).toEqual(ov.groupsOrdered.slice().sort((a, b) => ["Basal", "LP", "ML"].indexOf(a) - ["Basal", "LP", "ML"].indexOf(b)));
  expect(ov.nsh).toBe(2); expect(ov.rev).toBe(true); expect(ov.y0).toBe(ov.top);
  // with many samples (or when asked) the groups are named under the columns
  expect(ov.grp.slice().sort()).toEqual(["Basal", "LP", "ML"]); expect(ov.ang).toBe(0); expect(ov.drawn.slice().sort()).toEqual(["Basal", "LP", "ML"]);
  // heatmap of 100 genes at a capped height: every gene is named, in columns beside the rows, at no less than 4.5 pt
  const hm = await page.evaluate(async () => {
    switchTab("heat"); el("heatsrc").value = "de"; el("heatN").value = "100"; drawHeat(); await new Promise((r) => setTimeout(r, 400));
    const sv = [el("expsize").value, Object.assign({}, EXPCFG)], out = {};
    try {
      el("expsize").value = "custom"; EXPCFG.w = 174; EXPCFG.h = 150; EXPCFG.pt = 8;
      let P = printSpec(el("p_heat")); const names = P.figure.data[0].y.map(String); out.r150 = apAllRowLabels(P);
      const an = (P.figure.layout.annotations || []).filter((a) => a.yref === "y" && a.xanchor === "right");
      out.n = names.length; out.named = an.map((a) => a.text).sort().join("|") === names.slice().sort().join("|"); out.ys = an.map((a) => a.y).sort((a, b) => a - b).join(",") === names.map((_, i) => i).join(",");
      out.fsPt = an[0].font.size / PXMM / 25.4 * 72; out.tickOff = P.figure.layout.yaxis.showticklabels === false;
      const pitch = (P.H - P.figure.layout.margin.t - P.figure.layout.margin.b) / names.length; out.fits = out.r150.c * pitch >= 1.249 * an[0].font.size;
      out.png = (await Plotly.toImage(P.figure, { format: "png", width: P.W, height: P.H })).length;
      // a height with room for every row: the axis itself names all rows
      el("heatN").value = "25"; drawHeat(); await new Promise((r) => setTimeout(r, 300));
      EXPCFG.h = 150; P = printSpec(el("p_heat")); out.r25 = apAllRowLabels(P) || null; out.tv = (P.figure.layout.yaxis.tickvals || []).length; out.n25 = P.figure.data[0].y.length;
    } finally { el("expsize").value = sv[0]; Object.keys(EXPCFG).forEach((k) => delete EXPCFG[k]); Object.assign(EXPCFG, sv[1]); }
    return out;
  });
  expect(hm.n).toBe(100); expect(hm.named).toBe(true); expect(hm.ys).toBe(true); expect(hm.tickOff).toBe(true);
  expect(hm.r150.c).toBeGreaterThanOrEqual(2); expect(hm.fsPt).toBeGreaterThanOrEqual(4.5); expect(hm.fits).toBe(true); expect(hm.png).toBeGreaterThan(20000);
  expect(hm.r25).toBe(null); expect(hm.tv).toBe(hm.n25); expect(hm.n25).toBe(25);
  expect(errors).toEqual([]);
});
