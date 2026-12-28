// benchsiDE CI: the DESeq2 option of the Differential expression tab.
// Numerical agreement with DESeq2 in R is tested in validation.spec.js (36 of the 106 checks) and in the
// self-test; this file tests what the user sees: the button, the calls, the notes, the export and the session.
const { test, expect } = require("@playwright/test");
const path = require("path");
const fs = require("fs");

const ROOT = path.resolve(__dirname, "..");
const PAGE = "file://" + path.join(ROOT, "index.html");
const read = (p) => fs.readFileSync(path.join(ROOT, p), "utf8");
const REF = JSON.parse(read("validation/gse63310_reference.json")).deseq2;
const THR = JSON.parse(read("validation/deseq2_threshold_reference.json"));   // Rscript validation/deseq2_threshold.R

async function loadDemo(page) {
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => {
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
    loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow(); switchTab("de");
  }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.waitForFunction(() => typeof nG !== "undefined" && nG > 0);
  await page.selectOption("#selA", "Basal"); await page.selectOption("#selB", "LP");
}

test("DESeq2: button, calls equal to R, notes, export with NA, session", async ({ page }) => {
  test.setTimeout(180000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  await loadDemo(page);
  // counts start with the moderated t, as every input does; DESeq2 is offered and is fitted through its button
  expect(await page.evaluate(() => [deMethod, DEMETHOD_SET, getComputedStyle(el("deseq2btn")).display !== "none", el("detreatname").textContent])).toEqual(["mod", false, true, "TREAT"]);
  expect(await page.evaluate(() => { drawDE(); return el("deprior").textContent; })).not.toMatch(/DESeq2 called at least one gene/);
  await page.click('#demethod button[data-m="deseq2"]');
  await page.waitForFunction(() => deMethod === "deseq2" && !PROGBUSY && deCache && deCache.method === "deseq2" && /up in LP/.test(el("decounts").textContent), null, { timeout: 60000 });
  // every DESeq2 result carries the outcome of the null-split study; the limma tests do not
  expect(await page.evaluate(() => { drawDE(); return el("deprior").textContent; })).toMatch(/3 samples in the smaller group: dispersion estimates rest on very few replicates\. benchsiDE calibration: on random splits of healthy or non-lesional skin, in which no gene should differ, DESeq2 called at least one gene at adjusted p ≤ 0\.05 in 97–100 of 100 splits with 3 samples per group, 75–89 with 5 and 47–55 with 10 \(moderated t: 14–21, 3–5 and 2–7\); DESeq2 in R gives the same calls\./);
  await page.click('#demethod button[data-m="voom"]'); await page.click('#demethod button[data-m="deseq2"]');
  await page.waitForFunction(() => deMethod === "deseq2" && deCache && deCache.method === "deseq2" && /up in LP/.test(el("decounts").textContent), null, { timeout: 60000 });
  const a = await page.evaluate(() => {
    const r = computeDE(); let up = 0, dn = 0, noP = 0, noQ = 0;
    for (let g = 0; g < nG; g++) { if (r.q[g] <= 0.05 && Math.abs(r.lfc[g]) >= 1) { if (r.lfc[g] > 0) up++; else dn++; } if (r.na[g] >= 2) noP++; if (r.na[g] >= 1) noQ++; }
    return { up, dn, noP, noQ, pills: el("decounts").textContent, note: el("deprior").textContent, treatDisabled: el("detreat").disabled, label: deMethodLabel(), rule: deRuleText(0.05, 1),
      methods: deMethodsText(), finite: Array.from(r.lfc).every(Number.isFinite) && Array.from(r.p).every(Number.isFinite) && Array.from(r.q).every(Number.isFinite) };
  });
  expect([a.up, a.dn]).toEqual(REF.full.hits);                       // identical to DESeq2 in R
  expect([a.noP, a.noQ]).toEqual(REF.full.na);
  expect(a.pills).toContain(a.up.toLocaleString("en-US") + " up in LP");
  expect(a.finite).toBe(true);                                       // NA is carried by the mask, not by NaN in the arrays
  expect(a.note).toMatch(/DESeq2 fit: 9 samples, 6 residual df/);
  expect(a.note).toMatch(/15 flagged as count outliers by Cook's distance have no adjusted p in DESeq2/);
  expect(a.treatDisabled).toBe(false);                               // the threshold test is offered with DESeq2 (tested below)
  expect(a.label).toBe("DESeq2 (negative binomial Wald test)"); expect(a.rule).toMatch(/DESeq2$/);
  expect(a.methods).toMatch(/Love MI, Huber W & Anders S/); expect(a.methods).toMatch(/DESeq2 version 1\.50\.2/); expect(a.methods).toMatch(/fitted to all 9 samples of the 3 groups/);
  // another contrast reuses the fit; the two-group option fits again
  const b = await page.evaluate(() => {
    const k0 = DSQCACHE.key; el("selA").value = "LP"; el("selB").value = "ML"; deKey = ""; const r = computeDE(); const same = DSQCACHE.key === k0;
    let up = 0, dn = 0; for (let g = 0; g < nG; g++) if (r.q[g] <= 0.05 && Math.abs(r.lfc[g]) >= 1) { if (r.lfc[g] > 0) up++; else dn++; }
    el("selA").value = "Basal"; el("selB").value = "LP"; deKey = ""; return { same, hits: [up, dn] };
  });
  expect(b.same).toBe(true); expect(b.hits).toEqual(REF.full_ml_lp.hits);
  // export: Wald statistic column, NA where DESeq2 gives none, header describes the fit
  const csv = await page.evaluate(() => { let text = null; const orig = saveBlob; saveBlob = (bl, f) => { window.__f = f; bl.text().then((t) => { window.__csv = t; }); }; el("deexport").click(); saveBlob = orig; return new Promise((res) => setTimeout(() => res({ f: window.__f, t: window.__csv }), 800)); });
  expect(csv.f).toBe("DE_LP_vs_Basal.csv");
  const lines = csv.t.split("\n"), head = lines.filter((l) => l.startsWith("#")), cols = lines[head.length].split(","), body = lines.slice(head.length + 1);
  expect(head.join("\n")).toMatch(/DESeq2 \(negative binomial Wald test\)/); expect(head.join("\n")).toMatch(/independent filtering at alpha 0\.05/); expect(head.join("\n")).toMatch(/NA in p: count outlier by Cook's distance/);
  expect(cols).toContain("wald_stat"); expect(body.length).toBe(16624);
  const pi = cols.indexOf("p"), qi = cols.indexOf("FDR");
  expect(body.filter((l) => l.split(",")[pi] === "NA").length).toBe(REF.full.na[0]); expect(body.filter((l) => l.split(",")[qi] === "NA").length).toBe(REF.full.na[1]);
  expect(csv.t).not.toMatch(/NaN|undefined/);
  // the session keeps the test; an input without counts does not offer it
  const s = await page.evaluate(() => { const ss = JSON.parse(JSON.stringify(sessionState())); return ss.de.method; });
  expect(s).toBe("deseq2");
  const c = await page.evaluate(() => {
    const hd = ["gene"], rows = []; for (let j = 1; j <= 6; j++) hd.push("s" + j);
    for (let g = 0; g < 300; g++) rows.push(["g" + g].concat(hd.slice(1).map((_, j) => (5 + Math.sin(g * (j + 1)) + (j > 2 && g < 30 ? 2 : 0)).toFixed(3))).join("\t"));
    loadFromText(hd.join("\t") + "\n" + rows.join("\n"), "sample\tgroup\ns1\tA\ns2\tA\ns3\tA\ns4\tB\ns5\tB\ns6\tB"); GROUPTYPE = "auto"; analyzeNow();
    return { has: HASCOUNTS, shown: getComputedStyle(el("deseq2btn")).display !== "none", method: deMethod };
  });
  expect(c).toEqual({ has: false, shown: false, method: "mod" });
  expect(errors).toEqual([]);
});

test("DESeq2: genes that switch on are called; uncalled large changes are named", async ({ page }) => {
  test.setTimeout(180000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  await page.goto(PAGE);
  // 4 control and 8 + 8 treated samples of very different depth; 40 genes are absent in control, variable in the
  // treated groups, and one animal per treated group barely responds
  const r = await page.evaluate(() => {
    let seed = 11; const rnd = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648; }, gauss = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(6.283185307 * rnd());
    const pois = (l) => { if (l > 50) return Math.max(0, Math.round(l + Math.sqrt(l) * gauss())); let k = 0, p = Math.exp(-l), s = p; const u = rnd(); while (u > s && k < 500) { k++; p *= l / k; s += p; } return k; };
    const grp = [].concat(Array(4).fill("control"), Array(8).fill("treated"), Array(8).fill("treated_ko")), n = grp.length, hd = ["gene"], des = ["sample\tgroup"];
    const depth = Array.from({ length: n }, (_, j) => 0.4 * Math.pow(7, ((j * 7) % n) / (n - 1)));
    for (let j = 0; j < n; j++) { hd.push("s" + (j + 1)); des.push("s" + (j + 1) + "\t" + grp[j]); }
    const rows = [hd.join("\t")];
    for (let g = 0; g < 3000; g++) { const on = g < 40, base = 20 * Math.pow(2, 6 * rnd()), c = [(on ? "on" : "g") + g];
      for (let j = 0; j < n; j++) { const trt = grp[j] !== "control", weak = j === 6 || j === 15,     // one animal per treated group barely responds
          mu = on ? (trt ? (weak ? 2 : 150 * Math.exp(1.2 * gauss())) : 0.15) : base * Math.exp(0.25 * gauss()); c.push(pois(mu * depth[j])); }
      rows.push(c.join("\t")); }
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
    loadFromText(rows.join("\n"), des.join("\n")); GROUPTYPE = "auto"; analyzeNow(); switchTab("de");
    el("selA").value = "control"; el("selB").value = "treated"; el("selFDR").value = "0.05"; el("fcthr").value = "1";
    const called = (res) => { let k = 0; for (let g = 0; g < nG; g++) if (/^on/.test(GENES[g]) && res.q[g] <= 0.05 && res.lfc[g] >= 1) k++; return k; };
    const kept = GENES.slice(0, nG).filter((x) => /^on/.test(x)).length, o = { kept, def: deMethod };
    deMethod = "voom"; deKey = ""; let res = computeDE(); o.voom = called(res);
    { for (let g = 0; g < nG; g++) if (/^on/.test(GENES[g])) res.q[g] = 0.5; o.fake = { n: deUncalledBig(res, 0.05).length, note: deUncalledText(res, 0.05) }; drawDE(); o.fake.shown = el("deprior").textContent; deKey = ""; computeDE(); }
    deMethod = "deseq2"; deKey = ""; res = computeDE(); o.err = res.err || null; o.dsq = called(res); o.dsqNote = deUncalledText(res, 0.05);
    return o;
  });
  expect(r.err).toBe(null); expect(r.def).toBe("mod"); expect(r.kept).toBeGreaterThanOrEqual(35);
  expect(r.dsq).toBeGreaterThanOrEqual(r.kept - 2);                 // DESeq2 calls the genes that switch on
  expect(r.dsq).toBeGreaterThanOrEqual(r.voom);
  // the notice for uncalled genes: the same result with the adjusted p of the switched-on genes set above the threshold
  expect(r.fake.n).toBe(r.kept); expect(r.fake.note).toMatch(/genes with \|log₂FC\| ≥ 4 and almost no counts in one group are not called at FDR ≤ 0\.05 \(on\d+/);
  expect(r.fake.note).toMatch(/compare with DESeq2 or the moderated t/); expect(r.fake.shown).toContain("almost no counts in one group are not called");
  expect(errors).toEqual([]);
});

test("quality control: depth as the main axis of variation is flagged; the demo is not", async ({ page }) => {
  test.setTimeout(180000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  await page.goto(PAGE);
  // 4 + 8 samples of very different depth and no group difference; the relative level of 1,500 genes falls with
  // depth, as when library complexity differs between samples
  const f = await page.evaluate(() => {
    let seed = 3; const rnd = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648; };
    const pois = (l) => { if (l > 60) return Math.max(0, Math.round(l + Math.sqrt(l) * Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(6.283185307 * rnd()))); let k = 0, p = Math.exp(-l), s = p; const u = rnd(); while (u > s && k < 600) { k++; p *= l / k; s += p; } return k; };
    const n = 12, depth = Array.from({ length: n }, (_, j) => 0.3 * Math.pow(16, ((j * 5) % n) / (n - 1))), hd = ["gene"], des = ["sample\tgroup"];
    for (let j = 0; j < n; j++) { hd.push("s" + (j + 1)); des.push("s" + (j + 1) + "\t" + (j % 3 === 0 ? "A" : "B")); }
    const rows = [hd.join("\t")]; for (let g = 0; g < 4000; g++) { const mu = 30 + 300 * rnd(), c = ["g" + g]; for (let j = 0; j < n; j++) c.push(pois(mu * depth[j] * (g < 1500 ? Math.pow(depth[j], -0.7) : 1))); rows.push(c.join("\t")); }
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe"; loadFromText(rows.join("\n"), des.join("\n")); GROUPTYPE = "auto"; analyzeNow();
    window.__nG = nG; return qcFlags().filter((x) => /^Depth drives the main axis of variation/.test(x)); });
  expect(f.length).toBe(1); expect(f[0]).toMatch(/follows library size within the groups \(r = [01]\.\d\d\)/); expect(f[0]).toMatch(/Check whether the groups differ in depth/);
  // a treatment that raises a third of the genes changes library size with the group: that is not flagged
  const t = await page.evaluate(() => {
    let seed = 8; const rnd = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648; }, hd = ["gene"], des = ["sample\tgroup"], n = 12;
    for (let j = 0; j < n; j++) { hd.push("s" + (j + 1)); des.push("s" + (j + 1) + "\t" + (j < 6 ? "A" : "B")); }
    const rows = [hd.join("\t")]; for (let g = 0; g < 3000; g++) { const mu = 50 + 500 * rnd(), c = ["g" + g]; for (let j = 0; j < n; j++) c.push(Math.round(mu * (g < 1000 && j >= 6 ? 6 : 1) * (0.9 + 0.2 * rnd()))); rows.push(c.join("\t")); }
    loadFromText(rows.join("\n"), des.join("\n")); GROUPTYPE = "auto"; analyzeNow();
    // the most variable genes come from the better-expressed half of the kept genes
    const idx = S.map((s, i) => i), top = topVarGenes(L, idx, 500), mu = (g) => { let s = 0; for (const j of idx) s += L[g * nS + j]; return s / idx.length; };
    const all = Array.from({ length: nG }, (_, g) => mu(g)).sort((a, b) => a - b), med = (all[Math.floor((nG - 1) / 2)] + all[Math.ceil((nG - 1) / 2)]) / 2;
    return { flag: qcFlags().filter((x) => /^Depth drives/.test(x)).length, n: top.length, floor: top.every((g) => mu(g) >= med), half: top.length <= Math.ceil(nG / 2), cap: CAPSPEC.p_pca() }; });
  expect(t.flag).toBe(0); expect(t.n).toBe(500); expect(t.floor).toBe(true); expect(t.half).toBe(true); expect(t.cap).toMatch(/most variable genes among the better-expressed half of the kept genes/);
  await loadDemo(page);
  expect(await page.evaluate(() => qcFlags().filter((x) => /^Depth drives/.test(x)).length)).toBe(0);
  expect(errors).toEqual([]);
});

test("DESeq2: the fold-change threshold test equals results(lfcThreshold, greaterAbs) of DESeq2 in R", async ({ page }) => {
  test.setTimeout(240000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  // the demo with the block covariate of validation/reference.R (b1/b2 alternating in matrix column order)
  const counts = read("demo/GSE63310_counts.tsv"), cols = counts.slice(0, counts.indexOf("\n")).trim().split("\t").slice(1);
  const cell = Object.fromEntries(read("demo/GSE63310_design.tsv").trim().split("\n").slice(1).map((l) => l.split("\t")));
  const design = "sample\tcelltype\tblk\talias\n" + cols.map((c, j) => [c, cell[c], j % 2 ? "b2" : "b1", "k_" + cell[c]].join("\t")).join("\n");   // alias: identical to the groups
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => { document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe"; loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow(); switchTab("de"); }, [counts, design]);
  await page.waitForFunction(() => typeof nG !== "undefined" && nG > 0);
  expect(await page.evaluate(() => [nG, FACTOR, Object.keys(COVARS).includes("blk")])).toEqual([THR.n_kept, "celltype", true]);
  const run = (A, B, fit, cov, T, alpha) => page.evaluate(([A, B, fit, cov, T, alpha, G]) => {
    deMethod = "deseq2"; DEMETHOD_SET = true; DEFIT = fit; DECOVSEL = cov; DETREAT = true; el("selA").value = A; el("selB").value = B; el("fcthr").value = String(T); el("selFDR").value = alpha; deKey = "";
    const r = computeDE(); let up = 0, dn = 0, noP = 0, noQ = 0, std = 0;
    for (let g = 0; g < nG; g++) { if (r.q[g] <= +alpha && Math.abs(r.lfc[g]) >= T) { if (r.lfc[g] > 0) up++; else dn++; } if (r.na[g] >= 2) noP++; if (r.na[g] >= 1) noQ++; if (r.ebQ[g] <= +alpha) std++; }
    return { err: r.err || null, hits: [up, dn], na: [noP, noQ], std, treat: r.treat, stat: G.map((g) => r.tv[g]), lfc: G.map((g) => r.lfc[g]), p: G.map((g) => r.p[g]), pNA: G.map((g) => r.na[g] >= 2) };
  }, [A, B, fit, cov, T, alpha, THR.compared_genes]);
  const cases = [["full_1", "Basal", "LP", "all", [], "0.05"], ["full_0585", "Basal", "LP", "all", [], "0.05"], ["full_2_a10", "Basal", "LP", "all", [], "0.10"],
    ["full_ml_lp_1", "LP", "ML", "all", [], "0.05"], ["pair_1", "Basal", "LP", "pair", [], "0.05"], ["full_blk_1", "Basal", "LP", "all", ["blk"], "0.05"]];
  for (const [name, A, B, fit, cov, alpha] of cases) {
    const R0 = THR[name], a = await run(A, B, fit, cov, R0.threshold, alpha);
    expect(a.err, name).toBeNull(); expect(a.treat, name).toEqual({ lfc: R0.threshold, kind: "deseq2" });
    expect(a.hits, name + ": genes called up and down").toEqual(R0.hits);          // identical to DESeq2 in R
    expect(a.na, name + ": genes without p and without adjusted p").toEqual(R0.na);
    let dS = 0, dL = 0, dP = 0;
    R0.stat.forEach((v, i) => { if (v === "NA" || v === null) return; dS = Math.max(dS, Math.abs(a.stat[i] - v)); dL = Math.max(dL, Math.abs(a.lfc[i] - R0.lfc[i])); if (R0.p[i] !== "NA" && R0.p[i] !== null && !a.pNA[i]) dP = Math.max(dP, Math.abs(a.p[i] - R0.p[i]) / Math.max(R0.p[i], 1e-300)); });
    expect(dS, name + ": Wald statistic").toBeLessThan(1e-3); expect(dL, name + ": log2 fold change").toBeLessThan(1e-3); expect(dP, name + ": p (relative)").toBeLessThan(1e-2);
  }
  // what the user sees: the option names the DESeq2 test; pills, axis, rule, methods text and export say so; the standard results stay available for ranking
  const u = await page.evaluate(() => {
    DEFIT = "all"; DECOVSEL = []; el("selA").value = "Basal"; el("selB").value = "LP"; el("fcthr").value = "1"; el("selFDR").value = "0.05"; deKey = ""; syncTreatUI(); drawDE();
    const r = computeDE(); let std = 0; for (let g = 0; g < nG; g++) if (r.ebQ[g] <= 0.05 && Math.abs(r.lfc[g]) >= 1) std++;
    return { name: el("detreatname").textContent, disabled: el("detreat").disabled, checked: el("detreat").checked, pills: el("decounts").textContent, rule: deRuleText(0.05, 1), methods: deMethodsText(), std,
      axis: (el("p_volcano").layout.yaxis.title.text || el("p_volcano").layout.yaxis.title) };
  });
  expect(u.name).toBe("DESeq2 lfcThreshold"); expect(u.disabled).toBe(false); expect(u.checked).toBe(true);
  expect(u.pills).toMatch(/DESeq2 threshold: \|log₂FC\| > 1, FDR ≤ 0\.05/); expect(u.pills).toContain(THR.full_1.hits[0].toLocaleString("en-US") + " up in LP");
  expect(u.rule).toMatch(/DESeq2 threshold test of \|log₂FC\| > 1, FDR ≤ 0\.05/);
  expect(u.methods).toMatch(/DESeq2 Wald test of \|log₂ fold change\| greater than 1 \(lfcThreshold with altHypothesis "greaterAbs"/); expect(u.methods).not.toMatch(/TREAT/);
  expect(String(u.axis)).toMatch(/DESeq2 threshold, \|log₂FC\| > 1/);
  expect(u.std).toBe(REF.full.hits[0] + REF.full.hits[1]);            // ebQ: the standard Wald results, as without the option
  const csv = await page.evaluate(() => { const orig = saveBlob; saveBlob = (bl) => { bl.text().then((t) => { window.__csv = t; }); }; el("deexport").click(); saveBlob = orig; return new Promise((res) => setTimeout(() => res(window.__csv), 800)); });
  const lines = csv.split("\n"), nh = lines.filter((l) => l.startsWith("#")).length;
  expect(lines[nh]).toMatch(/wald_stat,p_threshold,FDR_threshold,call$/); expect(csv).not.toMatch(/NaN|undefined/);
  // a covariate identical to the groups is removed and leaves ~ group: with two groups the result is R's for ~ group
  const al = await page.evaluate(() => { deMethod = "deseq2"; DETREAT = false; DEFIT = "pair"; DECOVSEL = ["alias"]; deKey = ""; const r = computeDE(); let up = 0, dn = 0, noP = 0, noQ = 0;
    for (let g = 0; g < nG; g++) { if (r.q[g] <= 0.05 && Math.abs(r.lfc[g]) >= 1) { if (r.lfc[g] > 0) up++; else dn++; } if (r.na[g] >= 2) noP++; if (r.na[g] >= 1) noQ++; }
    const o = { err: r.err || null, hits: [up, dn], na: [noP, noQ], dropped: (r.prior.covDropped || []).length }; DEFIT = "all"; DECOVSEL = []; DETREAT = true; deKey = ""; return o; });
  expect(al.err).toBeNull(); expect(al.dropped).toBeGreaterThan(0); expect(al.hits).toEqual(REF.pair.hits); expect(al.na).toEqual(REF.pair.na);
  // the limma tests keep TREAT under the same switch; the Welch t has no threshold test
  const v = await page.evaluate(() => { deMethod = "voom"; deKey = ""; syncTreatUI(); const r = computeDE(); const o = { name: el("detreatname").textContent, kind: r.treat && r.treat.kind }; deMethod = "welch"; syncTreatUI(); o.welchDisabled = el("detreat").disabled; return o; });
  expect(v).toEqual({ name: "TREAT", kind: "treat", welchDisabled: true });
  expect(errors).toEqual([]);
});

test("DESeq2: a fit that takes time shows a progress bar and gives the same result as the direct fit", async ({ page }) => {
  test.setTimeout(240000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => { loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow(); }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.waitForFunction(() => typeof nG !== "undefined" && nG > 0 && !PROGBUSY);
  // the moderated t, the starting test, needs no fit: the tab opens without a bar
  await page.evaluate(() => { window.__seen = []; const o = progSet; progSet = function (stage, frac) { window.__seen.push([stage, frac]); return o.apply(this, arguments); }; });
  await page.click('#tabs button[data-tab="de"]'); await page.waitForFunction(() => /up in/.test(el("decounts").textContent));
  expect(await page.evaluate(() => [deMethod, dsqNeedsFit(), window.__seen.length])).toEqual(["mod", false, 0]);
  await page.click('#demethod button[data-m="deseq2"]');
  await page.waitForFunction(() => !PROGBUSY && /up in/.test(el("decounts").textContent), null, { timeout: 120000 });
  const r = await page.evaluate(() => ({ n: window.__seen.length, stages: [...new Set(window.__seen.map((x) => x[0]).filter(Boolean))], mono: window.__seen.every((x, i, a) => i === 0 || x[1] >= a[i - 1][1] - 1e-9),
    last: window.__seen[window.__seen.length - 1][1], need: dsqNeedsFit(), tab: document.querySelector("#tabs button.active").dataset.tab, title: dsqProgressTitle() }));
  expect(r.n).toBeGreaterThan(5); expect(r.mono).toBe(true); expect(r.need).toBe(false); expect(r.tab).toBe("de");
  expect(r.stages).toEqual(expect.arrayContaining(["gene-wise dispersions", "final dispersions and Wald tests"]));   // the trend is one short step and is not always drawn
  expect(r.title).toMatch(/DESeq2/);
  // bit-identical to the fit made in one piece
  const eq = await page.evaluate(() => { const a = computeDE(), q1 = Array.from(a.q), l1 = Array.from(a.lfc), p1 = Array.from(a.p); DSQCACHE = null; deKey = ""; const b = computeDE(); return [q1.every((v, i) => v === b.q[i]), l1.every((v, i) => v === b.lfc[i]), p1.every((v, i) => v === b.p[i])]; });
  expect(eq).toEqual([true, true, true]);
  // a cached fit shows no second bar: another contrast of the same fit, and the tab opened again
  const again = await page.evaluate(async () => { window.__seen = []; el("selA").value = "LP"; el("selB").value = "ML"; el("selA").dispatchEvent(new Event("change")); await new Promise((r) => setTimeout(r, 600)); return { n: window.__seen.length, need: dsqNeedsFit(), pills: el("decounts").textContent }; });
  expect(again.n).toBe(0); expect(again.need).toBe(false); expect(again.pills).toMatch(/up in ML/);
  expect(errors).toEqual([]);
});
