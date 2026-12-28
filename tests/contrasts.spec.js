// benchsiDE CI: figures across contrasts.
// (1) Enrichment across contrasts: every pair or every group against a reference; rows by FDR or as listed by the
//     user under group titles; cells FRY signed -log10 FDR or GSEA NES by gene permutation.
// (2) Fold-change violins: per contrast, a violin of the genes called up and one of the genes called down, over grey
//     points of the tested genes, with the numbers of called genes.
const { test, expect } = require("@playwright/test");
const path = require("path");
const fs = require("fs");

const ROOT = path.resolve(__dirname, "..");
const PAGE = "file://" + path.join(ROOT, "index.html");
const read = (p) => fs.readFileSync(path.join(ROOT, p), "utf8");

async function loadDemo(page) {
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => { el("species").value = "mouse"; useBuiltinAnno(); loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow(); },
    [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.waitForFunction(() => typeof nG !== "undefined" && nG > 0);
}

test("Enrichment across contrasts: reference group, term groups, NES equal to the GSEA table, export", async ({ page }) => {
  test.setTimeout(240000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  await loadDemo(page);
  const r = await page.evaluate(() => {
    useBuiltin("hallmark_mm"); switchTab("enrich"); const out = { def: [deMethod, el("enrmatmode").value, el("enrmatval").value, el("enrmatref").value, el("enrmatn").value] };
    // as before: all pairs, the 25 sets with the smallest FDR, FRY
    runEnrMatrix();
    const fdrOf = (name, c) => { const k = ENRMAT.sets.findIndex((s) => s.name === name); return [ENRMAT.cols[c][k].q, ENRMAT.cols[c][k].dir]; };
    out.top = { rows: ENRMAT.ord.length, contrasts: ENRMAT.contrasts.slice(), nSets: ENRMAT.sets.length, title: el("p_enrmat").layout.title.text, cap: CAPSPEC.p_enrmat(),
      e2f: fdrOf("HALLMARK_E2F_TARGETS", 0), ox: fdrOf("HALLMARK_OXIDATIVE_PHOSPHORYLATION", 1), text: el("p_enrmat").data[0].text || null };
    el("enrmatn").value = "8"; runEnrMatrix(); out.top8 = ENRMAT.ord.length;
    // every group against Basal; rows listed by the user; NES in the cells
    enrmatRefFill(); out.refOpts = [...el("enrmatref").options].map((o) => o.value); el("enrmatref").value = "Basal";
    el("enrmatmode").value = "groups"; el("enrmatmode").dispatchEvent(new Event("change")); out.boxShown = [el("enrmatgrpwrap").style.display, el("enrmatnwrap").style.display];
    el("enrmatgroups").value = ""; runEnrMatrix(); out.empty = el("enrmatout").textContent;
    el("enrmatkw").value = "interferon"; enrmatAddKeyword(); out.kw = [el("enrmatgroups").value, el("enrmatkwnote").textContent];
    el("enrmatkw").value = "zzzz"; enrmatAddKeyword(); out.kwNone = el("enrmatkwnote").textContent;
    el("enrmatgroups").value += "\n# Proliferation\nE2F targets\ng2m checkpoint\nHALLMARK_E2F_TARGETS\nnot a set name\n\n# Metabolism\noxidative phosphorylation\n";
    el("enrmatval").value = "nes"; el("enrmatprint").checked = true; runEnrMatrix();
    const E = ENRMAT, tr = el("p_enrmat").data[0];
    out.grp = { contrasts: E.contrasts.slice(), groups: E.groups.map((g) => [g.title, g.idx.map((k) => E.sets[k].name)]), unmatched: E.unmatched, y: tr.y.slice(), z: tr.z, text: tr.text,
      note: el("enrmatout").textContent, cap: CAPSPEC.p_enrmat(), e2f: fdrOf("HALLMARK_E2F_TARGETS", 0), ox: fdrOf("HALLMARK_OXIDATIVE_PHOSPHORYLATION", 1), contrasts0: E.contrasts[0],
      nes: Object.fromEntries(E.ord.map((k) => [E.sets[k].name, Array.from(E.nes[k])])) };
    el("enrmatprint").checked = false; el("enrmatprint").dispatchEvent(new Event("change")); out.starsOnly = el("p_enrmat").data[0].text.flat().filter((t) => t !== "" && t !== "*").length;
    // the GSEA table with gene permutation, for LP vs Basal and for ML vs Basal: the same NES
    out.table = {};
    for (const B of ["LP", "ML"]) { el("selA").value = "Basal"; el("selB").value = B; deKey = ""; el("gseaperm").value = "gene"; runGSEA();
      out.table[B] = Object.fromEntries(enrResults.rows.map((x) => [x.name, x.NES])); out.tmode = GSEAMODE; }
    return out;
  });
  expect(r.def).toEqual(["mod", "top", "fdr", "", "25"]);
  expect(r.top.rows).toBe(25); expect(r.top.contrasts).toEqual(["LP vs Basal", "ML vs Basal", "ML vs LP"]); expect(r.top.nSets).toBe(50); expect(r.top.text).toBeNull();
  expect(r.top.title).toMatch(/^FRY per contrast, BH within contrast · top 25 sets by best FDR$/);
  expect(r.top.cap).toMatch(/the 25 gene sets with the smallest FDR in any contrast\. Colour: signed −log₁₀ FDR of the FRY directional test \(limma\) with Benjamini–Hochberg correction within each contrast over all 50 sets tested/);
  expect(r.top8).toBe(8);
  expect(r.refOpts).toEqual(["", "Basal", "LP", "ML"]); expect(r.boxShown).toEqual(["block", "none"]);
  expect(r.empty).toMatch(/No set name in the box matches/);
  expect(r.kw[0]).toBe("# interferon\nHALLMARK_INTERFERON_ALPHA_RESPONSE\nHALLMARK_INTERFERON_GAMMA_RESPONSE\n"); expect(r.kw[1]).toMatch(/^2 sets added/); expect(r.kwNone).toMatch(/No set name of the loaded library contains "zzzz"/);
  const g = r.grp;
  expect(g.contrasts).toEqual(["LP vs Basal", "ML vs Basal"]);                      // each group against the reference
  expect(g.groups).toEqual([["interferon", ["HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE"]],
    ["Proliferation", ["HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"]], ["Metabolism", ["HALLMARK_OXIDATIVE_PHOSPHORYLATION"]]]);   // names without prefix, any case; a set listed twice is shown once
  expect(g.unmatched).toEqual(["not a set name"]); expect(g.note).toMatch(/1 line not matched to a set of the library within the size limits: not a set name/);
  expect(g.y).toEqual(["<b>interferon</b>", "interferon alpha response", "interferon gamma response", "<b>Proliferation</b>", "e2f targets", "g2m checkpoint", "<b>Metabolism</b>", "oxidative phosphorylation"]);
  expect(g.z[0]).toEqual([null, null]); expect(g.z[3]).toEqual([null, null]);          // title rows carry no cells
  // FDR is over all sets of the library whichever rows are shown: the same values as in the top-sets run
  expect(g.e2f).toEqual(r.top.e2f); expect(g.ox).toEqual(r.top.ox);
  // NES: the value of the GSEA table (permute: genes; 1,000 permutations for this library) for the same contrast
  expect(r.tmode).toBe("genes");
  for (const [name, v] of Object.entries(g.nes)) { expect(Math.abs(v[0] - r.table.LP[name]), name + " LP").toBeLessThan(1e-9); expect(Math.abs(v[1] - r.table.ML[name]), name + " ML").toBeLessThan(1e-9); }
  expect(g.z[4][0]).toBeCloseTo(g.nes.HALLMARK_E2F_TARGETS[0], 10); expect(g.z[4][0]).toBeLessThan(-2);
  // printed: NES with * where FRY FDR <= 0.05 in the same direction
  expect(g.text[4][0]).toBe(g.nes.HALLMARK_E2F_TARGETS[0].toFixed(2) + "*"); expect(g.e2f[0]).toBeLessThan(0.05); expect(g.e2f[1]).toBe("Down");
  const oxStar = g.ox[0] <= 0.05 && ((g.ox[1] === "Down") === (g.nes.HALLMARK_OXIDATIVE_PHOSPHORYLATION[1] < 0));
  expect(/\*$/.test(g.text[7][1])).toBe(oxStar); expect(r.starsOnly).toBe(0);
  expect(g.note).toMatch(/Gene permutation ignores the correlation between genes, so NES ranks sets and is not a test; the asterisks come from FRY\./);
  expect(g.note).toMatch(/The rows are sets chosen by the user\./);
  expect(g.cap).toMatch(/\(each group compared with Basal\): 5 gene sets chosen by the user, in 3 groups\. Colour: GSEA normalized enrichment score.*1,000 gene permutations.*a ranking, not a test\)\. \*: FDR ≤ 0\.05 in the same direction by the FRY directional test/);
  // export: every tested set, the shown ones marked with their group and NES
  const csv = await page.evaluate(() => { const orig = saveBlob; saveBlob = (bl) => { bl.text().then((t) => { window.__csv = t; }); }; el("enrmatexp").click(); saveBlob = orig; return new Promise((res) => setTimeout(() => res(window.__csv), 800)); });
  const lines = csv.split("\n").filter((l) => l && !l.startsWith("#"));
  expect(lines[0]).toBe("set,LP vs Basal FDR,LP vs Basal direction,ML vs Basal FDR,ML vs Basal direction,shown_in_figure,group,LP vs Basal NES,ML vs Basal NES");
  expect(lines.length).toBe(51);
  const e2f = lines.find((l) => l.startsWith("HALLMARK_E2F_TARGETS,")).split(","); expect(e2f[5]).toBe("yes"); expect(e2f[6]).toBe("Proliferation"); expect(+e2f[7]).toBeCloseTo(g.nes.HALLMARK_E2F_TARGETS[0], 3);
  const other = lines.find((l) => l.startsWith("HALLMARK_APOPTOSIS,")).split(","); expect(other.slice(5)).toEqual(["no", "", "", ""]);
  expect(errors).toEqual([]);
});

test("Fold-change violins: counts equal the all-pairs table; reference group; caption", async ({ page }) => {
  test.setTimeout(120000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  await loadDemo(page);
  const r = await page.evaluate(() => {
    switchTab("de"); const out = { before: el("lfcviolcfg").style.display }; runAllPairs(); out.after = el("lfcviolcfg").style.display;
    el("lfcviolbtn").click(); const d = el("p_lfcviol").data;
    out.all = { cols: LFCVIOL.cols, pairs: ALLPAIRS.rows.map((x) => [x.B + " vs " + x.A, x.up, x.dn]), types: d.map((t) => t.type), nViolin: d.filter((t) => t.type === "violin").map((t) => t.y.length), vCols: d.filter((t) => t.type === "violin").map((t) => t.line.color), vSign: d.filter((t) => t.type === "violin").map((t) => Math.sign(Math.min(...t.y)) === Math.sign(Math.max(...t.y)) ? Math.sign(t.y[0]) : 0),
      nPts: d.filter((t) => t.type !== "violin").map((t) => t.y.length), ptCols: d.filter((t) => t.type !== "violin").map((t) => t.marker.color), ticks: el("p_lfcviol").layout.xaxis.ticktext, ann: el("p_lfcviol").layout.annotations.map((a) => a.text.replace(/<[^>]+>/g, "")),
      shapes: el("p_lfcviol").layout.shapes.map((s) => s.y0), cap: CAPSPEC.p_lfcviol(), note: el("lfcviolout").textContent,
      vOutside: d.filter((t) => t.type === "violin").every((t) => t.y.every((v) => Math.abs(v) >= 1)), genes: d[0].text.slice(0, 3) };
    lfcViolRefFill(); el("lfcviolref").value = "LP"; el("lfcviolref").dispatchEvent(new Event("change")); out.ref = { labs: LFCVIOL.cols.map((c) => c.lab), cap: CAPSPEC.p_lfcviol() };
    // the figure follows a new run of the table: another threshold
    el("fcthr").value = "2"; deKey = ""; runAllPairs(); out.thr2 = { cols: LFCVIOL.cols.map((c) => [c.up, c.dn]), pairs: ALLPAIRS.rows.filter((x) => x.A === "LP" || x.B === "LP").map((x) => [x.up, x.dn]), shapes: el("p_lfcviol").layout.shapes.map((s) => s.y0) };
    return out;
  });
  expect(r.before).toBe("none"); expect(r.after).toBe("flex");
  expect(r.all.cols.map((c) => [c.lab, c.up, c.dn])).toEqual(r.all.pairs);           // the numbers of the all-pairs table
  expect(r.all.cols.map((c) => c.lab)).toEqual(["LP vs Basal", "ML vs Basal", "ML vs LP"]); expect(r.all.ticks).toEqual(["LP vs Basal", "ML vs Basal", "ML vs LP"]);
  // points first (SVG, so that they lie behind), then one violin of the genes called up and one of the genes called down per contrast
  expect(r.all.types).toEqual(["scatter", "scatter", "scatter", "violin", "violin", "violin", "violin", "violin", "violin"]);
  expect(r.all.nViolin).toEqual(r.all.cols.flatMap((c) => [c.up, c.dn])); expect(r.all.vSign).toEqual([1, -1, 1, -1, 1, -1]); expect(r.all.vOutside).toBe(true);
  expect(r.all.vCols).toEqual(["#c8553d", "#3f7cac", "#c8553d", "#3f7cac", "#c8553d", "#3f7cac"]); expect(new Set(r.all.ptCols).size).toBe(1);
  expect(r.all.nPts).toEqual(r.all.cols.map((c) => c.shown)); for (const c of r.all.cols) { expect(c.shown).toBeGreaterThan(1000); expect(c.shown).toBeLessThan(1400); expect(c.n).toBe(16624); }   // a sample of about 1,200 of the tested genes
  expect(r.all.ann).toEqual(r.all.cols.flatMap((c) => [c.up.toLocaleString("en-US"), c.dn.toLocaleString("en-US")]));
  expect(r.all.shapes).toEqual([0, 1, -1]); expect(r.all.genes.every((g) => typeof g === "string" && g.length > 0)).toBe(true);
  expect(r.all.cap).toMatch(/^Log₂ fold change of the genes called in each contrast\. Violins: genes called up \(red\) and down \(blue\) \(FDR ≤ 0\.05, \|log₂FC\| ≥ 1, limma-trend moderated t; Benjamini–Hochberg correction within each contrast\), with area proportional to the number of genes.*Grey points: a random sample of the genes tested in each contrast\.$/);
  expect(r.all.note).toMatch(/Each contrast is tested on its own, and FDR is controlled within each contrast\./);
  expect(r.ref.labs).toEqual(["Basal vs LP", "ML vs LP"]); expect(r.ref.cap).toMatch(/\(each group compared with LP\)/);
  expect(r.thr2.cols).toEqual(r.thr2.pairs.map(([u, d], i) => (i === 0 ? [d, u] : [u, d])));   // Basal vs LP is the reverse of LP vs Basal
  expect(r.thr2.shapes).toEqual([0, 2, -2]);
  expect(errors).toEqual([]);
});
