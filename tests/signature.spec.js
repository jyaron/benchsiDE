// benchsiDE CI: one test for every dataset in comparisons between datasets and the meta-analysis; signature replication between species: the signature of the called genes without a one-to-one ortholog,
// and two signatures kept on one forest plot. The comparison datasets are made in the test from the demo counts (mouse),
// with the gene symbols written as human symbols and the counts rescaled, so that no file beyond the demo is needed.
const { test, expect } = require("@playwright/test");
const path = require("path");
const fs = require("fs");

const ROOT = path.resolve(__dirname, "..");
const PAGE = "file://" + path.join(ROOT, "index.html");
const read = (p) => fs.readFileSync(path.join(ROOT, p), "utf8");

test("Signature replication: genes without a one-to-one ortholog as a signature; two signatures on one forest", async ({ page }) => {
  test.setTimeout(300000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => { el("species").value = "mouse"; useBuiltinAnno(); loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow(); },
    [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.waitForFunction(() => typeof nG !== "undefined" && nG > 0 && document.querySelector("#p_pca .main-svg"), null, { timeout: 120000 });
  const setup = await page.evaluate(([des]) => {
    el("selA").value = "Basal"; el("selB").value = "LP"; el("selFDR").value = "0.05"; el("fcthr").value = "1"; deMethod = "mod"; DEMETHOD_SET = true; deKey = ""; computeDE();
    // no comparison dataset of another species: the option is not offered
    buildSigSelector(); const before = [...el("sigsel").options].map((o) => o.value);
    const ids = S.map((s) => s.id), dl = des.split("\n");
    for (const [k, f] of [[1, 1.7], [2, 0.6]]) {
      const names = ids.map((x) => "c" + k + "_" + x);
      const txt = ["gene"].concat(names).join("\t") + "\n" + GENES.map((nm, g) => [nm.split(" (")[0].toUpperCase()].concat(ids.map((_, j) => Math.round(CNT[g][j] * f * (1 + 0.07 * ((j * k) % 4))) + ((g + j * k) % 3))).join("\t")).join("\n") + "\n";
      const dtxt = dl.map((l, i) => { const c = l.split("\t"); if (i === 0) return c.map((x, q) => (q === 0 ? x : x)).join("\t"); const q = ids.indexOf(c[0]); if (q >= 0) c[0] = names[q]; return c.join("\t"); }).join("\n");
      el("cmpspecies").value = "human"; CMPB_TXT = txt; CMPB_DES = dtxt; CMPB_NAME = "human_like_" + k; onAddDataset();
      const d = DSETS[DSETS.length - 1]; d.selA = "Basal"; d.selB = "LP"; d.resKey = "";
    }
    refreshCmpUI(); buildSigSelector();
    const NF = sigNoOrthFam(), OM = orthoMap("mouse", "human"), FI = sigFamIndex("m", "h");
    el("sigsel").value = "de_up_x"; const gx = sigGenes(); el("sigsel").value = "de_up"; const gu = sigGenes();
    return { before, after: [...el("sigsel").options].map((o) => [o.value, o.textContent]), n: DSETS.length, sp: DSETS.map((d) => d.species), dup: DSETS.map((d) => !!d.dupOf), sps: NF && NF.sps,
      nx: gx.length, nu: gu.length, subset: gx.every((g) => gu.includes(g)),
      rule: gx.every((g) => { const k = GENES[g].split(" (")[0].toLowerCase(); return OM[k] === undefined && FI[k] !== undefined; }),
      complete: gu.filter((g) => { const k = GENES[g].split(" (")[0].toLowerCase(); return OM[k] === undefined && FI[k] !== undefined; }).length };
  }, [read("demo/GSE63310_design.tsv")]);
  expect(setup.before).not.toContain("de_up_x"); expect(setup.n).toBe(2); expect(setup.sp).toEqual(["human", "human"]); expect(setup.dup).toEqual([false, false]); expect(setup.sps).toEqual(["human"]);
  const opt = Object.fromEntries(setup.after);
  expect(opt.de_up_x).toBe(`A: up-regulated DE genes without a one-to-one human ortholog, in a homology family (n=${setup.nx})`);
  expect(opt.de_dn_x).toMatch(/^A: down-regulated DE genes without a one-to-one human ortholog, in a homology family \(n=\d+\)$/);
  expect(setup.nx).toBeGreaterThanOrEqual(3); expect(setup.nx).toBeLessThan(setup.nu); expect(setup.subset).toBe(true); expect(setup.rule).toBe(true); expect(setup.complete).toBe(setup.nx);

  const run = (v, keep, fam) => page.evaluate(([v, keep, fam]) => {
    switchTab("compare"); el("sigsel").value = v; el("sigkeep").checked = keep; el("sigfam").checked = fam; runSigTransfer();
    const g = el("p_sigforest"), R = SIGRES;
    return { label: R.label, expect: R.spec.expect, n: R.spec.genes.length, rows: R.rows.map((r) => ({ g: r.g, orth: r.M.nOrth, famGenes: r.M.nFamGenes, fams: r.M.nFamUnits, verdict: r.verdict })), pooled: R.pooled ? R.pooled.mu : null, shown: g.style.display !== "none",
      blocks: g.layout.meta.sigBlocks, ticks: g.layout.yaxis.ticktext.map((t) => t.replace(/<[^>]+>/g, " ").replace(/\s+/g, " ").trim()), diamonds: g.layout.shapes.filter((s) => s.type === "path").length, lines: g.layout.shapes.filter((s) => s.type === "line").length,
      points: g.data.reduce((a, t) => a + t.x.length, 0), ys: g.data.flatMap((t) => t.y), prism: g.layout.meta.prismRows, note: el("sigforestnote").textContent, kept: SIGKEPT.length, drawnTicks: g.querySelectorAll(".ytick text").length };
  }, [v, keep, fam]);

  // 1. all up-regulated genes, as before: one signature, one block, no signature column
  const a = await run("de_up", false, true);
  expect(a.shown).toBe(true); expect(a.blocks.length).toBe(1); expect(a.diamonds).toBe(1); expect(a.lines).toBe(0); expect(a.points).toBe(3); expect(a.prism[0]).toEqual(["dataset", "Hedges g", "CI low", "CI high", "empirical p", "verdict"]);
  expect(a.rows.every((r) => r.orth > 0 && r.fams > 0 && r.g > 0)).toBe(true); expect(a.kept).toBe(0); expect(a.note).not.toMatch(/signatures are shown/);
  // 2. the genes without a one-to-one ortholog, kept beside the first: every unit is a homology family
  const b = await run("de_up_x", true, true);
  expect(b.label).toBe(opt.de_up_x); expect(b.expect).toBe(1); expect(b.n).toBe(setup.nx);
  expect(b.rows.every((r) => r.orth === 0 && r.fams >= 3 && r.famGenes <= setup.nx)).toBe(true);
  expect(b.blocks).toEqual([a.label, b.label]); expect(b.kept).toBe(1); expect(b.diamonds).toBe(2); expect(b.lines).toBe(1); expect(b.points).toBe(6);
  expect(new Set(b.ys).size).toBe(6);                                    // no two rows share a line
  expect(b.ticks.length).toBe(2 + 6 + 2); expect(b.drawnTicks).toBe(10);  // two names, six datasets, two pooled rows
  expect(b.ticks[0]).toBe(a.label.replace(/\s+/g, " ")); expect(b.ticks.filter((t) => /^pooled \(2 datasets\)$/.test(t)).length).toBe(2);
  expect(b.prism[0][0]).toBe("signature"); expect(b.prism.length).toBe(1 + 4 + 4); expect(b.prism[1][0]).toBe(a.label); expect(b.prism[5][0]).toBe(b.label);
  expect(Math.abs(b.prism.find((r) => r[0] === a.label && r[1] === "pooled")[2] - a.pooled)).toBeLessThan(1e-12);   // the kept block carries the earlier numbers
  expect(b.note).toMatch(/2 signatures are shown, each with its own datasets and pooled estimate/);
  // 3. without homology families nothing of this signature can be transferred
  const c = await page.evaluate(() => { el("sigsel").value = "de_up_x"; el("sigfam").checked = false; runSigTransfer(); return { rows: SIGRES.rows.length, info: el("siginfo").textContent }; });
  expect(c.rows).toBe(0); expect(c.info).toMatch(/Signature matched in no comparison dataset|fewer than 3 signature genes or families matched/);
  // 4. a changed comparison drops the kept result; unticking returns to one signature
  const d = await page.evaluate(() => { el("sigfam").checked = true; el("sigsel").value = "de_up"; runSigTransfer(); el("fcthr").value = "2"; deKey = ""; computeDE(); buildSigSelector(); el("sigsel").value = "de_up_x"; el("sigkeep").checked = true; runSigTransfer();
    const two = el("p_sigforest").layout.meta.sigBlocks.length; el("fcthr").value = "1"; deKey = ""; computeDE(); buildSigSelector(); el("sigsel").value = "de_up"; runSigTransfer(); el("sigsel").value = "de_up_x"; runSigTransfer(); const kept = el("p_sigforest").layout.meta.sigBlocks.length;
    el("sigkeep").checked = false; el("sigkeep").dispatchEvent(new Event("change")); return { two, kept, one: el("p_sigforest").layout.meta.sigBlocks.length, left: SIGKEPT.length }; });
  expect(d.two).toBe(1); expect(d.kept).toBe(2); expect(d.one).toBe(1); expect(d.left).toBe(0);
  expect(errors).toEqual([]);
});

test("Comparisons between datasets and the meta-analysis fit the session by the moderated t whichever test is selected", async ({ page }) => {
  test.setTimeout(300000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => { el("species").value = "mouse"; useBuiltinAnno(); loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow(); }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.waitForFunction(() => typeof nG !== "undefined" && nG > 0 && document.querySelector("#p_pca .main-svg"), null, { timeout: 120000 });
  const r = await page.evaluate(([des]) => {
    el("selA").value = "Basal"; el("selB").value = "LP"; el("selFDR").value = "0.05"; el("fcthr").value = "1";
    const ids = S.map((s) => s.id), dl = des.split("\n");
    for (const [k, f] of [[1, 1.7], [2, 0.6]]) {
      const names = ids.map((x) => "c" + k + "_" + x);
      const txt = ["gene"].concat(names).join("\t") + "\n" + GENES.map((nm, g) => [nm.split(" (")[0]].concat(ids.map((_, j) => Math.round(CNT[g][j] * f * (1 + 0.07 * ((j * k) % 4))) + ((g + j * k) % 3))).join("\t")).join("\n") + "\n";
      const dtxt = dl.map((l) => { const c = l.split("\t"); const q = ids.indexOf(c[0]); if (q >= 0) c[0] = names[q]; return c.join("\t"); }).join("\n");
      el("cmpspecies").value = "same"; CMPB_TXT = txt; CMPB_DES = dtxt; CMPB_NAME = "copy_" + k; onAddDataset(); const d = DSETS[DSETS.length - 1]; d.selA = "Basal"; d.selB = "LP"; d.resKey = "";
    }
    refreshCmpUI(); switchTab("compare");
    const meta = () => { document.querySelectorAll("#metads input.metaon").forEach((c) => { c.checked = true; }); el("metamethod").value = "REML"; el("metahk").value = "hk"; el("metamink").value = "3"; runMeta();
      return { n: META.rows.length, sig: META.sig.map((x) => x.g).join(","), mu: META.rows.slice(0, 50).map((x) => x.mu), info: el("metainfo").textContent }; };
    const out = {};
    deMethod = "mod"; DEMETHOD_SET = true; deKey = ""; const mod = computeDE(); out.modP = Array.from(mod.ebP || mod.p).slice(0, 200); out.note0 = xdsTestNote(); out.metaMod = meta();
    for (const m of ["deseq2", "voom", "welch"]) {
      deMethod = m; deKey = ""; const sel = computeDE(); const selP = Array.from(sel.ebP || sel.p).slice(0, 200);
      const s0 = dsResult(0);
      out[m] = { sessP: Array.from(s0.p).slice(0, 200), selP, after: [deMethod, deCache === sel, computeDE() === sel], note: xdsTestNote(), meta: meta() };
      el("xds").value = "0"; el("yds").value = "1"; runCompare(); out[m].cmp = el("cmpconc").textContent.slice(0, 400);
    }
    return out;
  }, [read("demo/GSE63310_design.tsv")]);
  expect(r.note0).toBe(""); expect(r.metaMod.info).not.toMatch(/is fitted here by the moderated t/); expect(r.metaMod.n).toBeGreaterThan(10000);
  for (const [m, name] of [["deseq2", "DESeq2"], ["voom", "voom"], ["welch", "Welch t"]]) {
    const o = r[m];
    expect(o.sessP).toEqual(r.modP);                       // the session's p-values in the comparison are those of the moderated t
    expect(o.selP).not.toEqual(r.modP);                    // and not those of the selected test
    expect(o.after).toEqual([m, true, true]);              // the selected test and its result are left as they were
    expect(o.meta.sig).toBe(r.metaMod.sig); expect(o.meta.mu).toEqual(r.metaMod.mu); expect(o.meta.n).toBe(r.metaMod.n);
    const note = `Every dataset, the session included, is fitted here by the moderated t (limma-trend), with the session's groups, samples and covariates as selected; the test selected in the Differential Expression tab (${name}) is not used for comparisons between datasets or for the meta-analysis.`;
    expect(o.note).toBe(note); expect(o.meta.info).toContain(note); expect(o.cmp).toContain(note);
  }
  expect(errors).toEqual([]);
});
