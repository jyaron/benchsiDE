// Autopilot: one declared comparison, questions ticked by the investigator, quality-control flags that must be
// acknowledged, recorded choices, and one figure per question, saved as a PowerPoint file with separate panels and as
// an archive. The figures are plots of the tabs: the test checks that the numbers behind them are those of the
// contrast engine, that sizes on the page are as declared, and that the session is left as it was.
const { test, expect } = require("@playwright/test");
const path = require("path");
const PAGE = "file://" + path.resolve(__dirname, "..", "index.html");

// counts for three groups of three samples whose gene names are those of the built-in mouse Hallmark library: the
// genes of two sets go up in "treated" and those of a third go down, so every question has something to show
const makeData = () => {
  const H = decodeBuiltin("hallmark_mm").sets, all = [...new Set([].concat(...H.map((s) => s.genes)))], up = new Set(H[0].genes.concat(H[1].genes)), dn = new Set(H[2].genes.filter((g) => !up.has(g)));
  let seed = 5; const rnd = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648; }, gauss = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(6.283185307 * rnd());
  const groups = ["control", "treated", "recovered"], hd = ["gene"], des = ["sample\tgroup"]; groups.forEach((g) => { for (let r = 1; r <= 3; r++) { hd.push(`${g}_${r}`); des.push(`${g}_${r}\t${g}`); } });
  const out = [hd.join("\t")];
  all.forEach((gn) => { const base = 20 * Math.pow(2, 5 * rnd()), eff = up.has(gn) ? 1.5 + rnd() : dn.has(gn) ? -(1.5 + rnd()) : 0, c = [gn];
    groups.forEach((g, a) => { for (let r = 0; r < 3; r++) c.push(Math.max(0, Math.round(base * Math.pow(2, (a === 1 ? eff : a === 2 ? eff * 0.4 : 0) + 0.3 * gauss())))); }); out.push(c.join("\t")); });
  document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe"; loadFromText(out.join("\n"), des.join("\n")); GROUPTYPE = "auto"; analyzeNow();
};

test("autopilot: declare, acknowledge, choose, figures, PowerPoint and archive", async ({ page }) => {
  test.setTimeout(240000);
  await page.setViewportSize({ width: 1400, height: 950 });
  await page.goto(PAGE);
  await page.evaluate(makeData);
  await page.waitForFunction(() => typeof nG !== "undefined" && nG > 0 && document.querySelector("#p_pca .main-svg"), null, { timeout: 60000 });
  const requests = []; page.on("request", (r) => { if (!/^(data|blob|file):/.test(r.url())) requests.push(r.url()); });
  await page.evaluate(() => { deMethod = "deseq2"; DEMETHOD_SET = true; deKey = ""; document.querySelectorAll("#demethod button").forEach((x) => x.classList.toggle("on", x.dataset.m === deMethod)); syncTreatUI(); });   // the declared test of this run is DESeq2 (datasets start with the moderated t)
  const before = await page.evaluate(() => ({ tab: curTab, dePlot, exp: el("expsize").value, cfg: JSON.stringify(EXPCFG), method: deMethod, inc: included.join(""), heat: [el("heatsrc").value, el("heatN").value, el("heatord").value, el("heatK").value], disco: DISCO === null || DISCO === undefined, pw: el("pwsel").value }));
  // 1. declare
  await page.click("#apbtn");
  const decl = await page.evaluate(() => ({ shown: el("apdlg").style.display, qs: [...document.querySelectorAll("#apqs input")].map((c) => [c.dataset.q, c.disabled, c.checked]), lib: el("aplib").value, test: /DESeq2/.test(el("apbody").textContent),
    libs: [...el("aplib").options].map((o) => o.value).filter((v) => v !== "cur"), menu: [...el("builtinsel").options].map((o) => o.value).filter((v) => v.endsWith("_" + APSP[el("species").value])) }));
  // the gene-set libraries are listed as in the Built-in library menu of the Enrichment tab
  expect(decl.libs.length).toBeGreaterThanOrEqual(1); expect(decl.libs).toEqual(decl.menu);
  expect(decl.shown).toBe("flex"); expect(decl.test).toBe(true); expect(decl.lib).toBe("hallmark_mm");
  expect(decl.qs.map((q) => q[0])).toEqual(["changes", "processes", "genes", "course", "replicate", "modules", "hubs", "fit", "robust"]);
  expect(await page.evaluate(() => document.querySelector('#apqs input[data-q="modules"]').closest("label").textContent)).toMatch(/Do gene families move together\?/);
  expect(decl.qs.find((q) => q[0] === "replicate").slice(1)).toEqual([true, false]);   // no comparison dataset: not offered
  expect(decl.qs.find((q) => q[0] === "hubs").slice(1)).toEqual([false, false]);       // screening: offered, not ticked
  await page.selectOption("#apB", "treated"); await page.selectOption("#apA", "control");
  // the heatmap's rows: k-means is offered, and k only with it
  expect(await page.evaluate(() => [el("apheatord").value, el("apheatkwrap").style.display, el("apheatn").value])).toEqual(["hier", "none", "50"]);
  await page.selectOption("#apheatord", "kmeans"); await page.selectOption("#apheatk", "3");
  expect(await page.evaluate(() => el("apheatkwrap").style.display)).toBe("");
  await page.click("#apnext");
  await page.waitForFunction(() => AP && (AP.step === "qc" || AP.fatal), null, { timeout: 120000 });
  // 2. the flags must be acknowledged
  const qc = await page.evaluate(() => {
    const D = AP.decl, R = AP.res, o = { fatal: AP.fatal || "", flags: AP.flags.slice(), blocked: el("apnext").disabled, listed: document.querySelectorAll("#apbody .apflags li").length };
    // the calls are those of the Differential Expression engine at the declared thresholds
    const r = runContrast("control", "treated"); let up = 0, dn = 0; for (let g = 0; g < nG; g++) if (r.q[g] <= 0.05 && Math.abs(r.lfc[g]) >= 1) { if (r.lfc[g] > 0) up++; else dn++; }
    o.calls = [R.called.up.size === up, R.called.dn.size === dn, up > 50, dn > 10]; o.sel = [el("selA").value, el("selB").value, el("selFDR").value, el("fcthr").value];
    // robustness: the moderated t and one left-out sample, computed again here
    const base = new Set([...R.called.up, ...R.called.dn]), cnt = (rr) => { let n = 0, sh = 0; for (let g = 0; g < nG; g++) if (rr.q[g] <= 0.05 && Math.abs(rr.lfc[g]) >= 1) { n++; if (base.has(g)) sh++; } return [n, sh]; };
    const m0 = deMethod; deMethod = "mod"; const a = cnt(runContrast("control", "treated")); deMethod = m0; deKey = "";
    const alt = R.robust.alt.find((x) => /moderated t/.test(x.label)); o.alt = [alt.n, alt.shared]; o.altWant = a;
    o.loo = R.robust.loo.map((x) => x.skip ? "skip" : "ok"); o.method = deMethod; o.inc = included.join("");
    return o;
  });
  expect(qc.fatal).toBe(""); expect(qc.calls).toEqual([true, true, true, true]); expect(qc.sel).toEqual(["control", "treated", "0.05", "1"]);
  expect(qc.flags.some((f) => /3 samples in the smaller group/.test(f))).toBe(true); expect(qc.listed).toBe(qc.flags.length); expect(qc.blocked).toBe(true);
  expect(qc.alt).toEqual(qc.altWant); expect(qc.loo).toEqual(["ok", "ok", "ok", "ok", "ok", "ok"]); expect(qc.method).toBe(before.method); expect(qc.inc).toBe(before.inc);
  expect(await page.evaluate(() => { el("apnext").click(); return AP.step; })).toBe("qc");   // not before the flags are acknowledged
  await page.check("#apack"); expect(await page.evaluate(() => el("apnext").disabled)).toBe(false);
  await page.click("#apnext");
  // 3. choices: one gene set unticked, the genes changed; both are recorded as the investigator's
  const ch = await page.evaluate(() => {
    const C = AP.choice, o = { step: AP.step, up: C.oraUp.sel.length, nsig: C.oraUp.nsig, genes: C.genes.length, lists: document.querySelectorAll("#apbody .aplist").length };
    const first = document.querySelector('#apbody .aplist[data-k="oraUp"] input:checked'); o.dropped = AP.res.oraUp.rows[+first.dataset.i].name; first.checked = false;
    const g = geneTitle(C.genes[0]), h = geneTitle(C.genes[C.genes.length - 1]); el("apgenes").value = g + " " + h + " notAGene"; o.g = [g, h]; return o;
  });
  expect(ch.step).toBe("choose"); expect(ch.lists).toBe(3); expect(ch.up).toBeGreaterThanOrEqual(2); expect(ch.up).toBeLessThanOrEqual(8); expect(ch.genes).toBe(6);
  await page.click("#apnext");
  expect(await page.evaluate(() => [AP.step, el("apstatus").textContent])).toEqual(["choose", "Not found among the tested genes: notAGene."]);
  // the gene step: guidance, stated rules that fill the box, and a table of what each listed gene looks like
  const gs = await page.evaluate(() => {
    const o = { note: /named before the experiment/.test(el("apbody").textContent), btn: [...document.querySelectorAll("#apgrules button")].map((b) => b.dataset.r) };
    const res = AP.res.de, R = AP.res;
    document.querySelector('#apgrules button[data-r="fc"]').click();
    const want = (set) => [...set].sort((a, b) => Math.abs(res.lfc[b]) - Math.abs(res.lfc[a])).filter((g) => !apGeneNotes(g).notes.length).slice(0, 3);   // genes with a check note are passed over
    o.fc = el("apgenes").value === want(R.called.up).concat(want(R.called.dn)).map((g) => geneTitle(g)).join(" "); o.fcRule = el("apgrule").textContent;
    o.rows = document.querySelectorAll("#apgtable tr").length; o.head = document.querySelector("#apgtable tr").textContent;
    document.querySelector('#apgrules button[data-r="sets"]').click(); o.sets = parseSymbols(el("apgenes").value).length; o.setsRule = el("apgrule").textContent;
    o.setsIn = (() => { const g = apParseGenes().g, inSet = new Set(); for (const k of ["oraUp", "oraDn", "gsea"]) for (const i of AP.choice[k].sel) (R[k].rows[i].ovIdx || []).forEach((x) => inSet.add(x)); return g.every((x) => inSet.has(x)); })();
    document.querySelector('#apgrules button[data-r="sel"]').click(); o.selMsg = el("apstatus").textContent;
    document.querySelector('#apgrules button[data-r="p"]').click(); o.pRule = el("apgrule").textContent; o.back = JSON.stringify(apParseGenes().g) === JSON.stringify(AP.def.genes);
    const low = Array.from({ length: nG }, (_, g) => g).find((g) => !(res.q[g] <= 0.05 && Math.abs(res.lfc[g]) >= 1));
    el("apgenes").value = geneTitle(low) + " notAGene"; el("apgenes").dispatchEvent(new Event("input")); o.typed = el("apgrule").textContent; o.tbl = el("apgtable").textContent;
    return o; });
  expect(await page.evaluate(() => [deStatName("deseq2"), deStatName("voom"), deStatName("welch"), apCommonAffix(["run7_1_count", "run7_12_count", "run7_3_count"]).join("|"), apCommonAffix(["a1", "b1"]).join("|"), apCommonAffix(["s10", "s11"]).join("|")]))
    .toEqual(["Wald statistic", "moderated t", "Welch t", "run7_|_count", "|", "|"]);   // names are cut at a separator, never inside a word or number
  expect(gs.note).toBe(true); expect(gs.btn).toEqual(["p", "fc", "sets", "sel", "cmp"]);
  expect(gs.fc).toBe(true); expect(gs.fcRule).toMatch(/recorded as: the largest \|log₂FC\| among the called genes/); expect(gs.rows).toBe(7); expect(gs.head).toMatch(/Gene.*log₂FC.*FDR.*called.*mean count, control.*mean count, treated.*to check/);
  expect(gs.sets).toBeGreaterThanOrEqual(2); expect(gs.sets).toBeLessThanOrEqual(9); expect(gs.setsIn).toBe(true); expect(gs.setsRule).toMatch(/smallest p in each gene set shown/);
  expect(gs.selMsg).toMatch(/No gene is selected on the volcano plot/);
  expect(gs.pRule).toMatch(/recorded as: the smallest p among the called genes/); expect(gs.back).toBe(true);
  expect(gs.typed).toMatch(/named by the investigator after the results were seen/); expect(gs.tbl).toMatch(/not called at the declared thresholds/); expect(gs.tbl).toMatch(/Not found among the tested genes: notAGene/);
  await page.evaluate((g) => { el("apgenes").value = g.join(" "); }, ch.g);
  await page.click("#apnext");
  await page.waitForFunction(() => AP && AP.step === "done", null, { timeout: 180000 });
  // 4. the figures
  const fig = await page.evaluate(async () => {
    const size = (url) => new Promise((res) => { const im = new Image(); im.onload = () => res([im.naturalWidth, im.naturalHeight]); im.src = url; });
    const o = { skipped: AP.skipped.slice(), figs: [], log: apLogText(), shown: document.querySelectorAll("#apbody .apfig img").length };
    for (const f of AP.figs) { const [w, h] = await size(f.png), P = [];
      for (const p of f.panels) { const [pw, ph] = await size(p.png); P.push({ l: p.letter, ok: Math.abs(pw - p.wmm / 25.4 * 300) <= 3 && Math.abs(ph - p.hmm / 25.4 * 300) <= 3, in: p.x + p.wmm <= f.wmm + 0.01 && p.y + p.hmm <= f.hmm + 0.01, cap: (p.cap || "").length > 20 }); }
      o.figs.push({ id: f.id, label: f.label, w, h, wmm: f.wmm, hmm: f.hmm, P, cap: f.caption }); }
    return o;
  });
  // the Discovery screen makes a figure only if a module reaches FDR 0.05; otherwise it says what it found
  const mod = fig.figs.some((f) => f.id === "modules");
  if (mod) expect(fig.skipped).toEqual([]); else { expect(fig.skipped.length).toBe(2); expect(fig.skipped[0]).toMatch(/^Do gene families move together\? The Discovery screen found no module at FDR ≤ 0\.05 among the [\d,]+ gene families and curated groups tested on the 6 samples of treated and control \(\d+ at p ≤ 0\.01; about \d+ are expected by chance\)\.$/); expect(fig.log).toMatch(/SCREEN: The Discovery screen found no module/); }
  expect(fig.shown).toBe(fig.figs.length);
  expect(fig.figs.map((f) => [f.id, f.label])).toEqual([["changes", "Figure 1"], ["processes", "Figure 2"], ["genes", "Figure 3"], ["course", "Figure 4"]].concat(mod ? [["modules", "Figure 5"]] : [], [["fit", "Supplementary Figure S1"], ["robust", "Supplementary Figure S2"]]));
  for (const f of fig.figs) {
    expect(Math.abs(f.w - 174 / 25.4 * 300), f.id).toBeLessThanOrEqual(2); expect(f.wmm, f.id).toBeCloseTo(174, 1); expect(f.hmm, f.id).toBeLessThanOrEqual(240);
    expect(f.P.map((p) => p.l).join(""), f.id).toBe("abcdefghi".slice(0, f.P.length)); for (const p of f.P) expect(p, f.id + p.l).toMatchObject({ ok: true, in: true, cap: true });
    expect(f.cap.startsWith(f.label + ". "), f.id).toBe(true); expect(f.cap, f.id).toMatch(/Comparison: treated vs control \(FDR ≤ 0\.05, \|log₂FC\| ≥ 1, DESeq2\)/);
  }
  const by = Object.fromEntries(fig.figs.map((f) => [f.id, f]));
  expect(by.changes.P.length).toBe(3); expect(by.processes.P.length).toBe(4); expect(by.genes.P.length).toBe(2); expect(by.fit.P.length).toBe(4); expect(by.robust.P.length).toBe(3); expect(by.course.P.length).toBe(3);
  expect(by.processes.cap).toMatch(/genes up in treated vs control[^)]*\(Hallmark[\s\S]*chosen by the investigator/); expect(by.processes.cap).toMatch(/genes down in treated vs control[\s\S]*those with the smallest p/);
  expect(by.genes.cap).toMatch(/Genes chosen by the investigator/);
  // statistics of the declared test on the gene panels, k-means rows in the heatmap, and the Discovery figure
  expect(by.genes.cap).toMatch(/log₂FC -?\d+\.\d\d, Wald statistic -?\d+\.\d\d, p [\d.e-]+, FDR [\d.e-]+ \(treated vs control\)/); expect(by.genes.cap).toMatch(/The bracket joins control and treated and carries the log₂ fold change and the adjusted p \(FDR\) of the declared comparison/);
  expect(by.changes.cap).toMatch(/k-means/i); expect(fig.log).toMatch(/Heatmap: 50 genes, rows by k-means \(k = 3\)/);
  if (mod) { expect(by.modules.P.length).toBe(2); expect(by.modules.cap).toMatch(/Module screen \(Discovery\) on the 6 samples of treated and control/); expect(by.modules.cap).toMatch(/CAMERA competitive test/); expect(by.modules.cap).toMatch(/modules reach FDR ≤ 0\.05/); expect(by.modules.cap).toMatch(/not a confirmatory test/); } expect(by.fit.cap).toMatch(/Quality-control flags acknowledged by the investigator: .*3 samples in the smaller group/);
  // the decision log: declared, flags, acknowledgement, choices (the changes marked), figures, in that order
  const kinds = [...fig.log.matchAll(/\] ([A-Z]+):/g)].map((m) => m[1]);
  expect(kinds.filter((k) => k !== "SCREEN")).toEqual(["DECLARED", "RUN", "FLAGS", "ACKNOWLEDGED", "CHOICES", "FIGURES"]);
  expect(fig.log).toMatch(/Over-representation, up: \d+ of \d+ significant sets shown, CHANGED by the investigator/); expect(fig.log.split("Over-representation, up:")[1].split("Over-representation, down:")[0]).not.toContain(ch.dropped);
  expect(fig.log).toMatch(/Over-representation, down: \d+ of \d+ significant sets shown, the default/); expect(fig.log).toMatch(/Genes shown: .* \(CHANGED by the investigator/);
  // the PowerPoint file: a page-sized slide per figure, each panel a picture at its printed size, each letter a text box in Arial
  const pp = await page.evaluate(async () => {
    const z = await JSZip.loadAsync(await apPptxBlob()), names = Object.keys(z.files), slides = names.filter((n) => /^ppt\/slides\/slide\d+\.xml$/.test(n)).sort((a, b) => parseInt(a.match(/\d+/)[0], 10) - parseInt(b.match(/\d+/)[0], 10));
    const pres = await z.file("ppt/presentation.xml").async("string"), o = { n: slides.length, size: /<p:sldSz[^>]*cx="(\d+)"[^>]*cy="(\d+)"/.exec(pres).slice(1).map(Number), media: names.filter((n) => /^ppt\/media\/.*\.png$/.test(n)).length, s: [] };
    for (let i = 1; i < slides.length; i++) { const x = await z.file(slides[i]).async("string"), f = AP.figs[i - 1];
      const ext = [...x.matchAll(/<p:pic>[\s\S]*?<a:ext cx="(\d+)" cy="(\d+)"\/>[\s\S]*?<\/p:pic>/g)].map((m) => [+m[1], +m[2]]), txt = [...x.matchAll(/<a:t>([^<]*)<\/a:t>/g)].map((m) => m[1]);
      o.s.push({ pics: ext.length, sizeOK: ext.every((e, q) => Math.abs(e[0] - f.pptScale * f.panels[q].wmm * 36000) < 40000 && Math.abs(e[1] - f.pptScale * f.panels[q].hmm * 36000) < 40000), letters: txt.filter((t) => /^[a-i]$/.test(t)).join(""), title: txt[0], arial: (x.match(/typeface="Arial"/g) || []).length, other: /typeface="(?!Arial)[A-Za-z]/.test(x), scale: f.pptScale, n: f.panels.length });
      const nf = "ppt/notesSlides/notesSlide" + (i + 1) + ".xml"; o.s[o.s.length - 1].notes = z.file(nf) ? /Drawn with benchsiDE/.test(await z.file(nf).async("string")) : false; }
    return o;
  });
  expect(pp.n).toBe(fig.figs.length + 1); expect(pp.size).toEqual([7772400, 10058400]);
  pp.s.forEach((s, i) => { expect(s.pics, "slide " + i).toBe(s.n); expect(s.sizeOK, "slide " + i).toBe(true); expect(s.letters).toBe("abcdefghi".slice(0, s.n)); expect(s.title).toBe(fig.figs[i].label + ". " + fig.figs[i].cap.split(". ")[1].split(":")[0] + "?");
    expect(s.arial).toBeGreaterThan(s.n); expect(s.other).toBe(false); expect(s.scale).toBe(1); expect(s.notes).toBe(true); });
  // the archive, and the downloads from the dialog
  const zip = await page.evaluate(async () => Object.keys((await JSZip.loadAsync(await apZipBlob())).files).sort());
  for (const f of ["README.txt", "captions.txt", "decision_log.txt", "methods.txt", "session.json", "autopilot_treated_vs_control.pptx", "figures/Figure_1_changes.png", "panels/Figure_2_processes_a.png", "tables/Figure_1_changes_differential_expression.csv", "tables/Figure_2_processes_gsea.csv", "tables/Supplementary_Figure_S2_robust_robustness.csv", "tables/Figure_1_changes_heatmap_clusters.csv", "tables/Figure_3_genes_gene_panels.csv"].concat(mod ? ["tables/Figure_5_modules_modules.csv"] : [])) expect(zip).toContain(f);
  const [dl] = await Promise.all([page.waitForEvent("download"), page.click("#appptx")]); expect(dl.suggestedFilename()).toBe("autopilot_treated_vs_control.pptx");
  // the session is as it was, apart from the declared comparison, and nothing was requested from a server
  const after = await page.evaluate(() => ({ tab: curTab, dePlot, exp: el("expsize").value, cfg: JSON.stringify(EXPCFG), method: deMethod, inc: included.join(""), heat: [el("heatsrc").value, el("heatN").value, el("heatord").value, el("heatK").value], disco: DISCO === null || DISCO === undefined, pw: el("pwsel").value }));
  expect(after).toEqual(before); expect(requests).toEqual([]);
  // closing keeps the run; a new declaration after results were seen says so in its log
  await page.keyboard.press("Escape"); expect(await page.evaluate(() => el("apdlg").style.display)).toBe("none");
  await page.click("#apbtn"); expect(await page.evaluate(() => [AP.step, document.querySelectorAll("#apbody .apfig").length > 0])).toEqual(["done", true]);
  await page.click("#apnext");   // Start again
  await page.evaluate(() => { document.querySelectorAll("#apqs input").forEach((c) => { c.checked = c.dataset.q === "changes"; }); el("apthr").value = "0.5"; });
  await page.click("#apnext");
  await page.waitForFunction(() => AP && AP.step === "qc" && AP.decl.thr === 0.5, null, { timeout: 120000 });
  expect(await page.evaluate(() => AP.log[0].text)).toMatch(/Declared after the results of an earlier run in this session had been seen/);
});
