// benchsiDE CI: the built-in example data and the guided tour.
const { test, expect } = require("@playwright/test");
const path = require("path");
const fs = require("fs");

const ROOT = path.resolve(__dirname, "..");
const PAGE = "file://" + path.join(ROOT, "index.html");
const read = (p) => fs.readFileSync(path.join(ROOT, p), "utf8");

test("Load example data: the embedded copy is the demo dataset and gives the numbers of Tutorial A", async ({ page }) => {
  test.setTimeout(180000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  await page.goto(PAGE);
  const requests = []; page.on("request", (r) => { if (!/^(data|blob|file):/.test(r.url())) requests.push(r.url()); });   // after the page has loaded: the example needs no request
  // the copy in the page is the repository's demo, character for character (scripts/embed_demo.py)
  const emb = await page.evaluate(() => [exampleText("exdata_counts"), exampleText("exdata_design"), exampleAvailable(), getComputedStyle(el("excard")).display, getComputedStyle(el("tourbtn")).display !== "none"]);
  expect(emb[0].trimEnd()).toBe(read("demo/GSE63310_counts.tsv").trimEnd()); expect(emb[1].trimEnd()).toBe(read("demo/GSE63310_design.tsv").trimEnd());
  expect(emb.slice(2)).toEqual([true, "block", true]);
  await page.click("#exloadbtn");
  await page.waitForFunction(() => typeof nG !== "undefined" && nG > 0 && !PROGBUSY && el("pane-upload").style.display === "none", null, { timeout: 120000 });
  const r = await page.evaluate(() => { const o = { nG, nS, groups: GROUPS.slice(), ex: EXAMPLE_ON, species: el("species").value, tab: curTab, method: deMethod, tour: TOUR.on, cd82: nameToIdx["cd82"] !== undefined, counts: HASCOUNTS };
    el("selA").value = "Basal"; el("selB").value = "LP"; deKey = ""; const d = computeDE(); let u = 0, dn = 0; for (let g = 0; g < nG; g++) if (d.q[g] <= 0.05 && Math.abs(d.lfc[g]) >= 1) { if (d.lfc[g] > 0) u++; else dn++; } o.de = [u, dn]; return o; });
  expect(r).toEqual({ nG: 16624, nS: 9, groups: ["Basal", "LP", "ML"], ex: true, species: "mouse", tab: "overview", method: "mod", tour: false, cd82: true, counts: true, de: [2763, 3305] });
  // any other load is not the example
  expect(await page.evaluate(([m, d]) => { loadFromText(m, d); return EXAMPLE_ON; }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")])).toBe(false);
  expect(requests).toEqual([]); expect(errors).toEqual([]);
});

test("Guided tour: every stop finds its part of the page, explains it, and leaves the analysis settings alone", async ({ page }) => {
  test.setTimeout(300000);
  const errors = []; page.on("pageerror", (e) => errors.push(String(e)));
  await page.setViewportSize({ width: 1360, height: 860 });
  await page.goto(PAGE);
  await page.click("#extourbtn");                                   // loads the example, then starts
  await page.waitForFunction(() => TOUR.on && el("tourcard").style.display === "block", null, { timeout: 120000 });
  const state = () => page.evaluate(() => ({ A: el("selA").value, B: el("selB").value, fdr: el("selFDR").value, thr: el("fcthr").value, method: deMethod, treat: DETREAT, fit: DEFIT, inc: included.slice(), groups: GROUPS.slice(), nG }));
  const before = await state();
  const n = await page.evaluate(() => TOUR.steps.length); expect(n).toBe(21);
  const seen = [];
  for (let i = 0; i < n; i++) {
    await page.waitForFunction((k) => TOUR.i === k && !PROGBUSY && !!el("tourcard").querySelector("h4"), i, { timeout: 120000 }); await page.waitForTimeout(350);
    const s = await page.evaluate(() => { const st = TOUR.steps[TOUR.i], c = el("tourcard").getBoundingClientRect(), sp = el("tourspot").getBoundingClientRect(), tg = tourTarget(), tr = tg ? tg.getBoundingClientRect() : null;
      return { title: st.title, sec: st.sec, wantTab: st.tab || null, tab: curTab, hasTarget: !!st.target, missing: TOUR.missing, labels: [...el("tourcard").querySelectorAll(".tlab")].map((x) => x.textContent), head: el("tourcard").querySelector(".tstep").textContent,
        text: el("tourcard").textContent, inView: c.top >= 0 && c.left >= 0 && c.bottom <= innerHeight + 1 && c.right <= innerWidth + 1, spotOn: getComputedStyle(el("tourspot")).display === "block",
        targetOnScreen: tr ? tr.bottom > 60 && tr.top < innerHeight - 20 : null, spotAtTarget: tr ? Math.abs(sp.left - Math.max(4, tr.left - 6)) < 3 && Math.abs(sp.top - Math.max(4, tr.top - 6)) < 3 : null,
        covered: tr ? Math.max(0, Math.min(c.right, tr.right) - Math.max(c.left, tr.left)) * Math.max(0, Math.min(c.bottom, tr.bottom) - Math.max(c.top, tr.top)) / (tr.width * tr.height) : 0 }; });
    seen.push(s);
    expect(s.labels.slice(0, 3), s.title).toEqual(["What it shows", "Why it matters", "How to read it"]);
    expect(s.head, s.title).toBe(s.sec + " · " + (i + 1) + " of " + n);
    expect(s.inView, s.title + ": card inside the window").toBe(true); expect(s.spotOn).toBe(true);
    if (s.wantTab) expect(s.tab, s.title).toBe(s.wantTab);
    if (s.hasTarget) { expect(s.missing, s.title + ": target found").toBe(false); expect(s.targetOnScreen, s.title + ": target on screen").toBe(true); expect(s.spotAtTarget, s.title + ": highlight on the target").toBe(true); expect(s.covered, s.title + ": card does not hide the target").toBeLessThan(0.3); }
    await page.click('#tourcard [data-t="next"]');
  }
  expect(seen.map((s) => s.title)).toEqual(["A guided tour of benchsiDE", "The tabs", "What was done to the data", "Samples and groups", "Library size", "Principal component analysis", "Sample-to-sample correlation",
    "Choose the comparison", "Volcano plot", "The note under the plot", "p-value histogram", "Significant genes", "More than two groups", "Gene Explorer", "Heatmap", "Gene-set library", "Three ways to test gene sets",
    "Patterns across groups", "Compare datasets", "Figures, reports and sessions", "Your own data"]);
  // the example lines are read from the page: the volcano stop quotes the numbers of the pills
  const pills = await page.evaluate(() => { switchTab("de"); return el("decounts").textContent; });
  const volc = seen.find((s) => s.title === "Volcano plot").text, m = volc.match(/In the example\. ([\d,]+) genes are up and ([\d,]+) down in (\w+) relative to (\w+)\./);
  expect(m).not.toBeNull(); expect(pills).toContain(m[1] + " up in " + m[3]); expect(pills).toContain(m[2] + " down");
  expect(seen.find((s) => s.title === "Library size").text).toMatch(/In the example\. The 9 samples range from 20 to 76 million counts, a 3\.8-fold spread\./);
  expect(seen.find((s) => s.title === "p-value histogram").text).toMatch(/The tour opened this panel/);
  expect(seen.find((s) => s.title === "Gene-set library").text).toMatch(/The tour loaded the Hallmark library/);
  expect(seen.find((s) => s.title === "Gene Explorer").text).toMatch(/The tour opened the gene with the smallest p-value/);
  // Finish closes it; nothing of the analysis was changed
  expect(await page.evaluate(() => [TOUR.on, el("tourcard").style.display, el("tourspot").style.display])).toEqual([false, "none", "none"]);
  expect(await state()).toEqual(before);
  // the header button opens the tour at the tab on screen; keys move and close it
  await page.evaluate(() => switchTab("heat")); await page.click("#tourbtn");
  await page.waitForFunction(() => TOUR.on && !!el("tourcard").querySelector("h4") && TOUR.steps[TOUR.i].title === "Heatmap");
  const i0 = await page.evaluate(() => TOUR.i);
  await page.keyboard.press("ArrowRight"); await page.waitForFunction((k) => TOUR.i === k + 1 && !PROGBUSY, i0);
  await page.keyboard.press("ArrowLeft"); await page.waitForFunction((k) => TOUR.i === k && !PROGBUSY, i0);
  await page.locator('#tourcard .tdots i').nth(4).click(); await page.waitForFunction(() => TOUR.steps[TOUR.i].title === "Library size" && curTab === "overview" && !PROGBUSY);
  await page.keyboard.press("Escape"); expect(await page.evaluate(() => TOUR.on)).toBe(false);
  // with two groups the stops for three or more groups are left out, and without the example there are no example lines
  const two = await page.evaluate(async ([m, d]) => { const keep = d.trim().split("\n").filter((l, i) => i === 0 || !/\tML$/.test(l)); const ids = keep.slice(1).map((l) => l.split("\t")[0]);
    const rows = m.trim().split("\n").map((l) => l.split("\t")), cols = rows[0].map((h, j) => j === 0 || ids.includes(h)); const m2 = rows.map((r) => r.filter((_, j) => cols[j]).join("\t")).join("\n");
    loadFromText(m2, keep.join("\n")); GROUPTYPE = "auto"; analyzeNow(); tourEnsureDom(); const S = tourSteps(); await tourStart(null);
    const o = { groups: GROUPS.slice(), n: S.length, titles: S.map((s) => s.title), ex: EXAMPLE_ON, exLine: /In the example/.test(el("tourcard").textContent), on: TOUR.on }; tourEnd(); return o; }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  expect(two.groups).toEqual(["Basal", "LP"]); expect(two.n).toBe(19); expect(two.titles).not.toContain("More than two groups"); expect(two.titles).not.toContain("Patterns across groups");
  expect(two.ex).toBe(false); expect(two.exLine).toBe(false); expect(two.on).toBe(true);
  expect(errors).toEqual([]);
});
