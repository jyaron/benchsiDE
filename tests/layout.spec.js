// benchsiDE CI: every checkbox, radio button, select and text box stays on the same line as the text that names it,
// on every tab and at three window widths (the line may wrap between controls, not inside one).
const { test, expect } = require("@playwright/test");
const path = require("path");
const fs = require("fs");
const ROOT = path.resolve(__dirname, "..");
const PAGE = "file://" + path.join(ROOT, "index.html");
const read = (p) => fs.readFileSync(path.join(ROOT, p), "utf8");

for (const width of [1400, 900, 560]) {
  test(`controls stay with their text at ${width} px`, async ({ page }) => {
    await page.setViewportSize({ width, height: 900 });
    await page.goto(PAGE);
    await page.evaluate(([m, d]) => {
      document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
      loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow();
    }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
    const bad = [];
    for (const tab of ["overview", "gene", "de", "coexp", "heat", "enrich", "compare", "patterns", "disco", "traits"]) {
      await page.evaluate((t) => switchTab(t), tab);
      await page.waitForTimeout(250);
      const b = await page.evaluate(() => {
        const out = [], vis = (e) => { const r = e.getBoundingClientRect(); return r.width > 0 && r.height > 0; };
        const textRect = (n) => { const rg = document.createRange(); rg.selectNodeContents(n); const rs = rg.getClientRects(); return rs.length ? rs[0] : null; };
        const apart = (a, b) => Math.abs((a.top + a.bottom) / 2 - (b.top + b.bottom) / 2) > Math.max(a.height, b.height) * 0.75;
        for (const c of document.querySelectorAll("input[type=checkbox],input[type=radio]")) {
          if (!vis(c)) continue;
          const lab = c.closest("label"), n = lab ? [...lab.childNodes].find((x) => x.nodeType === 3 && x.nodeValue.trim()) : (c.nextSibling && c.nextSibling.nodeType === 3 && c.nextSibling.nodeValue.trim() ? c.nextSibling : null);
          if (!n) continue; const t = textRect(n);
          if (t && apart(c.getBoundingClientRect(), t)) out.push("checkbox " + (c.id || c.className) + ": " + n.nodeValue.trim().slice(0, 40));
        }
        for (const c of document.querySelectorAll(".ctl > select, .ctl > input[type=text]")) {
          if (!vis(c)) continue; const n = [...c.parentNode.childNodes].find((x) => x.nodeType === 3 && x.nodeValue.trim());
          const t = n && textRect(n); if (t && apart(c.getBoundingClientRect(), t)) out.push("control " + (c.id || c.className) + ": " + n.nodeValue.trim().slice(0, 40));
        }
        return out;
      });
      b.forEach((x) => bad.push(tab + " / " + x));
    }
    expect(bad).toEqual([]);
  });
}

test("session groups can be reordered by dragging", async ({ page }) => {
  await page.setViewportSize({ width: 1400, height: 900 });
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => {
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
    loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow();
  }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  const before = await page.evaluate(() => GROUPS.slice());
  expect(before.length).toBeGreaterThanOrEqual(3);
  const last = before[before.length - 1], first = before[0];
  await page.locator(`#samplebar .grp[data-g="${last}"] .ghandle`).dragTo(page.locator(`#samplebar .grp[data-g="${first}"]`), { targetPosition: { x: 4, y: 8 } });
  await page.waitForTimeout(300);
  const after = await page.evaluate(() => GROUPS.slice());
  expect(after).toEqual([last].concat(before.slice(0, -1)));
  // the sample bar is redrawn in the new order, and the arrows give the same order back
  expect(await page.locator("#samplebar .grp").first().getAttribute("data-g")).toBe(last);
  await page.locator(`#samplebar .grp[data-g="${last}"] .gmove[data-d="1"]`).click();
  expect(await page.evaluate(() => GROUPS[1])).toBe(last);
});

// A print-size export lays the figure out again at a fixed size. Plotly could not solve the margins of the signature
// replication plot there (legend anchored to the container, axis with automatic margins), so the Save figure window
// reported "Something went wrong with axis scaling" at every print size.
test("signature replication plot exports at print sizes", async ({ page }) => {
  await page.setViewportSize({ width: 1400, height: 900 });
  await page.goto(PAGE);
  const out = await page.evaluate(async () => {
    switchTab("compare");
    const mk = (lab, nB, nA, g, se) => ({ d: { label: lab, species: "human" }, nB, nA, g, v: se * se, verdict: "replicates", pEmp: 0.001 });
    SIGRES = { disc: { label: "Nezhadi et al. (this session)", species: "mouse", n2: 4, n1: 4, g: 16.2, v: 16.8 },
      rows: [mk("GSE54456", 90, 81, 5.75, 0.35), mk("GSE121212", 47, 54, 2.3, 0.26), mk("GSE186063", 26, 28, 2.65, 0.37), mk("GSE83645", 20, 5, 3.4, 0.7)],
      pooled: { mu: 3.5, ciLo: 1.0, ciHi: 6.0, k: 4, pEmp: 0.01 } };
    const g = el("p_sigforest");
    for (let n = g; n && n !== document.body; n = n.parentElement) if (getComputedStyle(n).display === "none") n.style.display = "block";
    drawSigForest();
    const res = [];
    for (const [size, pt] of [["mm85", 12], ["mm85", 8], ["mm114", 8], ["mm174", 12], ["fit", 8]]) {
      el("expsize").value = size; EXPCFG.pt = pt;
      try {
        const P = printSpec(g), svg = decodeURIComponent((await Plotly.toImage(P.figure, { format: "svg", width: P.W, height: P.H })).split(",")[1]);
        const M = P.figure.layout.margin;
        res.push({ size, pt, ok: /<svg/.test(svg), plot: P.W - M.l - M.r, W: P.W });
      } catch (e) { res.push({ size, pt, err: String(e) }); }
    }
    return res;
  });
  for (const r of out) {
    expect(r.err, `${r.size} at ${r.pt} pt`).toBeUndefined();
    expect(r.ok).toBe(true);
    expect(r.plot, `${r.size} at ${r.pt} pt: plot area`).toBeGreaterThan(r.W * 0.3);
  }
});
