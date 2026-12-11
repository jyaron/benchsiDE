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

// Any figure can be drawn with its two axes exchanged (mode bar > "Swap axes"). The exchange is made before the
// margins and labels are fitted, a list keeps its reading order, and the figure returns to its design unchanged.
test("axes can be exchanged, exported at print size and restored", async ({ page }) => {
  await page.setViewportSize({ width: 1400, height: 900 });
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => {
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
    loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow();
  }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  const out = [];
  for (const [tab, ids] of [["overview", ["p_lib", "p_pca", "p_dendro", "p_scorr"]], ["de", ["p_volcano"]], ["patterns", ["p_pat"]]]) {
    await page.evaluate((t) => switchTab(t), tab);
    await page.waitForFunction((ids) => ids.every((id) => { const g = document.getElementById(id); return g && g.querySelector(".main-svg") && PLREG.get(id) && PLREG.get(id).raw; }), ids, { timeout: 30000 });
    for (const id of ids) {
      out.push(await page.evaluate(async (id) => {
        const g = document.getElementById(id), snap = () => JSON.stringify({ x: (g.data[0].x || []).slice(0, 5), y: (g.data[0].y || []).slice(0, 5), o: g.data[0].orientation, xt: g.layout.xaxis && g.layout.xaxis.title, yt: g.layout.yaxis && g.layout.yaxis.title, n: g.data.length });
        const before = snap(), d0 = g.data[0], x0 = (d0.x || []).slice(0, 5), y0 = (d0.y || []).slice(0, 5), listX = x0.some((v) => typeof v === "string");
        const r = { id, listX };
        try {
          toggleFlip(g); await new Promise((s) => setTimeout(s, 150));
          const d1 = g.data[0];
          r.flipped = isFlipped(id) && !!(g.layout.meta && g.layout.meta.flipped);
          r.swapped = JSON.stringify((d1.y || []).slice(0, 5)) === JSON.stringify(x0) && JSON.stringify((d1.x || []).slice(0, 5)) === JSON.stringify(y0);
          r.listOnY = listX ? g._fullLayout.yaxis.range[0] > g._fullLayout.yaxis.range[1] : true;   // first item at the top
          r.button = (g._context.modeBarButtonsToAdd || []).filter((b) => b === FLIP_BTN).length;
          el("expsize").value = "mm174"; EXPCFG.pt = 8;
          const P = printSpec(g); r.svg = /<svg/.test(decodeURIComponent((await Plotly.toImage(P.figure, { format: "svg", width: P.W, height: P.H })).split(",")[1]));
          r.saved = sessionState().flip.includes(id);
          toggleFlip(g); await new Promise((s) => setTimeout(s, 150));
          r.restored = !isFlipped(id) && snap() === before;
        } catch (e) { r.err = String(e); }
        return r;
      }, id));
    }
  }
  for (const r of out) {
    expect(r.err, r.id).toBeUndefined();
    expect(r, r.id).toMatchObject({ flipped: true, swapped: true, listOnY: true, button: 1, svg: true, saved: true, restored: true });
  }
  // a click on a figure with exchanged axes reaches the application as on the figure it drew
  const ev = await page.evaluate(() => unflipEvent({ points: [{ x: 3, y: "a", pointNumber: [1, 2] }] }).points[0]);
  expect(ev).toMatchObject({ x: "a", y: 3, pointNumber: [2, 1] });
});

// A dataset has one colour in every figure that colours by dataset; other datasets coming, going or moving do not
// change it, the user can set it, and it is saved with the session.
test("a dataset keeps its colour across figures", async ({ page }) => {
  await page.setViewportSize({ width: 1400, height: 900 });
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => {
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
    loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow(); switchTab("compare");
    const rows = m.split(/\r?\n/).filter(Boolean), hd = rows[0].split("\t"), drows = d.split(/\r?\n/).filter(Boolean);
    let seed = 7; const rnd = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648; };
    for (let k = 0; k < 3; k++) {
      const pre = "DS" + (k + 1) + "_", f = 0.6 + 0.5 * k;
      CMPB_TXT = [hd.map((h, i) => (i ? pre + h : h)).join("\t")].concat(rows.slice(1).map((r) => { const c = r.split("\t"); return [c[0]].concat(c.slice(1).map((v) => Math.max(0, Math.round((+v || 0) * f * (0.7 + 0.6 * rnd()))))).join("\t"); })).join("\n");
      CMPB_DES = [drows[0]].concat(drows.slice(1).map((r) => { const c = r.split("\t"); c[0] = pre + c[0]; return c.join("\t"); })).join("\n");
      CMPB_NAME = "GSE90000" + (k + 1) + "_counts"; onAddDataset();
    }
    DSETS.forEach((x) => { x.selA = "Basal"; x.selB = "ML"; x.resKey = ""; }); refreshCmpUI();
  }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.evaluate(() => document.getElementById("metarun").click());
  await page.waitForFunction(() => typeof META !== "undefined" && META && META.rows && META.rows.length > 0, null, { timeout: 60000 });
  await page.evaluate(() => document.getElementById("mfdraw").click());
  await page.waitForFunction(() => document.querySelector("#p_metaforest .main-svg"), null, { timeout: 30000 });
  const r = await page.evaluate(() => {
    const cols = () => [0, 1, 2, 3].slice(0, DSETS.length + 1).map((i) => dsColor(i));
    const forest = () => { const g = document.getElementById("p_metaforest"), o = {}; g.data.forEach((t) => { META.labels.forEach((l) => { if (String(t.name).indexOf(l) === 0) o[l] = t.marker.color; }); }); return o; };
    const out = { labels: [0, 1, 2, 3].map((i) => dsLabel(i)), c0: cols(), f0: forest(), swatches: [...document.querySelectorAll("input.dscol")].map((c) => c.value.toLowerCase()) };
    // the user sets a colour: the figure follows
    setDsColor(1, "#123456"); out.f1 = forest(); out.set = dsColor(1);
    // the second dataset is removed: the others keep their colours
    DSETS.splice(1, 1); refreshCmpUI();
    out.afterRemove = [dsColor(0), dsColor(1), dsColor(2)];
    // renaming keeps it, and it is saved with the session
    relabelDataset(1, "Renamed set"); out.renamed = dsColor(1); out.saved = sessionState().dsCol["Renamed set"];
    return out;
  });
  expect(new Set(r.c0).size).toBe(4);
  expect(r.c0[0].toLowerCase()).toBe("#0072b2");
  expect(r.swatches).toEqual(r.c0.map((c) => c.toLowerCase()));
  r.labels.forEach((l, i) => expect(r.f0[l], l).toBe(r.c0[i]));
  expect(r.afterRemove).toEqual([r.c0[0], "#123456", r.c0[3]]);
  expect(r.set).toBe("#123456");
  expect(r.f1[r.labels[1]]).toBe("#123456");
  expect(r.renamed).toBe("#123456");
  expect(r.saved).toBe("#123456");
});
