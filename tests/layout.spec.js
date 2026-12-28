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

// PowerPoint stops drawing an SVG at a path that is closed twice ("ZZ"), which Plotly writes for filled closed outlines
// such as the group hulls of the PCA plot: the figure arrived there as grid lines only.
test("exported SVG has no path closed twice", async ({ page }) => {
  await page.setViewportSize({ width: 1400, height: 900 });
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => {
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
    loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow();
  }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.waitForFunction(() => document.querySelector("#p_pca .main-svg"), null, { timeout: 30000 });
  const r = await page.evaluate(async () => {
    const dec = (u) => decodeURIComponent(u.slice(u.indexOf(",") + 1)), twice = (s) => (s.match(/\sd="[^"]*[Zz]\s*[Zz][^"]*"/g) || []).length;
    const g = el("p_pca"), fig = { data: [{ x: [0, 1, 1, 0, 0], y: [0, 0, 1, 1, 0], fill: "toself", mode: "lines", line: { shape: "spline", smoothing: 1.3 } }], layout: { width: 300, height: 200 } };
    el("expsize").value = "mm114"; EXPCFG.pt = 8; const P = printSpec(g);
    return { rawFill: twice(dec(await _pltoImage(fig, { format: "svg", width: 300, height: 200 }))), fill: twice(dec(await Plotly.toImage(fig, { format: "svg", width: 300, height: 200 }))),
      shown: twice(dec(await Plotly.toImage(g, { format: "svg", width: 700, height: 400 }))), print: twice(dec(await Plotly.toImage(P.figure, { format: "svg", width: P.W, height: P.H }))),
      text: svgTidy('<text d="x">ZZZ3</text><path d="M0,0L1,1ZZ"/>') };
  });
  expect(r.rawFill).toBeGreaterThan(0);   // Plotly still writes it: the tidy step is needed
  expect(r.fill).toBe(0); expect(r.shown).toBe(0); expect(r.print).toBe(0);
  expect(r.text).toBe('<text d="x">ZZZ3</text><path d="M0,0L1,1Z"/>');
});

// Plotly does not count the labels of points when it sets an axis range, so the name of a sample near the edge of the
// PCA plot was cut off at the edge of the plot area. The ranges are fitted to the labels at the size the figure is drawn.
test("PCA sample labels stay inside the plot", async ({ page }) => {
  await page.setViewportSize({ width: 1400, height: 900 });
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => {
    const rows = m.split(/\r?\n/), h = rows[0].split("\t"), nm = ["intact_MB_1", "intact_FB_2", "M1_3", "F1_4", "M2_5", "F2_6", "M3_7", "F3_8", "M4_9"], map = {};
    h.slice(1).forEach((x, i) => { map[x] = nm[i] || x; });
    rows[0] = h.map((x, i) => (i ? map[x] : x)).join("\t");
    const dd = d.split(/\r?\n/).map((r, i) => { if (!i) return r; const c = r.split("\t"); if (map[c[0]]) c[0] = map[c[0]]; return c.join("\t"); }).join("\n");
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
    loadFromText(rows.join("\n"), dd); GROUPTYPE = "auto"; analyzeNow();
  }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.waitForFunction(() => document.querySelector("#p_pca .main-svg"), null, { timeout: 30000 });
  const outside = (sel) => page.evaluate((sel) => { const g = document.querySelector(sel), bg = g.querySelector("rect.nsewdrag").getBoundingClientRect();
    return [...g.querySelectorAll(".textpoint text")].filter((t) => { const b = t.getBoundingClientRect(); return b.left < bg.left - 0.5 || b.right > bg.right + 0.5 || b.top < bg.top - 0.5 || b.bottom > bg.bottom + 0.5; }).map((t) => t.textContent); }, sel);
  expect(await page.evaluate(() => document.querySelectorAll("#p_pca .textpoint text").length)).toBe(9);
  expect(await outside("#p_pca")).toEqual([]);
  // at a narrower window, and at the print sizes (drawn in a scratch element at the exported size)
  await page.setViewportSize({ width: 700, height: 900 }); await page.waitForTimeout(600);
  expect(await outside("#p_pca")).toEqual([]);
  for (const size of ["mm85", "mm114"]) {
    await page.evaluate(async (size) => { el("expsize").value = size; EXPCFG.pt = 8; const P = printSpec(el("p_pca"));
      let s = document.getElementById("pca_print_probe"); if (!s) { s = document.createElement("div"); s.id = "pca_print_probe"; document.body.appendChild(s); }
      s.style.cssText = `width:${P.W}px;height:${P.H}px`; await _plreact(s, P.figure.data, P.figure.layout, { staticPlot: false }); }, size);
    expect(await outside("#pca_print_probe"), size).toEqual([]);
  }
  // zooming is still a view the user set: it is kept in the export
  const z = await page.evaluate(async () => { const g = el("p_pca"); await Plotly.relayout(g, { "xaxis.range": [-10, 10], "xaxis.autorange": false }); el("expsize").value = "mm114"; return printSpec(g).figure.layout.xaxis.range; });
  expect(z).toEqual([-10, 10]);
});

// Group Patterns: the genes that differ between groups are clustered by the shape of their profile; one panel per
// pattern, a heatmap grouped by pattern with a column of equal width per group, and a sortable table of the genes.
test("group patterns: panels, grouped heatmap and gene table", async ({ page }) => {
  await page.setViewportSize({ width: 1400, height: 900 });
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => {
    // the demo's three groups as a time course typed the way a sorted design file has it: 0, 02, 04
    const dd = d.split(/\r?\n/).map((r, i) => { const c = r.split("\t"); if (!i) { c[1] = "Day"; return c.join("\t"); } if (c.length > 1) c[1] = ({ Basal: "0", LP: "02", ML: "04" })[c[1]] || c[1]; return c.join("\t"); }).join("\n");
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
    loadFromText(m, dd); GROUPTYPE = "auto"; analyzeNow(); switchTab("patterns");
  }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.waitForFunction(() => document.querySelector("#p_pat .main-svg") && document.querySelector("#p_trajheat .main-svg"), null, { timeout: 60000 });
  const r = await page.evaluate(() => {
    const P = patState, pat = el("p_pat"), heat = el("p_trajheat"), o = {};
    o.numeric = NUMERIC; o.how = P.how; o.k = P.order.length; o.groups = P.gs.length;
    o.counts = P.order.map((c) => P.cnt[c]); o.rows = P.rows.length; o.desc = P.desc.slice();
    o.allSig = P.top.every((g) => MODF.q[g] <= 0.05);
    o.panels = pat.layout.annotations.length; o.traces = pat.data.length; o.ticks = pat.layout.xaxis.ticktext.slice();
    o.heatX = heat.data[0].x.slice(); o.heatType = heat.layout.xaxis.type; o.heatRows = heat.data[0].z.length; o.strips = heat.layout.shapes.filter((s) => s.type === "rect").length;
    o.blocks = heat.layout.shapes.filter((s) => s.type === "rect").map((s) => Math.round(s.y1 - s.y0));
    o.elbowDrawn = !!el("p_patelbow").querySelector(".main-svg"); o.enrOff = el("patenr").disabled;
    o.listed = document.querySelectorAll("#patlist tr.clickable").length;
    const fdr = () => [...document.querySelectorAll("#patlist tr.clickable")].slice(0, 20).map((t) => +t.children[6].textContent);
    o.fdrAsc = fdr().every((v, i, a) => !i || a[i - 1] <= v);
    // one pattern: by its panel
    showPatCluster(1);
    o.sel = { hdr: el("patlisthdr").textContent, pick: el("patPick").value, n: document.querySelectorAll("#patlist tr.clickable").length, enrOff: el("patenr").disabled, framed: pat.layout.shapes.length,
      onlyP2: [...document.querySelectorAll("#patlist tr.clickable")].every((t) => t.children[1].textContent === "P2") };
    // sort by range, largest first
    document.querySelector('#patlist th.patsort[data-k="range"]').click();
    const rg = [...document.querySelectorAll("#patlist tr.clickable")].slice(0, 20).map((t) => +t.children[4].textContent);
    o.rangeDesc = rg.every((v, i, a) => !i || a[i - 1] >= v);
    // change from the first group
    el("patHV").value = "lfc"; el("patHV").dispatchEvent(new Event("change"));
    o.lfcFirstCol = heat.data[0].z.every((row) => row[0] === 0); o.lfcTitle = heat.layout.title.text;
    // auto is the largest mean silhouette, as before; then a chosen k, and the plot of k on request
    el("patK").value = "auto"; el("patK").dispatchEvent(new Event("change")); o.auto = [patState.order.length, autoK(patState.profiles).k]; o.autoNote = el("patinfo").textContent;
    el("patK").value = "5"; el("patK").dispatchEvent(new Event("change")); o.k5 = patState.order.length;
    el("patkdet").open = true; el("patkdet").dispatchEvent(new Event("toggle")); o.elbowAfter = !!el("p_patelbow").querySelector(".main-svg");
    // the pattern is offered to the enrichment tab with its description
    refreshEnrSrc(); o.enrSrc = [...el("enrsrc").options].filter((x) => /^pat/.test(x.value)).map((x) => x.textContent);
    o.session = sessionState().pat;
    return o;
  });
  expect(r.numeric).toBe(true);
  expect(r.how).toBe("f"); expect(r.allSig).toBe(true); expect(r.rows).toBe(1000);
  expect(r.k).toBe(6);                                      // the default is a fixed k; "auto" is the silhouette rule
  expect(r.counts.reduce((a, b) => a + b, 0)).toBe(1000);
  expect(r.panels).toBe(r.k); expect(r.traces).toBe(2 * r.k);
  expect(r.ticks).toEqual(["0", "2", "4"]);                 // numbers, not the labels as typed
  expect(r.heatX).toEqual(["0", "2", "4"]); expect(r.heatType).toBe("category"); expect(r.heatRows).toBe(1000);
  expect(r.strips).toBe(r.k); expect(r.blocks).toEqual(r.counts);
  r.desc.forEach((d) => expect(d).toMatch(/Day \d/));
  expect(r.elbowDrawn).toBe(false); expect(r.enrOff).toBe(true); expect(r.listed).toBe(300); expect(r.fdrAsc).toBe(true);
  expect(r.sel.pick).toBe("1"); expect(r.sel.hdr).toMatch(/^Pattern P2: /); expect(r.sel.n).toBe(Math.min(300, r.counts[1])); expect(r.sel.enrOff).toBe(false); expect(r.sel.framed).toBe(1); expect(r.sel.onlyP2).toBe(true);
  expect(r.rangeDesc).toBe(true);
  expect(r.lfcFirstCol).toBe(true); expect(r.lfcTitle).toMatch(/change from Day 0/);
  expect(r.auto[0]).toBe(r.auto[1]); expect(r.autoNote).toMatch(/largest mean silhouette/);
  expect(r.k5).toBe(5); expect(r.elbowAfter).toBe(true);
  expect(r.enrSrc.length).toBe(5); r.enrSrc.forEach((t) => expect(t).toMatch(/^Pattern P\d: .+ \(\d+ genes\)$/));
  expect(r.session).toMatchObject({ K: "5", sel: "f", hv: "lfc" });
});

// Saving a plot's figure also saves a caption file; in print-size exports a colour bar is a small scale, not a third
// of the figure, and a drawing with one scale for both axes (the co-expression network) fills the figure.
test("figure exports: caption file, colour bars and network proportions at print size", async ({ page }) => {
  await page.setViewportSize({ width: 1400, height: 900 });
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => {
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
    loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow();
  }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  // the summary figure's panel d is described before the patterns have been drawn
  expect(await page.evaluate(() => (patState ? "drawn" : summaryPanelDText(false)))).toMatch(/^K-means clustering/);
  await page.evaluate(() => switchTab("coexp"));
  await page.evaluate(() => document.getElementById("hubrun").click());
  await page.waitForFunction(() => typeof HUBS !== "undefined" && HUBS, null, { timeout: 120000 });
  await page.evaluate(() => drawHubNet());
  await page.waitForFunction(() => document.querySelector("#p_hubnet .main-svg"), null, { timeout: 30000 });
  const r = await page.evaluate(async () => {
    const o = { saved: [] }, real = saveBlob; saveBlob = (b, name) => { o.saved.push(name); };
    const g = el("p_hubnet"), fpx = 8 * 96 / 72;
    // captions: every plot on screen gets one, written from the figure
    o.cap = plotCaption(g); o.capV = (() => { switchTab("de"); return plotCaption(el("p_volcano")); })(); switchTab("coexp");
    // saving without the preview window writes the figure and its caption; with the box unticked, the figure only
    el("figprevon").checked = false; el("expsize").value = "mm85"; EXPCFG.pt = 8; EXPCFG.cap = true;
    const A = document.createElement.bind(document); let clicks = 0; document.createElement = (t) => { const e = A(t); if (t === "a") e.click = () => { clicks++; }; return e; };
    await figPreviewPlot(g); await new Promise((s) => setTimeout(s, 600)); o.withCap = { clicks, saved: o.saved.slice() };
    EXPCFG.cap = false; await figPreviewPlot(g); await new Promise((s) => setTimeout(s, 600)); o.noCap = { clicks, saved: o.saved.slice() };
    document.createElement = A; saveBlob = real; EXPCFG.cap = true; el("figprevon").checked = true;
    // print layout of the network and of a heatmap
    const P = printSpec(g), M = P.figure.layout.margin, cb = P.figure.data.map((t) => t.marker && t.marker.colorbar).find(Boolean);
    o.net = { W: P.W, H: P.H, plotW: P.W - M.l - M.r, plotH: P.H - M.t - M.b, cb, svg: /<svg/.test(decodeURIComponent((await Plotly.toImage(P.figure, { format: "svg", width: P.W, height: P.H })).split(",")[1])) };
    switchTab("overview"); const S = printSpec(el("p_scorr")), sc = S.figure.data[0].colorbar; o.heat = { cb: sc, plotH: S.H - S.figure.layout.margin.t - S.figure.layout.margin.b };
    o.fpx = fpx;
    // a heatmap whose labels are numerals keeps one row per label
    const d = document.createElement("div"); d.id = "p_numlab_probe"; d.style.cssText = "width:400px;height:300px"; document.body.appendChild(d);
    await Plotly.react(d, [{ type: "heatmap", z: [[1, 2], [3, 4], [5, 6]], x: ["a", "b"], y: ["11468", "77481", "16533"] }], { margin: { l: 60, r: 10, t: 10, b: 30 } }, PL);
    o.numlab = { type: d._fullLayout.yaxis.type, ticks: d._fullLayout.yaxis._vals ? d._fullLayout.yaxis._vals.length : 0 };
    return o;
  });
  expect(r.cap).toMatch(/^Figure X\. Co-expression network/); expect(r.cap).toMatch(/Colour scale: /); expect(r.cap).toMatch(/Edges are Pearson correlations/);
  expect(r.cap).not.toMatch(/What this screen is for|scale-free/);           // notes of other parts of the card are left out
  expect(r.cap).toMatch(/Data: .*9 of 9 samples/); expect(r.cap).toMatch(/Drawn with benchsiDE/);
  expect(r.capV).toMatch(/^Figure X\. Volcano plot: ML vs Basal\. Differential expression, ML vs Basal \(FDR ≤ 0\.05, \|log₂FC\| ≥ 1, limma-trend moderated t; Benjamini–Hochberg correction\): [\d,]+ genes up and [\d,]+ down\./);   // every dataset starts with the moderated t
  expect(await page.evaluate(() => [HASCOUNTS, deMethod, document.querySelector("#demethod button.on").dataset.m])).toEqual([true, "mod", "mod"]);
  expect(r.withCap.clicks).toBe(1); expect(r.withCap.saved.length).toBe(1); expect(r.withCap.saved[0]).toMatch(/_caption\.txt$/);
  expect(r.noCap.clicks).toBe(2); expect(r.noCap.saved.length).toBe(1);
  // colour bars: one line of type wide, at most 12 lines long, at the top of the plot
  for (const cb of [r.net.cb, r.heat.cb]) {
    expect(cb.thickness).toBeLessThanOrEqual(r.fpx * 1.05 + 1e-6); expect(cb.lenmode).toBe("pixels"); expect(cb.len).toBeLessThanOrEqual(r.fpx * 12 + 1); expect(cb.y).toBe(1); expect(cb.yanchor).toBe("top");
  }
  // the network's plot area has the proportions of the drawing (it was 85 mm wide and 1.6 times as tall)
  expect(r.net.svg).toBe(true); expect(r.net.H).toBeLessThan(r.net.W * 1.25);
  expect(r.net.plotH / r.net.plotW).toBeGreaterThan(0.75);   // the colour bar takes part of the width expect(r.net.plotH / r.net.plotW).toBeLessThan(1.5);
  expect(r.numlab.type).toBe("category"); expect(r.numlab.ticks).toBe(3);
});

// "adjust for": one chip per design column; how a numeric column is fitted is shown on its chip only once it is ticked,
// and with many columns the ones not in use are folded away.
test("covariates to adjust for are compact chips", async ({ page }) => {
  await page.setViewportSize({ width: 1300, height: 900 });
  await page.goto(PAGE);
  const load = (n) => page.evaluate(([m, d, n]) => {
    let seed = 3; const rnd = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648; };
    const names = ["Sex"].concat(Array.from({ length: n - 1 }, (_, i) => "Score_" + (i + 1)));
    const dd = d.split(/\r?\n/).filter(Boolean).map((r, i) => { const c = r.split("\t").slice(0, 2); if (!i) return c.concat(names).join("\t"); return c.concat([i % 2 ? "F" : "M"], names.slice(1).map(() => (5 + rnd() * 20).toFixed(1))).join("\t"); }).join("\n");
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
    loadFromText(m, dd); GROUPTYPE = "auto"; analyzeNow(); switchTab("de");
  }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv"), n]);
  await load(7);
  await page.waitForFunction(() => document.querySelectorAll("#decov .covchip").length === 7, null, { timeout: 30000 });
  const tick = (name) => page.evaluate((name) => { const c = [...document.querySelectorAll(".decovbox")].find((x) => x.value === name); c.checked = !c.checked; c.dispatchEvent(new Event("change", { bubbles: true })); }, name);
  const state = () => page.evaluate(() => ({ sel: DECOVSEL.slice(), on: [...document.querySelectorAll(".covchip.on .decovbox")].map((c) => c.value), types: [...document.querySelectorAll(".decovtype")].filter((s) => s.offsetWidth > 0).map((s) => s.dataset.f),
    oneLine: [...document.querySelectorAll("#decov .covchip")].every((c) => c.getBoundingClientRect().height < 34), err: (deCache && deCache.err) || null, folded: document.querySelectorAll("#decov .covmore .covchip").length, shown: [...document.querySelectorAll("#decov .covchip")].filter((c) => c.checkVisibility()).length }));
  let s = await state();
  expect(s.types).toEqual([]); expect(s.oneLine).toBe(true); expect(s.folded).toBe(0);
  await tick("Sex"); await tick("Score_6");
  s = await state();
  expect(s.sel).toEqual(["Sex", "Score_6"]); expect(s.on.sort()).toEqual(["Score_6", "Sex"]); expect(s.types).toEqual(["Score_6"]); expect(s.err).toBeNull();
  await tick("Score_6");
  s = await state();
  expect(s.sel).toEqual(["Sex"]); expect(s.types).toEqual([]);
  // twelve columns: eight chips, the rest behind "+ 4 more"
  await load(12);
  await page.waitForFunction(() => document.querySelectorAll("#decov .covchip").length === 12, null, { timeout: 30000 });
  s = await state();
  expect(s.folded).toBe(4); expect(s.shown).toBe(8);
  await page.evaluate(() => { document.querySelector("#decov .covmore").open = true; });
  expect((await state()).shown).toBe(12);
});

// A course of three or more groups: one volcano for the whole course (largest change of each gene against the F test
// across the groups), the number of genes called in each comparison, the volcano of one comparison on a click, a map
// of the clustered genes, and the path through the group means on the sample PCA.
test("change over the groups: course volcano, counts per comparison, gene map and PCA path", async ({ page }) => {
  await page.setViewportSize({ width: 1400, height: 900 });
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => {
    const dd = d.split(/\r?\n/).map((r, i) => { const c = r.split("\t"); if (!i) { c[1] = "Day"; return c.join("\t"); } if (c.length > 1) c[1] = ({ Basal: "0", LP: "02", ML: "04" })[c[1]] || c[1]; return c.join("\t"); }).join("\n");
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
    loadFromText(m, dd); GROUPTYPE = "auto"; analyzeNow(); switchTab("patterns");
  }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.waitForFunction(() => TCS && document.querySelector("#p_tcv .main-svg") && document.querySelector("#p_tcstrip .main-svg"), null, { timeout: 60000 });
  const r = await page.evaluate(() => {
    const T = TCS, o = {}, fdr = parseFloat(el("selFDR").value), thr = Math.abs(parseFloat(el("fcthr").value)) || 0, fF = parseFloat(el("modffdr").value);
    o.steps = T.steps.map((s) => [s.A, s.B]);
    // the counts of each comparison are those of the Differential Expression engine for that contrast
    o.same = T.steps.every((s) => { const res = runContrast(s.A, s.B); let up = 0, dn = 0; for (let g = 0; g < nG; g++) if (res.q[g] <= fdr && Math.abs(res.lfc[g]) >= thr) { if (res.lfc[g] > 0) up++; else dn++; } return up === s.up && dn === s.dn && up + dn > 0; });
    // each gene is placed at the comparison of its largest change, and every gene is drawn once
    let ok = true, n = 0; for (let g = 0; g < nG; g++) { const a = T.steps.map((s) => Math.abs(s.lfc[g])), b = a.indexOf(Math.max(...a)); if (T.peak[g] !== b || T.x[g] !== T.steps[b].lfc[g]) ok = false; if (MODF.q[g] <= fF && Math.abs(T.x[g]) >= thr) n++; }
    o.peakOK = ok; const tv = el("p_tcv").data; o.drawn = tv.reduce((s, t) => s + t.x.length, 0) === nG; o.coloured = tv.slice(1).reduce((s, t) => s + t.x.length, 0) === n && n > 0;
    o.legend = tv.slice(1).map((t) => t.name.replace(/ \(.*$/, ""));
    const st = el("p_tcstrip").data; o.bars = [st[0].y.slice(), st[1].y.slice()]; o.counts = T.steps.map((s) => [s.up, -s.dn]);
    o.ticks = el("p_tcstrip").layout.yaxis.ticktext.every((t) => !/^[-−]/.test(t));
    o.hidden = el("tconewrap").style.display === "none";
    return o;
  });
  expect(r.steps).toEqual([["0", "02"], ["0", "04"]]);
  expect(r).toMatchObject({ same: true, peakOK: true, drawn: true, coloured: true, ticks: true, hidden: true });
  expect(r.legend).toEqual(["Day 2", "Day 4"]);
  expect(r.bars[0]).toEqual(r.counts.map((c) => c[0])); expect(r.bars[1]).toEqual(r.counts.map((c) => c[1]));
  // one comparison's volcano, and that comparison opened in the Differential Expression tab
  const one = await page.evaluate(async () => {
    TCS.sel = 1; drawTCStrip(); drawTCOne(); await new Promise((s) => setTimeout(s, 200));
    const g = el("p_tcone"), o = { shown: el("tconewrap").style.display !== "none", title: g.layout.title.text, n: g.data[0].x.length === nG, hdr: el("tconehdr").textContent, cap: plotCaption(g) };
    el("tcopen").click(); await new Promise((s) => setTimeout(s, 300));
    o.de = [curTab, el("selA").value, el("selB").value]; switchTab("patterns"); return o;
  });
  expect(one).toMatchObject({ shown: true, title: "Day 4 vs Day 0", n: true, de: ["de", "0", "04"] });
  expect(one.hdr).toMatch(/^Day 4 vs Day 0: [\d,]+ up, [\d,]+ down$/); expect(one.cap).toMatch(/Differential expression, Day 4 vs Day 0 \(.*limma-trend moderated t/);
  await page.waitForFunction(() => TCS && document.querySelector("#p_tcv .main-svg"), null, { timeout: 60000 });
  // each group against the one before it; colour by pattern
  const prev = await page.evaluate(async () => {
    el("tcRef").value = "prev"; el("tcRef").dispatchEvent(new Event("change")); el("tcCol").value = "pat"; el("tcCol").dispatchEvent(new Event("change")); await new Promise((s) => setTimeout(s, 300));
    return { steps: TCS.steps.map((s) => [s.A, s.B]), x: el("p_tcstrip").data[0].x.slice(), pat: el("p_tcv").data.slice(1).some((t) => /^P1 /.test(t.name)), cap: plotCaption(el("p_tcv")), saved: sessionState().pat.tcRef };
  });
  expect(prev.steps).toEqual([["0", "02"], ["02", "04"]]); expect(prev.x).toEqual(["0 → 2", "2 → 4"]); expect(prev.pat).toBe(true); expect(prev.saved).toBe("prev");
  expect(prev.cap).toMatch(/each group compared with the group before it/);
  // the map of the clustered genes replaces the heatmap; a point is a gene of the clustering
  const map = await page.evaluate(async () => {
    el("patSide").value = "map"; el("patSide").dispatchEvent(new Event("change")); await new Promise((s) => setTimeout(s, 300));
    const g = el("p_patmap"), pts = g.data.filter((t) => t.mode === "markers");
    return { heatHidden: el("p_trajheat").style.display === "none", n: pts.reduce((s, t) => s + t.x.length, 0), N: patState.top.length, k: pts.length, K: patState.order.length, labels: g.data[g.data.length - 1].text, xt: g.layout.xaxis.title.text || g.layout.xaxis.title };
  });
  expect(map.heatHidden).toBe(true); expect(map.n).toBe(map.N); expect(map.k).toBe(map.K); expect(map.labels).toEqual(["0", "2", "4"]); expect(String(map.xt)).toMatch(/^PC1 of the gene profiles \(\d/);
  // the figures are exported at print size, with the axes exchanged as well
  const exp = await page.evaluate(async () => {
    const out = []; el("expsize").value = "mm174"; EXPCFG.pt = 8;
    for (const id of ["p_tcv", "p_tcstrip", "p_tcone", "p_patmap"]) { const g = el(id), r = { id };
      try { for (const flip of [false, true]) { if (flip) { toggleFlip(g); await new Promise((s) => setTimeout(s, 150)); }
          const P = printSpec(g); r[flip ? "svgF" : "svg"] = /<svg/.test(decodeURIComponent((await Plotly.toImage(P.figure, { format: "svg", width: P.W, height: P.H })).split(",")[1])); }
        toggleFlip(g); await new Promise((s) => setTimeout(s, 150)); r.restored = !isFlipped(id); } catch (e) { r.err = String(e); }
      out.push(r); }
    return out;
  });
  for (const r of exp) { expect(r.err, r.id).toBeUndefined(); expect(r, r.id).toMatchObject({ svg: true, svgF: true, restored: true }); }
  // the sample PCA of an ordered design: group means joined in order, one arrow per step; the box removes them
  await page.evaluate(() => switchTab("overview"));
  await page.waitForFunction(() => document.querySelector("#p_pca .main-svg") && PLREG.get("p_pca") && PLREG.get("p_pca").raw, null, { timeout: 30000 });
  const pca = await page.evaluate(async () => {
    const g = el("p_pca"), path = () => g.data.find((t) => t.name === "group means"), arrows = () => (g.layout.annotations || []).filter((a) => a.axref === "x" && a.showarrow).length;
    const o = { shown: el("pcatrajwrap").style.display !== "none", pts: path() ? path().x.length : 0, arrows: arrows(), cap: /group means, joined in order of Day/.test(plotCaption(g)) };
    const P = printSpec(g); o.svg = /<svg/.test(decodeURIComponent((await Plotly.toImage(P.figure, { format: "svg", width: P.W, height: P.H })).split(",")[1]));
    el("pcatraj").checked = false; el("pcatraj").dispatchEvent(new Event("change")); await new Promise((s) => setTimeout(s, 200));
    o.off = [!!path(), arrows()]; return o;
  });
  expect(pca).toMatchObject({ shown: true, pts: 3, arrows: 2, cap: true, svg: true, off: [false, 0] });
  // a design without an order has no path
  await page.evaluate(([m, d]) => { loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow(); switchTab("overview"); }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.waitForFunction(() => !NUMERIC && document.querySelector("#p_pca .main-svg"), null, { timeout: 60000 });
  expect(await page.evaluate(() => [el("pcatrajwrap").style.display, el("p_pca").data.some((t) => t.name === "group means")])).toEqual(["none", false]);
});

// Hub screen: a click on the connectivity plot selects the gene instead of leaving the tab; the line under the plot
// opens its neighbourhood or its page; the selected genes can be the hubs of the network; the table can list the
// candidates (differentially expressed, most connected first).
test("hub screen: points are selected, selected genes drive the network, table lists candidates", async ({ page }) => {
  await page.setViewportSize({ width: 1400, height: 900 });
  await page.goto(PAGE);
  await page.evaluate(([m, d]) => {
    document.getElementById("normsel").value = "tmm"; document.getElementById("fmode").value = "fbe";
    loadFromText(m, d); GROUPTYPE = "auto"; analyzeNow(); switchTab("de");
  }, [read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")]);
  await page.waitForFunction(() => deCache && !deCache.err && document.querySelector("#p_volcano .main-svg"), null, { timeout: 60000 });
  await page.evaluate(() => { switchTab("coexp"); el("hubM").value = "600"; el("hubrun").click(); });
  await page.waitForFunction(() => HUBS && document.querySelector("#p_hubscatter .main-svg"), null, { timeout: 120000 });
  const click = (g) => page.evaluate(async (g) => { el("p_hubscatter").emit("plotly_click", { points: [{ customdata: g, curveNumber: 0 }] }); await new Promise((s) => setTimeout(s, 150)); }, g);
  const state = () => page.evaluate(() => ({ tab: curTab, sel: HUBSEL.slice(), cur: HUBCUR, bar: el("hubselbar").style.display !== "none", text: el("hubselbar").textContent.replace(/\s+/g, " "), ring: el("p_hubscatter").data[1].x.length, all: el("p_hubscatter").data[0].x.length === HUBS.rows.length }));
  // two genes far down the connectivity ranking (not in the table of the 40 most connected)
  const [g1, g2] = await page.evaluate(() => [HUBS.rows[100].g, HUBS.rows[200].g]);
  expect((await state()).bar).toBe(false);
  await click(g1); await click(g2);
  let s = await state();
  expect(s).toMatchObject({ tab: "coexp", sel: [g1, g2], cur: g2, bar: true, ring: 2, all: true });
  expect(s.text).toMatch(/connectivity rank 201 of 600 .* log₂FC .* FDR .* 2 selected/);
  // the current gene again: removed; another selected gene: made current
  await click(g2); s = await state(); expect(s.sel).toEqual([g1]); expect(s.cur).toBe(g1);
  await click(g2); await click(g1); s = await state(); expect(s.sel).toEqual([g1, g2]); expect(s.cur).toBe(g1);
  // neighbourhood and Gene Explorer from the line under the plot
  const nb = await page.evaluate(async () => { el("hubselnb").click(); await new Promise((s) => setTimeout(s, 300)); return [el("nbcard").style.display, +el("nbhub").value, curTab]; });
  expect(nb).toEqual(["block", g1, "coexp"]);
  // the network of the selected genes: they are its hubs
  const net = await page.evaluate(async () => { el("hubselnet").click(); await new Promise((s) => setTimeout(s, 600));
    return { v: el("netH").value, hubs: HUBNET.genes.filter((g, i) => HUBNET.isHub[i]).sort((a, b) => a - b), title: el("p_hubnet").layout.title.text, more: HUBNET.genes.length > 2 }; });
  expect(net.v).toBe("sel"); expect(net.hubs).toEqual([g1, g2].sort((a, b) => a - b)); expect(net.title).toMatch(/^Co-expression network: 2 selected genes/); expect(net.more).toBe(true);
  // a lasso replaces the selection; a deselect clears it and the network says what is missing
  const las = await page.evaluate(async () => { const hs = el("p_hubscatter"); hs._lastDraw = 0; hs.emit("plotly_selected", { points: [5, 6, 7].map((i) => ({ curveNumber: 0, pointIndex: i })) }); await new Promise((s) => setTimeout(s, 150));
    const a = HUBSEL.slice(), want = [5, 6, 7].map((i) => HUBS.rows[i].g); hs._lastDraw = 0; hs.emit("plotly_deselect"); await new Promise((s) => setTimeout(s, 150)); drawHubNet();
    return { a, want, b: HUBSEL.length, bar: el("hubselbar").style.display, warn: /No genes are selected/.test(el("netinfo").textContent) }; });
  expect(las.a).toEqual(las.want); expect(las).toMatchObject({ b: 0, bar: "none", warn: true });
  // the table: most connected (ranks 1..40), then candidates (all differentially expressed, in order of connectivity)
  const tab = await page.evaluate(async () => {
    const ranks = () => [...document.querySelectorAll("#hubtable tr")].filter((r) => r.querySelector(".glink")).map((r) => [+r.cells[0].textContent, +r.querySelector(".glink").dataset.g]);
    const k = ranks(); el("hubOrder").value = "cand"; el("hubOrder").dispatchEvent(new Event("change")); await new Promise((s) => setTimeout(s, 150)); const c = ranks(), fdr = deFDR();
    return { k: k.map((r) => r[0]), cOK: c.length > 0 && c.every((r) => deCache.q[r[1]] <= fdr && HUBS.rows[r[0] - 1].g === r[1]), inc: c.every((r, i) => !i || r[0] > c[i - 1][0]), n: c.length,
      first: c.length ? c[0][0] === HUBS.rows.findIndex((r) => deCache.q[r.g] <= fdr) + 1 : null, note: el("hubtablenote").textContent };
  });
  expect(tab.k).toEqual(Array.from({ length: 40 }, (_, i) => i + 1));
  expect(tab).toMatchObject({ cOK: true, inc: true, first: true }); expect(tab.n).toBeLessThanOrEqual(40); expect(tab.note).toMatch(/screened genes are differentially expressed/);
  // "Open in Gene Explorer" is the explicit way to the gene
  await click(g1);
  expect(await page.evaluate(async () => { el("hubselgene").click(); await new Promise((s) => setTimeout(s, 300)); return [curTab, curGene]; })).toEqual(["gene", g1]);
});
