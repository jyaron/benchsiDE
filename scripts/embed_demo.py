#!/usr/bin/env python3
"""Embed the demo dataset in index.html so that "Load example data" and the guided tour work without a download.

    python3 scripts/embed_demo.py

Replaces the block between <!-- BEGIN example data --> and <!-- END example data --> with the contents of
demo/GSE63310_counts.tsv and demo/GSE63310_design.tsv, as two inert <script type="text/plain"> elements. Run it
after changing either demo file; tests/tour.spec.js checks that the embedded copy equals the files."""
import io, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
B, E = "<!-- BEGIN example data -->", "<!-- END example data -->"
def read(p): return io.open(os.path.join(ROOT, p), encoding="utf-8").read()
counts, design = read("demo/GSE63310_counts.tsv"), read("demo/GSE63310_design.tsv")
for name, t in (("counts", counts), ("design", design)):
    if "</script" in t.lower() or "<!--" in t: sys.exit(f"the demo {name} file contains text that cannot be embedded in a script element")
block = (B + "\n<script type=\"text/plain\" id=\"exdata_counts\">\n" + counts.rstrip("\n") + "\n</script>\n"
         + "<script type=\"text/plain\" id=\"exdata_design\">\n" + design.rstrip("\n") + "\n</script>\n" + E)
p = os.path.join(ROOT, "index.html"); s = io.open(p, encoding="utf-8").read()
if s.count(B) != 1 or s.count(E) != 1: sys.exit("index.html does not hold exactly one example-data block")
a, b = s.index(B), s.index(E) + len(E)
io.open(p, "w", encoding="utf-8").write(s[:a] + block + s[b:])
print(f"embedded the demo dataset ({len(counts):,} + {len(design):,} characters)")
