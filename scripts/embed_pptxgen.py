#!/usr/bin/env python3
"""Embed PptxGenJS (with the JSZip it bundles) in index.html, between the markers of its script block.

benchsiDE writes PowerPoint files and zip archives in the browser with this library. It is part of the single file,
so that the hosted page, a downloaded index.html and the offline build behave alike and nothing is fetched.

Usage: python3 scripts/embed_pptxgen.py path/to/pptxgen.bundle.js
The bundle is dist/pptxgen.bundle.js of the npm package pptxgenjs at the pinned version. Update PPTXGEN_VERSION and
PPTXGEN_SHA256 when the pin is changed, and the version in the notices (index.html header comment, licenses panel,
THIRD_PARTY_NOTICES.md).
"""
import hashlib, pathlib, re, sys
PPTXGEN_VERSION = "4.0.1"
PPTXGEN_SHA256 = "4fb9eac5cfefb213e2d8743c2b7151025f31bfb3f834c73c12062916daa0f3f8"
NOTICE = """/* PptxGenJS %s (https://github.com/gitbrent/PptxGenJS), with JSZip 3.10.1 (https://github.com/Stuk/jszip) and
   pako (https://github.com/nodeca/pako) as bundled by it. Unmodified. Used to write PowerPoint files and zip archives.

   PptxGenJS: The MIT License (MIT). Copyright (c) 2015-2022 Brent Ely.
   JSZip: dual licensed, used here under the MIT license. Copyright (c) 2009-2016 Stuart Knightley, David Duponchel,
   Franz Buchinger, Antonio Afonso.
   pako: MIT license. Copyright (C) 2014-2017 by Vitaly Puzrin and Andrei Tuputcyn.

   Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
   documentation files (the "Software"), to deal in the Software without restriction, including without limitation the
   rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to the following conditions:

   The above copyright notice and this permission notice shall be included in all copies or substantial portions of
   the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE
   WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR
   COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
   OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE. */
""" % PPTXGEN_VERSION
BEGIN, END = "<script>\n/* BEGIN embedded PptxGenJS */\n", "\n/* END embedded PptxGenJS */\n</script>\n"
root = pathlib.Path(__file__).resolve().parents[1]
if len(sys.argv) != 2:
    sys.exit(__doc__)
js = pathlib.Path(sys.argv[1]).read_text(encoding="utf-8")
digest = hashlib.sha256(js.encode("utf-8")).hexdigest()
if digest != PPTXGEN_SHA256:
    sys.exit(f"PptxGenJS checksum mismatch: {digest} (update PPTXGEN_SHA256 when changing the pin)")
if "</script" in js.lower():
    sys.exit("the bundle contains a closing script tag and cannot be inlined as it is")
p = root / "index.html"
src = p.read_text(encoding="utf-8")
block = BEGIN + NOTICE + js.rstrip("\n") + END
if BEGIN in src:
    a, b = src.index(BEGIN), src.index(END) + len(END)
    out = src[:a] + block + src[b:]
else:
    m = re.search(r'<script src="https://cdn\.plot\.ly/plotly-[\d.]+\.min\.js"[^>]*></script>\n', src)
    if not m:
        sys.exit("Plotly script tag not found in index.html")
    out = src[:m.end()] + block + src[m.end():]
# the application script must stay the last script block (the offline build and the engine tests read it there)
assert re.findall(r"<script>\n(.*?)\n</script>", out, re.S)[-1] == re.findall(r"<script>\n(.*?)\n</script>", src, re.S)[-1]
p.write_text(out, encoding="utf-8")
print(f"embedded PptxGenJS {PPTXGEN_VERSION} ({len(js)/1e3:.0f} kB) in {p}")
