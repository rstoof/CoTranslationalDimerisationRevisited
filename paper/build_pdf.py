"""Build a print-ready PDF from the Markdown of the manuscript (or of the notes for the author) with headless Chrome.

    .venv/bin/python paper/build_pdf.py              # paper/manuscript.pdf (main text, figures, supplement)
    .venv/bin/python paper/build_pdf.py notes        # paper/notes_for_author.pdf
    .venv/bin/python paper/build_pdf.py both

Needs Google Chrome, internet access (the mathematics is set with KaTeX, loaded from jsDelivr) and
    pip install markdown-it-py mdit-py-plugins
The PDFs are not tracked by git.

Written with Claude Sonnet 5.5.
"""
from __future__ import annotations

import datetime
import html
import re
import subprocess
import sys
import tempfile
from pathlib import Path

from markdown_it import MarkdownIt
from mdit_py_plugins.dollarmath import dollarmath_plugin

HERE = Path(__file__).resolve().parent
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
KATEX = "https://cdn.jsdelivr.net/npm/katex@0.16.11/dist"

CSS = """
@page { size: A4; margin: 20mm 20mm 23mm 20mm;
  @bottom-left { content: "%(footer)s"; font: 7.5pt 'Helvetica Neue', Helvetica, Arial, sans-serif; color: #666; }
  @bottom-right { content: counter(page) " / " counter(pages); font: 7.5pt 'Helvetica Neue', Helvetica, Arial, sans-serif; color: #666; } }
html { font-family: Charter, 'Iowan Old Style', Georgia, 'Times New Roman', serif; font-size: 10.4pt; line-height: 1.44; color: #111; }
body { margin: 0; }
h1, h2, h3, h4 { font-family: 'Helvetica Neue', Helvetica, Arial, sans-serif; line-height: 1.2; break-after: avoid; }
h1 { font-size: 19pt; margin: 0 0 4mm; }
h2 { font-size: 13.5pt; margin: 8mm 0 2.5mm; border-bottom: 0.6pt solid #bbb; padding-bottom: 1mm; }
h3 { font-size: 11.2pt; margin: 5.5mm 0 1.8mm; }
p { margin: 0 0 2.6mm; orphans: 3; widows: 3; }
p.front { margin-bottom: 1.2mm; }
p.front:last-of-type { margin-bottom: 4mm; }
a { color: inherit; text-decoration: none; }
code { font-family: Menlo, Consolas, monospace; font-size: 8.8pt; }
pre { font-family: Menlo, Consolas, monospace; font-size: 8.4pt; line-height: 1.35; background: #f4f4f1; padding: 2.5mm 3mm; white-space: pre-wrap; break-inside: avoid; }
img { display: block; max-width: 100%%; margin: 5mm auto 1.5mm; break-inside: avoid; }
p:has(> img) { margin: 0; break-after: avoid; }
p.caption { font-size: 8.8pt; line-height: 1.38; margin: 0 0 6mm; break-inside: avoid; }
p.caption:has(+ table) { margin-bottom: 1mm; break-after: avoid; }
p.ref { font-size: 8.8pt; line-height: 1.34; margin: 0 0 1.6mm; padding-left: 9mm; text-indent: -9mm; }
.math.block { margin: 3.5mm 0; text-align: center; overflow-x: hidden; }
table { border-collapse: collapse; margin: 2mm auto 4mm; font-size: 8.8pt; break-inside: avoid; }
th, td { padding: 0.9mm 2.6mm; }
thead th { border-top: 0.8pt solid #111; border-bottom: 0.5pt solid #111; font-family: 'Helvetica Neue', Helvetica, Arial, sans-serif; font-weight: 600; }
tbody tr:last-child td { border-bottom: 0.8pt solid #111; }
ul, ol { margin: 0 0 2.6mm; padding-left: 6mm; }
li { margin-bottom: 1mm; }
sup { font-size: 0.7em; line-height: 0; }
"""

PAGE = """<!doctype html>
<html lang="en-GB"><head><meta charset="utf-8"><title>%(title)s</title>
<base href="%(base)s">
<link rel="stylesheet" href="%(katex)s/katex.min.css">
<style>%(css)s</style></head>
<body>
%(body)s
<script src="%(katex)s/katex.min.js"></script>
<script>
for (const el of document.querySelectorAll('.math')) {
  try { katex.render(el.textContent, el, {displayMode: el.classList.contains('block'), throwOnError: false}); }
  catch (e) { el.style.color = 'red'; }
}
</script>
</body></html>
"""


def convert(markdown: str) -> str:
    md = MarkdownIt("commonmark", {"html": True}).enable("table")
    md.use(dollarmath_plugin)
    out = md.render(markdown)
    # captions and reference entries get their own style; the front matter is the part before the first section
    out = re.sub(r"<p>(<strong>(?:Supplementary )?(?:Figure|Movie|Table) [^<]*</strong>)", r'<p class="caption">\1', out)
    out = re.sub(r"<p>(\[S?\d+\] )", r'<p class="ref">\1', out)
    first = out.find("<h2")
    if first > 0:
        front = re.sub(r"<p>", '<p class="front">', out[:first])
        out = front + out[first:]
    return out


def build(src: Path, dest: Path, title: str) -> None:
    body = convert(src.read_text(encoding="utf-8"))
    footer = f"Draft of {datetime.date.today().strftime('%-d %B %Y')} · not peer reviewed"
    page = PAGE % dict(title=html.escape(title), base=src.parent.as_uri() + "/", katex=KATEX, css=CSS % dict(footer=footer), body=body)
    with tempfile.TemporaryDirectory(prefix="ctd-pdf-") as tmp:
        tmp = Path(tmp)
        (tmp / "page.html").write_text(page, encoding="utf-8")
        subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--no-first-run", "--disable-extensions", "--no-pdf-header-footer",
                        f"--user-data-dir={tmp / 'profile'}", f"--print-to-pdf={dest}", "--virtual-time-budget=25000",
                        (tmp / "page.html").as_uri()], check=True, timeout=240, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print("wrote", dest, f"({dest.stat().st_size / 1e6:.1f} MB)")


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "manuscript"
    if which in ("manuscript", "both"):
        build(HERE / "manuscript.md", HERE / "manuscript.pdf", "Co-translational dimerisation: draft manuscript")
    if which in ("notes", "both"):
        build(HERE / "notes_for_author.md", HERE / "notes_for_author.pdf", "Notes for the author")


if __name__ == "__main__":
    main()
