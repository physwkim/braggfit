#!/usr/bin/env python3
"""Write docs/guide.pdf from docs/guide.md and its pictures.

  python3 scripts/guide-pdf.py

Needs markdown-it-py (Debian: python3-markdown-it) and Chrome or Chromium 131 or newer; CHROME names the program if
it is not on the PATH.
"""

import base64
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from markdown_it import MarkdownIt
from markdown_it.common.utils import escapeHtml

DOCS = Path(__file__).resolve().parent.parent / "docs"
STYLE = """
@page { size: A4; margin: 18mm 17mm 18mm 17mm;
        @bottom-center { content: counter(page); font: 9pt "DejaVu Sans", sans-serif; color: #555; } }
body { font: 10pt/1.45 "Noto Sans", "DejaVu Sans", sans-serif; color: #111; margin: 0; padding: 0 1px; }
h1 { font-size: 22pt; margin: 0 0 4mm; }
h2 { font-size: 15pt; margin: 9mm 0 3mm; padding-bottom: 1mm; border-bottom: 1px solid #bbb; }
h3 { font-size: 11.5pt; margin: 6mm 0 2mm; }
h1, h2, h3 { line-height: 1.25; break-after: avoid; }
p, ul, ol { margin: 0 0 2.6mm; orphans: 3; widows: 3; }
ul, ol { padding-left: 6mm; }
li { margin-bottom: 1mm; }
a { color: #0b5cad; text-decoration: none; }
code { font: 0.86em "DejaVu Sans Mono", monospace; background: #f1f1f1; border-radius: 2px; padding: 0 1px;
       overflow-wrap: anywhere; }
pre { font-size: 8.6pt; line-height: 1.4; background: #f5f5f5; border: 1px solid #ddd; border-radius: 3px;
      padding: 2mm 2.5mm; margin: 0 0 3mm; white-space: pre-wrap; overflow-wrap: anywhere; }
code span.word { white-space: nowrap; }
strong code, h3 code { font-weight: bold; }
pre code { font-size: inherit; background: none; padding: 0; }
pre.short { break-inside: avoid; }
pre { box-decoration-break: clone; }
p:has(+ pre) { break-after: avoid; }
pre .line { display: block; padding-left: 4ch; text-indent: -4ch; min-height: 1.4em; }
pre.out { background: #fff; }
blockquote { margin: 0 0 3mm; padding: 1.5mm 4mm; border-left: 3px solid #0b5cad; background: #f3f7fb; }
blockquote p { margin: 0; }
table { border-collapse: collapse; margin: 0 0 4mm; font-size: 9pt; }
td:first-child code { overflow-wrap: normal; }
th, td { border: 1px solid #ccc; padding: 1mm 2mm; text-align: left; vertical-align: top; }
thead th:empty { padding: 0; border: 0; }
tr { break-inside: avoid; }
p:has(> img) { break-inside: avoid; }
img { width: 100%; border: 1px solid #ccc; }
nav ol { list-style: none; padding: 0; margin: 4mm 0 0; }
"""


def chrome():
    names = ["google-chrome", "google-chrome-stable", "chromium", "chromium-browser", "chrome-headless-shell"]
    found = os.environ.get("CHROME") or next(filter(None, map(shutil.which, names)), None)
    return found or sys.exit("no Chrome or Chromium found: set CHROME")


def code(text):
    """Whole words, so that no line ends within `--option`."""
    parts = re.split(r"( +)", text)
    return "".join(f'<span class="word">{escapeHtml(p)}</span>' if "-" in p and len(p) < 40 else escapeHtml(p)
                   for p in parts)


def page(text):
    md = MarkdownIt().enable("table")
    tokens = md.parse(text)
    title, contents = "", []
    for token, inline in zip(tokens, tokens[1:]):
        if token.type != "heading_open":
            continue
        if token.tag == "h1":
            title = inline.content
        if token.tag == "h2":
            number = inline.content.split(".")[0]
            token.attrSet("id", f"section-{number}")
            contents.append(f'<li><a href="#section-{number}">{escapeHtml(inline.content)}</a></li>')

    def fence(tokens, at, *_):
        body = tokens[at].content.rstrip("\n").split("\n")
        kinds = ["short"] * (len(body) <= 20) + ["out"] * (tokens[at].info == "text")
        lines = "".join(f'<span class="line">{code(line)}</span>' for line in body)
        return f'<pre class="{" ".join(kinds)}"><code>{lines}</code></pre>\n'

    md.renderer.rules["fence"] = fence
    md.renderer.rules["code_inline"] = lambda tokens, at, *_: f"<code>{code(tokens[at].content)}</code>"
    html = md.renderer.render(tokens, md.options, {})

    def picture(found):
        data = base64.b64encode((DOCS / found[1]).read_bytes()).decode()
        return f'src="data:image/png;base64,{data}"'

    html = re.sub(r'src="([^":]+\.png)"', picture, html)
    # A PDF is read away from the repository, where a relative address leads nowhere.
    html = re.sub(r" It is also there as a <a[^>]*>PDF</a>\.", "", html)
    html = re.sub(r'<a href="(?!https?:|#)[^"]*">(.*?)</a>', r"\1", html)
    html = re.sub(r"\b([Ss]ection (\d))\b", r'<a href="#section-\2">\1</a>', html)
    note = (
        "<p>A command too long for the page goes on in the next line, indented; it is one line. "
        "<code>docs/guide.md</code> has it whole.</p>"
    )
    html = html.replace("<h2", f"{note}<nav><ol>{''.join(contents)}</ol></nav><h2", 1)
    head = f'<meta charset="utf-8"><title>{title}</title><style>{STYLE}</style>'
    return f'<!doctype html><html lang="en"><head>{head}</head><body>{html}</body></html>'


def main():
    with tempfile.TemporaryDirectory() as folder:
        source = Path(folder) / "guide.html"
        source.write_text(page((DOCS / "guide.md").read_text(encoding="utf-8")), encoding="utf-8")
        options = ["--headless", "--disable-gpu", "--no-pdf-header-footer", "--generate-pdf-document-outline"]
        own = [f"--user-data-dir={folder}/profile", "--user-agent=braggfit", f"--print-to-pdf={DOCS / 'guide.pdf'}"]
        done = subprocess.run([chrome(), *options, *own, source.as_uri()], capture_output=True, text=True)
        if done.returncode:
            sys.exit(done.stderr)


main()
