"""Typeset REPORT.md as a PDF, in the layout of a Nature research paper.

    .venv/Scripts/python scripts/make_report_pdf.py [--style nature|plain] [--open]

REPORT.md is the single source of text and is never edited: every sentence, number and table
cell in the PDF comes from it verbatim. This script only decides how they are laid out.

What the "nature" style does, following Nature Biotechnology (e.g. s41587-021-01001-7):
  * two justified serif columns on A4, a red banner on every page, a running footer and folio
  * the summary bullets set as one bold abstract paragraph across the full page width
  * "Results" and "Discussion" dividers, the report's own H2 and H3 headings turned into bold
    and italic run-in headings that start their paragraph
  * bullet lists set as indented paragraphs, one per bullet, since Nature runs no lists in its
    body text; the sentences are untouched
  * figures numbered "Fig. N | <the figure's alt text>", spanning both columns, and moved below
    the first paragraph of their section where one follows, as Nature places them
  * tables numbered "Table N", taking a heading that sits directly above them as their title

Two wide figures are 1 x 4 panels, which shrink to unreadable labels at page width; they are
re-flowed to 2 x 2 for print only, into figures/print/. The originals are left alone.

Needs Google Chrome (headless) for the PDF, and the python-markdown and pillow packages.
"""
import argparse
import html
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

import markdown
import numpy as np
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parents[1]
MD = ROOT / "REPORT.md"
PRINT_FIGS = ROOT / "figures" / "print"
RED = "#c4151c"

# the H2 each divider is placed before, and the one-word divider Nature would use there
DIVIDERS = {"Annotation and BCR detection define the B-cell gate": "Results",
            "Summary of the analyses and what each showed": "Discussion"}
STANDALONE = {"References"}          # its own heading, with no claim running into the text
TWO_COL = {"paper", "nature"}
# 1 x 4 panel figures to re-flow to 2 x 2 for print
REFLOW = {"shm_vs_response.png": dict(title_band=False),
          "milo_scVI.png": dict(title_band=True)}


def chrome():
    for p in [r"C:\Program Files\Google\Chrome\Application\chrome.exe",
              r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
              pathlib.Path.home() / r"AppData\Local\Google\Chrome\Application\chrome.exe",
              shutil.which("google-chrome"), shutil.which("chromium")]:
        if p and pathlib.Path(p).exists():
            return str(p)
    sys.exit("Chrome not found; it prints the PDF.")


# ---------------------------------------------------------------- figure re-flow


def _gutters(mask, min_width=6):
    """Runs of all-white columns at least min_width wide, as (x0, x1) pairs."""
    cols, runs, start = mask.any(0), [], None
    for x, c in enumerate(np.r_[cols, True]):
        if not c and start is None:
            start = x
        elif c and start is not None:
            if x - start >= min_width:
                runs.append((start, x - 1))
            start = None
    return runs


def _stack(rows, pad=14):
    w = max(r.width for r in rows)
    im = Image.new("RGB", (w, sum(r.height for r in rows) + pad * (len(rows) - 1)), "white")
    y = 0
    for r in rows:
        im.paste(r, ((w - r.width) // 2 if r.info.get("center") else 0, y))
        y += r.height + pad
    return im


def reflow(name, title_band):
    """Split a 1 x 4 panel figure down the middle into two rows of two."""
    src = ROOT / "figures" / name
    out = PRINT_FIGS / name
    if out.exists() and out.stat().st_mtime >= src.stat().st_mtime:
        return out
    PRINT_FIGS.mkdir(parents=True, exist_ok=True)
    im = Image.open(src).convert("RGB")
    mask = np.asarray(im.convert("L")) < 235

    top = 0
    if title_band:  # a figure-wide title above the panels belongs to neither half
        rows = mask.any(1)
        top = next(y for y in range(40, im.height) if not rows[y] and rows[y + 1:y + 3].any())

    mid = [g for g in _gutters(mask[top:]) if 0.35 * im.width < sum(g) / 2 < 0.65 * im.width]
    x = sum(max(mid, key=lambda g: g[1] - g[0])) // 2

    left, right = im.crop((0, top, x, im.height)), im.crop((x, top, im.width, im.height))
    if title_band:
        # the row labels sit left of the first panel only; repeat that strip on the second row
        strip = next(g for g in _gutters(mask[top:]) if g[0] > 150)[0] + 3
        joined = Image.new("RGB", (strip + right.width, right.height), "white")
        joined.paste(im.crop((0, top, strip, im.height)), (0, 0))
        joined.paste(right, (strip, 0))
        right = joined
        band = im.crop((0, 0, im.width, top))
        ink = np.where((np.asarray(band.convert("L")) < 235).any(0))[0]
        band = band.crop((max(ink[0] - 10, 0), 0, min(ink[-1] + 10, im.width), top))
        band.info["center"] = True
        rows = [band, left, right]
    else:
        rows = [left, right]
    _stack(rows, pad=10 if title_band else 16).save(out, dpi=(130, 130))
    return out


# ---------------------------------------------------------------- markdown -> html


def split_front(md):
    """Title, authors, affiliation, the contribution note, the abstract, and the rest."""
    lines = md.split("\n")
    title = lines[0].lstrip("# ").strip()
    front, i = [], 1
    while i < len(lines) and not lines[i].startswith(("-", "#")):
        if lines[i].strip():
            front.append(lines[i].strip())
        i += 1
    bullets = []
    while i < len(lines) and not lines[i].startswith("#"):
        bullets.append(lines[i])
        i += 1
    authors = front[0] if front else ""
    affil = front[1] if len(front) > 1 else ""
    note = " ".join(front[2:])
    return title, authors, affil, note, "\n".join(bullets).strip(), "\n".join(lines[i:])


def inline(text):
    """Markdown inline formatting only, with no wrapping <p>."""
    out = markdown.markdown(text.strip(), extensions=["tables"])
    return re.sub(r"^<p>|</p>$", "", out.strip())


def blocks(body_md):
    """Split the body into (kind, payload) blocks, in document order."""
    out, buf, tcap = [], [], None
    fence = re.compile(r"!\[([^]]*)\]\(([^)]+)\)")

    def flush():
        if any(b.strip() for b in buf):
            out.append(("md", "\n".join(buf).strip()))
        buf.clear()

    lines = body_md.split("\n")
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("#"):
            flush()
            out.append(("h%d" % (len(line) - len(line.lstrip("#"))), line.lstrip("# ").strip()))
        elif fence.match(line.strip()):
            flush()
            m = fence.match(line.strip())
            out.append(("fig", (m.group(2), m.group(1))))
        elif line.startswith("Table: "):
            flush()
            tcap = line[len("Table: "):].strip()
        elif line.startswith("|"):
            flush()
            tbl = []
            while i < len(lines) and lines[i].startswith("|"):
                tbl.append(lines[i])
                i += 1
            out.append(("table", ("\n".join(tbl), tcap)))
            tcap = None
            continue
        else:
            buf.append(line)
        i += 1
    flush()
    return out


def unlist(h):
    """A journal's body text carries no bullet lists: set each bullet as its own paragraph.
    Only the markup changes, never a word. Numbered lists (the references) are left alone."""
    def one(m):
        return re.sub(r"<li>(.*?)</li>", r'<p class="b">\1</p>', m.group(1).strip(), flags=re.S)
    return re.sub(r"<ul>(.*?)</ul>", one, h, flags=re.S)


def lift_figures(bs):
    """Nature places a figure below the text it belongs to, never between a heading and that
    text. Where a heading is followed only by figures and then a paragraph, move the figures
    below that paragraph. Nothing else moves, and no prose changes order."""
    out, i = [], 0
    while i < len(bs):
        out.append(bs[i])
        if bs[i][0] in ("h2", "h3"):
            j = i + 1
            while j < len(bs) and bs[j][0] == "fig":
                j += 1
            if j > i + 1 and j < len(bs) and bs[j][0] in ("md", "table"):
                out.append(bs[j])             # the text or table the heading belongs to
                out.extend(bs[i + 1:j])       # then its figures
                i = j + 1
                continue
        i += 1
    return out


def render(style):
    title, authors, affil, note, abstract_md, body_md = split_front(MD.read_text(encoding="utf8"))

    parts, fig_n, tbl_n, pending_h, in_refs = [], 0, 0, None, False
    bs = blocks(body_md)
    if style in TWO_COL:
        bs = lift_figures(bs)

    for k, (kind, payload) in enumerate(bs):
        if kind in ("h2", "h3") and payload in DIVIDERS:
            parts.append('<h2 class="div">%s</h2>' % DIVIDERS[payload])

        if kind in ("h2", "h3"):
            in_refs = payload in STANDALONE
            if style == "plain" or in_refs:
                parts.append("<%s>%s</%s>" % (kind, inline(payload), kind))
                continue
            nxt = bs[k + 1][0] if k + 1 < len(bs) else None
            if nxt == "table":  # a heading straight above a table is that table's title
                pending_h = payload
            else:
                pending_h = None
                stop = "" if payload.endswith((".", "?", "!")) else "."
                parts.append('<span class="run %s">%s%s</span>' % (kind, inline(payload), stop))
        elif kind == "fig":
            src, alt = payload
            fig_n += 1
            name = pathlib.Path(src).name
            path = reflow(name, **REFLOW[name]) if name in REFLOW else ROOT / src
            cap = ('<figcaption><b>Fig. %d | %s.</b></figcaption>' % (fig_n, html.escape(alt))
                   if style in TWO_COL else
                   "<figcaption>%s</figcaption>" % html.escape(alt))
            parts.append('<figure class="%s"><img src="%s" alt="%s">%s</figure>'
                         % (pathlib.Path(src).stem, path.as_uri(), html.escape(alt), cap))
        elif kind == "table":
            tbl_md, tbl_title = payload
            tbl_n += 1
            cap = ""
            if style in TWO_COL:
                src = tbl_title or pending_h
                ttl = " | %s" % inline(src) if src else ""
                cap = '<div class="tcap"><b>Table %d</b>%s</div>' % (tbl_n, ttl)
            pending_h = None
            parts.append('<div class="tw">%s%s</div>'
                         % (cap, markdown.markdown(tbl_md, extensions=["tables"])))
        else:
            h = markdown.markdown(payload, extensions=["tables"])
            if in_refs:
                parts.append('<div class="refs">%s</div>' % h)
                continue
            if style in TWO_COL:
                h = unlist(h)
                if parts and parts[-1].startswith('<span class="run'):
                    run = parts.pop()
                    h, n = re.subn(r"^\s*<p[^>]*>", lambda m: m.group(0).lstrip() + run,
                                   h, count=1)
                    if not n:            # no paragraph to run into: never drop the heading
                        h = '<p>%s</p>%s' % (run, h)
            parts.append(h)

    abstract = inline(re.sub(r"^- ", "", abstract_md, flags=re.M).replace("\n", " ")
                      ) if style in TWO_COL else markdown.markdown(abstract_md)
    if style in TWO_COL:
        abstract = re.sub(r"\s{2,}", " ", abstract)

    body = "\n".join(parts)
    body = body.replace("&lt; ", "&lt;&nbsp;").replace("≤ ", "≤&nbsp;")
    head = HEAD[style].format(
        title=html.escape(title), authors=html.escape(authors), byline=html.escape(affil),
        note='<p class="note">%s</p>' % html.escape(note) if note else "",
        abstract=abstract, red=RED, running=html.escape(title.split(" in ")[0].upper()))
    return "<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"utf-8\">" \
           "<title>%s</title>%s</head><body>%s%s</body></html>" % (
               html.escape(title), STYLE[style], head, body)


# ---------------------------------------------------------------- styles

PAPER_HEAD = """
<h1>{title}</h1>
<p class="authors">{authors}</p>
<p class="affil">{byline}</p>
{note}
<div class="abstract"><b>Abstract</b>&ensp;{abstract}</div>
<div class="cols">
"""

PAPER_CSS = """
@page {{
  size: A4; margin: 19mm 17mm 18mm 17mm;
  @top-left {{ content: "{running}"; font-family: "Segoe UI", Arial, sans-serif;
    font-size: 7.4pt; letter-spacing: .07em; color: #666; }}
  @bottom-center {{ content: counter(page); font-family: "Segoe UI", Arial, sans-serif;
    font-size: 8.4pt; color: #444; }}
}}
@page :first {{ @top-left {{ content: none; }} }}
html {{ font-size: 9.2pt; }}
body {{ margin: 0; color: #000; font-family: "Minion Pro", Cambria, Georgia, serif;
  line-height: 1.28; -webkit-print-color-adjust: exact; print-color-adjust: exact; }}
h1 {{ font-family: "Segoe UI", Arial, sans-serif; font-weight: 700; font-size: 20pt;
  line-height: 1.16; letter-spacing: -.008em; margin: 0 0 9pt; color: #111; }}
.authors {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 10.6pt; font-weight: 600;
  margin: 0 0 2pt; color: #111; text-indent: 0; }}
.affil {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 8.6pt; font-style: italic;
  color: #444; margin: 0 0 11pt; text-indent: 0; }}
.affil:has(+ .note) {{ margin-bottom: 1.5pt; }}
.note {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 8.2pt; color: #555;
  margin: 0 0 11pt; text-indent: 0; }}
.abstract {{ font-size: 9.3pt; line-height: 1.34; text-align: justify; hyphens: auto;
  margin: 0 0 13pt; padding: 7pt 0 8pt; border-top: .9pt solid #222;
  border-bottom: .9pt solid #222; }}
.cols {{ column-count: 2; column-gap: 6.5mm; }}
p {{ margin: 0; text-align: justify; hyphens: auto; text-indent: 1.05em; orphans: 2; widows: 2; }}
.cols > p:first-of-type {{ text-indent: 0; }}
h2.div, h2 {{ column-span: all; font-family: "Segoe UI", Arial, sans-serif; font-size: 11.6pt;
  font-weight: 700; color: #111; margin: 12pt 0 3pt; break-after: avoid; }}
h2.div + *, h2 + * {{ text-indent: 0; }}
span.run {{ font-weight: 700; }}
span.run::after {{ content: "\\2002"; }}
span.run.h3 {{ font-weight: 400; font-style: italic; }}
p:has(> span.run) {{ text-indent: 0; margin-top: 5.5pt; break-after: avoid; }}
p:has(> span.run.h3) {{ margin-top: 6.5pt; }}
code {{ font-family: Consolas, monospace; font-size: .86em; }}
.refs ol {{ font-size: 7.9pt; line-height: 1.3; margin: 2pt 0 0; padding-left: 1.45em; }}
.refs li {{ margin: 0 0 2.6pt; text-align: left; hyphens: none; }}
figure {{ column-span: all; margin: 9pt 0 11pt; text-align: center; break-inside: avoid; }}
figure img {{ max-width: 100%; max-height: 3.2in; }}
/* grids and 2 x 2 re-flows need the height, or their panel labels fall below about 5 pt */
figure.shm_vs_response img, figure.milo_scVI img, figure.mrvi_dist_pcoa img,
figure.ccc_b_interactions img, figure.gene_set_scores img {{ max-height: 4.7in; }}
figcaption {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 7.7pt; line-height: 1.3;
  color: #111; text-align: left; margin-top: 4pt; }}
/* every table here is short, so keep each whole rather than split one over two pages */
.tw {{ column-span: all; break-inside: avoid; margin: 8pt 0 10pt; }}
.tcap {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 8.2pt; margin-bottom: 3pt;
  color: #111; }}
table {{ border-collapse: collapse; width: 100%; font-family: "Segoe UI", Arial, sans-serif;
  font-size: 7.7pt; line-height: 1.25; }}
thead {{ display: table-header-group; }}
thead th {{ border-top: 1.1pt solid #111; border-bottom: .6pt solid #111; font-weight: 600;
  text-align: left; padding: 3pt 5pt 3pt 0; }}
tbody td {{ border-bottom: .35pt solid #bbb; padding: 2.6pt 5pt 2.6pt 0; vertical-align: top; }}
tbody tr:last-child td {{ border-bottom: 1.1pt solid #111; }}
sup {{ font-size: .72em; line-height: 0; vertical-align: .42em; }}
"""

NATURE_HEAD = """
<div class="masthead"><span class="kicker">REANALYSIS</span><span class="src">GSE247531</span></div>
<h1>{title}</h1>
<p class="authors">{authors}</p>
<p class="affil">{byline}</p>
{note}
<p class="abstract">{abstract}</p>
<div class="cols">
"""

PLAIN_HEAD = """<h1>{title}</h1><p class="authors">{authors} {byline}</p>{note}{abstract}"""

NATURE_CSS = """
@page {{
  size: A4; margin: 17mm 15mm 16mm 15mm;
  @top-left {{ content: "REANALYSIS"; font-family: "Segoe UI", Arial, sans-serif;
    font-size: 8pt; font-weight: 700; letter-spacing: .04em; color: {red}; }}
  @top-right {{ content: "{running}"; font-family: "Segoe UI", Arial, sans-serif;
    font-size: 8pt; font-weight: 700; letter-spacing: .04em; color: {red}; }}
  @bottom-left {{ content: "{running} | GSE247531 | {authors_upper}";
    font-family: "Segoe UI", Arial, sans-serif; font-size: 7pt; font-weight: 700;
    letter-spacing: .03em; color: {red}; }}
  @bottom-right {{ content: counter(page); font-family: "Segoe UI", Arial, sans-serif;
    font-size: 8pt; font-weight: 700; color: #111; }}
}}
@page :first {{ @top-left {{ content: none; }} @top-right {{ content: none; }} }}
html {{ font-size: 9.1pt; }}
body {{ margin: 0; color: #000; font-family: "Minion Pro", Cambria, Georgia, serif;
  line-height: 1.26; -webkit-print-color-adjust: exact; print-color-adjust: exact; }}
.masthead {{ background: {red}; color: #fff; display: flex; justify-content: space-between;
  align-items: baseline; padding: 5pt 9pt 6pt; margin: -4mm 0 10pt; }}
.masthead .kicker {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 16pt;
  font-weight: 700; letter-spacing: .01em; }}
.masthead .src {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 8.5pt;
  font-weight: 700; letter-spacing: .03em; }}
h1 {{ font-family: "Segoe UI Light", "Segoe UI", Arial, sans-serif; font-weight: 600;
  font-size: 25pt; line-height: 1.1; letter-spacing: -.012em; margin: 0 0 11pt; color: #111; }}
.authors {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 12pt; font-weight: 600;
  margin: 0 0 3pt; color: #111; }}
.affil {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 8.2pt; color: #333;
  margin: 0 0 11pt; }}
.affil:has(+ .note) {{ margin-bottom: 2pt; }}
.note {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 8.2pt; color: #555;
  margin: 0 0 11pt; }}
.affil code {{ font-size: .95em; }}
.abstract {{ font-weight: 700; font-size: 9.4pt; line-height: 1.32; text-align: justify;
  hyphens: auto; margin: 0 0 13pt; }}
.cols {{ column-count: 2; column-gap: 6mm; }}
p {{ margin: 0; text-align: justify; hyphens: auto; text-indent: 1.05em; orphans: 2; widows: 2; }}
.cols > p:first-of-type {{ text-indent: 0; }}
h2.div {{ column-span: all; font-family: "Segoe UI", Arial, sans-serif; font-size: 12.5pt;
  font-weight: 600; color: #111; margin: 11pt 0 3pt; break-after: avoid; }}
h2.div + * {{ text-indent: 0; }}
span.run {{ font-weight: 700; }}
span.run::after {{ content: "\\2002"; }}
span.run.h3 {{ font-weight: 400; font-style: italic; }}
p:has(> span.run) {{ text-indent: 0; margin-top: 5pt; break-after: avoid; }}
p:has(> span.run.h3) {{ margin-top: 6pt; }}
code {{ font-family: Consolas, monospace; font-size: .86em; }}
em {{ font-style: italic; }}
figure {{ column-span: all; margin: 9pt 0 11pt; text-align: center; break-inside: avoid; }}
figure img {{ max-width: 100%; max-height: 3.2in; }}
/* grids and 2 x 2 re-flows need the height, or their panel labels fall below about 5 pt */
figure.shm_vs_response img, figure.milo_scVI img, figure.mrvi_dist_pcoa img,
figure.ccc_b_interactions img, figure.gene_set_scores img {{ max-height: 4.7in; }}
figcaption {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 7.7pt; line-height: 1.3;
  color: #111; text-align: left; margin-top: 4pt; }}
/* every table here is short, so keep each whole rather than split one over two pages */
.tw {{ column-span: all; break-inside: avoid; margin: 8pt 0 10pt; }}
.tcap {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 8.2pt; margin-bottom: 3pt;
  color: #111; }}
table {{ border-collapse: collapse; width: 100%; font-family: "Segoe UI", Arial, sans-serif;
  font-size: 7.7pt; line-height: 1.25; }}
thead {{ display: table-header-group; }}
thead th {{ border-top: 1.1pt solid #111; border-bottom: .6pt solid #111; font-weight: 600;
  text-align: left; padding: 3pt 5pt 3pt 0; }}
tbody td {{ border-bottom: .35pt solid #bbb; padding: 2.6pt 5pt 2.6pt 0; vertical-align: top; }}
tbody tr:last-child td {{ border-bottom: 1.1pt solid #111; }}
.refs ol {{ font-size: 7.9pt; line-height: 1.3; margin: 2pt 0 0; padding-left: 1.45em; }}
.refs li {{ margin: 0 0 2.6pt; text-align: left; hyphens: none; }}
h2 {{ column-span: all; font-family: "Segoe UI", Arial, sans-serif; font-size: 12.5pt;
  font-weight: 600; margin: 11pt 0 3pt; break-after: avoid; }}
sup {{ font-size: .72em; line-height: 0; vertical-align: .42em; }}
"""

PLAIN_CSS = """
@page {{ size: Letter; margin: .75in .7in .8in .7in;
  @bottom-center {{ content: counter(page) " / " counter(pages);
    font-family: "Segoe UI", sans-serif; font-size: 8.5pt; color: #80868b; }} }}
html {{ font-size: 10.3pt; }}
body {{ margin: 0; color: #1b1b1b; font-family: Cambria, Georgia, serif; line-height: 1.4;
  -webkit-print-color-adjust: exact; print-color-adjust: exact; }}
h1, h2, h3 {{ font-family: "Segoe UI", Arial, sans-serif; color: #111; break-after: avoid; }}
h1 {{ font-size: 18.5pt; line-height: 1.2; margin: 0 0 6pt; font-weight: 600; }}
h2 {{ font-size: 13.3pt; font-weight: 600; margin: 19pt 0 6pt; padding-bottom: 3pt;
  border-bottom: .75pt solid #c9cdd2; }}
h3 {{ font-size: 11.2pt; font-weight: 600; margin: 13pt 0 5pt; }}
.authors {{ color: #5f6368; font-size: 9.8pt; margin: 0 0 11pt; }}
.authors:has(+ .note) {{ margin-bottom: 2pt; }}
.note {{ color: #5f6368; font-size: 9.2pt; margin: 0 0 11pt; }}
p {{ margin: 5pt 0 7pt; orphans: 3; widows: 3; }}
ul {{ margin: 4pt 0 9pt; padding-left: 1.15em; }}
li {{ margin: 0 0 3.5pt; }}
code {{ font-family: Consolas, monospace; font-size: .86em; background: #f1f3f4;
  padding: .5pt 2.5pt; border-radius: 2pt; }}
table {{ border-collapse: collapse; width: 100%; margin: 8pt 0 10pt; break-inside: avoid;
  font-family: Calibri, "Segoe UI", sans-serif; font-size: 8.9pt; line-height: 1.3; }}
th {{ background: #eef1f4; font-weight: 600; text-align: left; }}
th, td {{ border: .6pt solid #c9cdd2; padding: 3pt 5pt; vertical-align: top; }}
figure {{ margin: 9pt 0 11pt; text-align: center; break-inside: avoid; }}
figure img {{ max-width: 100%; max-height: 4.6in; }}
figure.shm_vs_response img, figure.milo_scVI img {{ max-height: 5.9in; }}
figcaption {{ font-family: "Segoe UI", sans-serif; font-size: 8.3pt; color: #5f6368;
  margin-top: 3pt; }}
.tw {{ break-inside: avoid; }}
"""

CSS = {"paper": PAPER_CSS, "nature": NATURE_CSS, "plain": PLAIN_CSS}
HEAD = {"paper": PAPER_HEAD, "nature": NATURE_HEAD, "plain": PLAIN_HEAD}
STYLE = dict.fromkeys(CSS, "<style>%s</style>")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--style", choices=list(CSS), default="paper")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    byline = MD.read_text(encoding="utf8").split("\n")[2].strip()
    surnames = ", ".join(a.strip().split()[-1] for a in byline.split(",")).upper()
    css = CSS[args.style].format(
        authors_upper=surnames, red=RED, running=re.sub(r"[^A-Za-z -]", "",
                                MD.read_text(encoding="utf8").split("\n")[0]
                                .lstrip("# ").split(" in ")[0]).upper())
    STYLE[args.style] = "<style>%s</style>" % css
    doc = render(args.style)

    out = pathlib.Path(args.out) if args.out else ROOT / "REPORT.pdf"
    with tempfile.TemporaryDirectory() as tmp:
        src = pathlib.Path(tmp) / "report.html"
        src.write_text(doc, encoding="utf8")
        subprocess.run([chrome(), "--headless=new", "--disable-gpu", "--no-first-run",
                        "--no-default-browser-check", "--no-pdf-header-footer",
                        "--user-data-dir=%s" % (pathlib.Path(tmp) / "profile"),
                        "--print-to-pdf=%s" % out, src.as_uri()],
                       check=True, capture_output=True)
    print("%s  %.1f MB  (%s style)" % (out, out.stat().st_size / 1e6, args.style))


if __name__ == "__main__":
    main()
