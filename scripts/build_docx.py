#!/usr/bin/env python3
"""build_docx.py — submission DOCX'ini HTML master'ından üretir.

HTML -> DOCX pandoc ile çevrilir, ardından python-docx ile baskı politikası
uygulanır: A4, 16/14 mm marj, Times New Roman 11 pt, CSS line-height 1.6'ya
birebir karşılık gelen "exact" satır aralığı, 11 pt paragraf aralığı,
h2 bölüm başları için sayfa sonu (Abstract hariç), tablo ızgarası + CSS hücre
dolgusu, GATE kutularının gölgesi, PASS/FAIL renkleri ve "Page X of Y" altbilgi.

Kullanım:
  cd <proje> && python pipeline/build_docx.py [cikti.docx]
  (python-docx ve pandoc gerekir)
Varsayılan çıktı: submission/AG-SEPSIS_Manuscript.docx

Script iki yerleşimde de çalışır: proje deposunda `pipeline/build_docx.py` ve
paket içinde `submission/scripts/build_docx.py`; HTML/DOCX/figörlerin bulunduğu
klasör, bu dosyanın konumundan yukarı doğru aranarak bulunur.
"""

import os
import re
import html
import subprocess
import sys
import tempfile

from docx import Document
from docx.shared import Cm, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.style import WD_STYLE_TYPE
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

# paket klasörü: bu dosyanın konumundan yukarı doğru aranır
# (proje deposunda <proje>/submission, pakette script'in kendi klasörü)
HERE = os.path.dirname(os.path.abspath(__file__))
PKG = None
for up in (os.path.dirname(HERE), os.path.dirname(os.path.dirname(HERE))):
    for cand in (up, os.path.join(up, "submission")):
        if os.path.isfile(os.path.join(cand, "AG-SEPSIS_Manuscript.html")):
            PKG = cand
            break
    if PKG:
        break
if PKG is None:
    PKG = os.path.join(os.path.dirname(HERE), "submission")

SRC = os.path.join(PKG, "AG-SEPSIS_Manuscript.html")
OUT = (sys.argv[1] if len(sys.argv) > 1
       else os.path.join(PKG, "AG-SEPSIS_Manuscript.docx"))

tmp_fd, TMP = tempfile.mkstemp(suffix=".docx")
os.close(tmp_fd)
try:
    subprocess.run(["pandoc", SRC, "-f", "html", "-t", "docx", "-o", TMP,
                    "--resource-path", PKG], check=True)
    doc = Document(TMP)
finally:
    os.unlink(TMP)

# ---------------------------------------------------------------- page setup
for s in doc.sections:
    s.page_width, s.page_height = Cm(21.0), Cm(29.7)
    s.top_margin = s.bottom_margin = Cm(1.6)
    s.left_margin = s.right_margin = Cm(1.4)

def set_font(style, size=None, bold=None):
    f = style.font
    f.name = "Times New Roman"
    if size:
        f.size = Pt(size)
    if bold is not None:
        f.bold = bold
    rpr = style.element.get_or_add_rPr()
    rf = rpr.find(qn("w:rFonts"))
    if rf is None:
        rf = OxmlElement("w:rFonts"); rpr.append(rf)
    for a in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rf.set(qn(a), "Times New Roman")

for st in doc.styles:
    if st.type == WD_STYLE_TYPE.PARAGRAPH:
        set_font(st)
set_font(doc.styles["Normal"], 11)
# CSS print policy: line-height 1.6 (17.6 pt on 11 pt body text)
for name, size in (("Heading 1", 16), ("Heading 2", 13), ("Heading 3", 11.5), ("Title", 16)):
    if name in [s.name for s in doc.styles]:
        set_font(doc.styles[name], size, True)

# ------------------------------------------------- section breaks (h2 pages)
# print CSS: h2 { break-before: page } -- every top-level section starts a new page,
# except the first (Abstract). This is what drives the PDF's page count.
# print CSS: `.abstract-box h2, #introduction` keep the Abstract and the
# Introduction on the title/abstract pages; every other h2 starts a page.
# Matching that rule is what keeps Word and the PDF on the same page count.
NO_BREAK_H2 = ("Abstract", "1. Introduction")
for p in doc.paragraphs:
    if p.style.name == "Heading 2" and p.text.strip() not in NO_BREAK_H2:
        p.paragraph_format.page_break_before = True

# ------------------------------------------------------------ xml ordering
PPR_ORDER = ["pStyle", "keepNext", "keepLines", "pageBreakBefore", "framePr",
             "widowControl", "numPr", "suppressLineNumbers", "pBdr", "shd",
             "tabs", "suppressAutoHyphens", "kinsoku", "wordWrap", "overflowPunct",
             "topLinePunct", "autoSpaceDE", "autoSpaceDN", "bidi", "adjustRightInd",
             "snapToGrid", "spacing", "ind", "contextualSpacing", "mirrorIndents",
             "suppressOverlap", "jc", "textDirection", "textAlignment",
             "textboxTightWrap", "outlineLvl", "divId", "cnfStyle", "rPr",
             "sectPr", "pPrChange"]
TBLPR_ORDER = ["tblStyle", "tblpPr", "tblOverlap", "bidiVisual",
               "tblStyleRowBandSize", "tblStyleColBandSize", "tblW", "jc",
               "tblCellSpacing", "tblInd", "tblBorders", "shd", "tblLayout",
               "tblCellMar", "tblLook", "tblCaption", "tblDescription"]

def insert_ordered(parent, child, order):
    tag = child.tag.split("}")[1]
    idx = order.index(tag)
    for existing in list(parent):
        etag = existing.tag.split("}")[1]
        if etag in order and order.index(etag) > idx:
            existing.addprevious(child)
            return
    parent.append(child)

# --------------------------------------------------------------- gate boxes
def norm(t):
    return "".join(html.unescape(t).split())

src_html = open(SRC, encoding="utf-8").read()
boxes = []
for m in re.finditer(r'<div class="(negative-result|highlight-result)">', src_html):
    start = m.end()
    ends = [i for i in (src_html.find("</div>", start), src_html.find("<h3", start)) if i != -1]
    chunk = src_html[start:min(ends)]
    chunk = re.sub(r"<[^>]+>", " ", chunk)
    text = norm(chunk)
    if text:
        boxes.append((m.group(1), text))

COLOURS = {"negative-result": ("FFF3E0", "FF9800"), "highlight-result": ("E8F5E9", "4CAF50")}

paras = doc.paragraphs
cursor = 0
shaded = 0
for kind, box_text in boxes:
    fill, border = COLOURS[kind]
    head = box_text[:40]
    start = None
    for i in range(cursor, len(paras)):
        if norm(paras[i].text).startswith(head):
            start = i
            break
    if start is None:
        print("!! box not found:", head[:50])
        continue
    acc, idx = "", start
    while idx < len(paras):
        p = paras[idx]
        if idx > start and p.style.name.startswith("Heading"):
            break
        ptxt = norm(p.text)
        if idx > start and not ptxt:
            break
        acc += ptxt
        ppr = p._p.get_or_add_pPr()
        sh = OxmlElement("w:shd")
        sh.set(qn("w:val"), "clear"); sh.set(qn("w:color"), "auto"); sh.set(qn("w:fill"), fill)
        insert_ordered(ppr, sh, PPR_ORDER)
        bdr = OxmlElement("w:pBdr")
        left = OxmlElement("w:left")
        left.set(qn("w:val"), "single"); left.set(qn("w:sz"), "24")
        left.set(qn("w:space"), "6"); left.set(qn("w:color"), border)
        bdr.append(left)
        insert_ordered(ppr, bdr, PPR_ORDER)
        shaded += 1
        idx += 1
        if len(acc) >= len(box_text) - 1:
            break
    covered = len(acc) / max(len(box_text), 1)
    if covered < 0.95:
        print(f"!! box coverage {covered:.0%}: {head[:40]}")
    cursor = idx
print("boxes:", len(boxes), "paragraphs shaded/bordered:", shaded)

# ------------------------------------------------------------------- tables
GREEN, RED = RGBColor(0x1B, 0x5E, 0x20), RGBColor(0xB0, 0x00, 0x20)
for t in doc.tables:
    tblPr = t._tbl.tblPr
    width = tblPr.find(qn("w:tblW"))
    if width is None:
        width = OxmlElement("w:tblW")
        insert_ordered(tblPr, width, TBLPR_ORDER)
    width.set(qn("w:type"), "pct"); width.set(qn("w:w"), "5000")

    borders = OxmlElement("w:tblBorders")
    for edge, sz, color in (("top", 8, "000000"), ("left", 8, "000000"),
                            ("bottom", 8, "000000"), ("right", 8, "000000"),
                            ("insideH", 4, "808080"), ("insideV", 4, "808080")):
        el = OxmlElement("w:" + edge)
        el.set(qn("w:val"), "single"); el.set(qn("w:sz"), str(sz))
        el.set(qn("w:space"), "0"); el.set(qn("w:color"), color)
        borders.append(el)
    insert_ordered(tblPr, borders, TBLPR_ORDER)

    # CSS: table td/th padding 5px 8px -> 1.3 mm vertical, 2.1 mm horizontal
    CELL_MAR = [("top", 74), ("left", 120), ("bottom", 74), ("right", 120)]
    mar = OxmlElement("w:tblCellMar")
    for edge, tw in CELL_MAR:
        el = OxmlElement("w:" + edge)
        el.set(qn("w:w"), str(tw)); el.set(qn("w:type"), "dxa")
        mar.append(el)
    insert_ordered(tblPr, mar, TBLPR_ORDER)

    for i, row in enumerate(t.rows):
        trPr = row._tr.get_or_add_trPr()
        if i == 0 and trPr.find(qn("w:tblHeader")) is None:
            trPr.append(OxmlElement("w:tblHeader"))
        if trPr.find(qn("w:cantSplit")) is None:
            trPr.append(OxmlElement("w:cantSplit"))
        for cell in row.cells:
            for p in cell.paragraphs:
                for r in p.runs:
                    r.font.size = Pt(9.5)
                    tag = r.text.strip()
                    if tag in ("PASS", "PASSED"):
                        r.font.color.rgb = GREEN; r.font.bold = True
                    elif tag in ("FAIL", "FAILED"):
                        r.font.color.rgb = RED; r.font.bold = True

# ------------------------------------------------------------------ figures
for shp in doc.inline_shapes:
    if shp.width > Cm(16.5):
        ratio = Cm(16.5) / shp.width
        shp.height = int(shp.height * ratio)
        shp.width = Cm(16.5)

# --------------------------------------------------- exact 1.6 line leading
# CSS line-height 1.6 = size x 1.6; Word's "multiple 1.6" is looser than that.
# Exact spacing is skipped for paragraphs holding figures (it would clip them).
HEAD_PT = {"Heading 1": 16, "Heading 2": 13, "Heading 3": 11.5, "Title": 16}


def line_pt(p):
    if p._p.xpath(".//w:drawing"):
        return None
    return HEAD_PT.get(p.style.name, 11) * 1.6


def apply_leading(par):
    pt = line_pt(par)
    if pt is None:
        return
    par.paragraph_format.line_spacing_rule = WD_LINE_SPACING.EXACTLY
    par.paragraph_format.line_spacing = Pt(pt)


for p in doc.paragraphs:
    apply_leading(p)
    # CSS: p { margin: 1em 0 } -> 11 pt between paragraphs (margins collapse)
    if not p.style.name.startswith(("Heading", "Title")):
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(11)
for t in doc.tables:
    for row in t.rows:
        for cell in row.cells:
            for p in cell.paragraphs:
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.space_after = Pt(0)
                p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.EXACTLY
                p.paragraph_format.line_spacing = Pt(9.5 * 1.6)

# ------------------------------------------------------------------- footer
def field(par, code):
    r = par.add_run()
    b = OxmlElement("w:fldChar"); b.set(qn("w:fldCharType"), "begin"); r._r.append(b)
    r2 = par.add_run()
    it = OxmlElement("w:instrText"); it.set(qn("xml:space"), "preserve"); it.text = code; r2._r.append(it)
    r3 = par.add_run()
    e = OxmlElement("w:fldChar"); e.set(qn("w:fldCharType"), "end"); r3._r.append(e)
    for rr in (r, r2, r3):
        rr.font.size = Pt(9); rr.font.name = "Times New Roman"

for s in doc.sections:
    fp = s.footer.paragraphs[0] if s.footer.paragraphs else s.footer.add_paragraph()
    fp.text = ""
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    fp.add_run("Page ").font.size = Pt(9)
    field(fp, " PAGE ")
    fp.add_run(" of ").font.size = Pt(9)
    field(fp, " NUMPAGES ")

# force Word to refresh PAGE/NUMPAGES on open
settings = doc.settings.element
if settings.find(qn("w:updateFields")) is None:
    uf = OxmlElement("w:updateFields"); uf.set(qn("w:val"), "true")
    settings.append(uf)

doc.save(OUT)
print("saved", OUT, os.path.getsize(OUT))
d = Document(OUT)
print("paragraphs", len(d.paragraphs), "tables", len(d.tables), "images", len(d.inline_shapes))
