#!/usr/bin/env python3
"""Build the workflow documentation PDF (English, for a non-specialist reader)."""

from reportlab.lib import colors
from reportlab.lib.enums import TA_JUSTIFY
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (BaseDocTemplate, Frame, KeepTogether, PageBreak,
                               PageTemplate, Paragraph, Spacer, Table, TableStyle)

OUT = "/mnt/user-data/outputs/workflow_en.pdf"

FONT_DIR = "/usr/share/fonts/truetype/dejavu"
pdfmetrics.registerFont(TTFont("DJV", f"{FONT_DIR}/DejaVuSans.ttf"))
pdfmetrics.registerFont(TTFont("DJV-B", f"{FONT_DIR}/DejaVuSans-Bold.ttf"))
pdfmetrics.registerFont(TTFont("DJV-M", f"{FONT_DIR}/DejaVuSansMono.ttf"))
pdfmetrics.registerFont(TTFont("DJV-I", f"{FONT_DIR}/DejaVuSans-Oblique.ttf"))
pdfmetrics.registerFontFamily("DJV", normal="DJV", bold="DJV-B",
                              italic="DJV-I", boldItalic="DJV-B")

INK = colors.HexColor("#1a1a1a")
MUTED = colors.HexColor("#5b6470")
ACCENT = colors.HexColor("#0f5c6b")
RULE = colors.HexColor("#c9d1d6")
BOXBG = colors.HexColor("#f2f5f6")
WARNBG = colors.HexColor("#fdf3e7")

ss = getSampleStyleSheet()
S = {
    "title": ParagraphStyle("t", parent=ss["Title"], fontName="DJV-B", fontSize=19,
                            leading=24, textColor=ACCENT, alignment=0, spaceAfter=2),
    "sub": ParagraphStyle("s", fontName="DJV", fontSize=10, leading=14,
                          textColor=MUTED, spaceAfter=14),
    "h1": ParagraphStyle("h1", fontName="DJV-B", fontSize=13, leading=17,
                         textColor=ACCENT, spaceBefore=12, spaceAfter=5),
    "h2": ParagraphStyle("h2", fontName="DJV-B", fontSize=10.5, leading=14,
                         textColor=INK, spaceBefore=10, spaceAfter=4),
    "body": ParagraphStyle("b", fontName="DJV", fontSize=9.5, leading=14,
                           textColor=INK, alignment=TA_JUSTIFY, spaceAfter=5),
    "small": ParagraphStyle("sm", fontName="DJV", fontSize=8.3, leading=12,
                            textColor=MUTED, spaceAfter=4),
    "cell": ParagraphStyle("c", fontName="DJV", fontSize=8.3, leading=11.5,
                           textColor=INK),
    "cellb": ParagraphStyle("cb", fontName="DJV-B", fontSize=8.3, leading=11.5,
                            textColor=INK),
    "mono": ParagraphStyle("m", fontName="DJV-M", fontSize=8, leading=11.5,
                           textColor=INK),
}


def para(t, s="body"):
    return Paragraph(t, S[s])


def datatable(header, rows, widths):
    data = [[Paragraph(h, S["cellb"]) for h in header]]
    data += [[Paragraph(c, S["cell"]) for c in r] for r in rows]
    t = Table(data, colWidths=widths, repeatRows=1)
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), BOXBG),
        ("LINEBELOW", (0, 0), (-1, 0), 0.8, ACCENT),
        ("LINEBELOW", (0, 1), (-1, -2), 0.3, RULE),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
        ("LEFTPADDING", (0, 0), (-1, -1), 6),
        ("RIGHTPADDING", (0, 0), (-1, -1), 6),
    ]))
    return t


def callout(title, body, bg=BOXBG, bar=ACCENT):
    inner = [[Paragraph(f"<b>{title}</b>", S["cell"])],
             [Paragraph(body, S["cell"])]]
    t = Table(inner, colWidths=[153 * mm])
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), bg),
        ("LINEBEFORE", (0, 0), (0, -1), 2.5, bar),
        ("LEFTPADDING", (0, 0), (-1, -1), 8),
        ("RIGHTPADDING", (0, 0), (-1, -1), 8),
        ("TOPPADDING", (0, 0), (-1, 0), 7),
        ("BOTTOMPADDING", (0, -1), (-1, -1), 7),
        ("BOTTOMPADDING", (0, 0), (-1, 0), 2),
        ("TOPPADDING", (0, -1), (-1, -1), 0),
    ]))
    return KeepTogether(t)


def monobox(lines):
    rows = [[Paragraph(ln.replace(" ", "&nbsp;"), S["mono"])] for ln in lines]
    t = Table(rows, colWidths=[153 * mm])
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), colors.HexColor("#eef2f3")),
        ("BOX", (0, 0), (-1, -1), 0.4, RULE),
        ("LEFTPADDING", (0, 0), (-1, -1), 8),
        ("TOPPADDING", (0, 0), (-1, -1), 1),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 1),
    ]))
    return t


def stage(num, title, what, detail):
    n = Paragraph(f'<font color="white" size="13"><b>{num}</b></font>', S["cell"])
    body = Table([[Paragraph(f"<b>{title}</b>", S["cell"])],
                  [Paragraph(what, S["cell"])],
                  [Paragraph(detail, S["small"])]], colWidths=[137 * mm])
    body.setStyle(TableStyle([("LEFTPADDING", (0, 0), (-1, -1), 0),
                              ("RIGHTPADDING", (0, 0), (-1, -1), 0),
                              ("TOPPADDING", (0, 0), (-1, -1), 1),
                              ("BOTTOMPADDING", (0, 0), (-1, -1), 1)]))
    t = Table([[n, body]], colWidths=[10 * mm, 143 * mm])
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (0, 0), ACCENT),
        ("BACKGROUND", (1, 0), (1, 0), BOXBG),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("ALIGN", (0, 0), (0, 0), "CENTER"),
        ("LEFTPADDING", (1, 0), (1, 0), 8),
        ("RIGHTPADDING", (1, 0), (1, 0), 8),
        ("TOPPADDING", (0, 0), (-1, -1), 6),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
    ]))
    return KeepTogether(t)


def arrow():
    t = Table([[Paragraph('<font color="#0f5c6b" size="11">▼</font>', S["cell"])]],
              colWidths=[153 * mm])
    t.setStyle(TableStyle([("ALIGN", (0, 0), (-1, -1), "CENTER"),
                           ("TOPPADDING", (0, 0), (-1, -1), 2),
                           ("BOTTOMPADDING", (0, 0), (-1, -1), 2)]))
    return t


def footer(canvas, doc):
    canvas.saveState()
    canvas.setStrokeColor(RULE)
    canvas.setLineWidth(0.4)
    canvas.line(28 * mm, 15 * mm, 182 * mm, 15 * mm)
    canvas.setFont("DJV", 7.5)
    canvas.setFillColor(MUTED)
    canvas.drawString(28 * mm, 10.5 * mm,
                      "BOLDprovenance — how the analysis works")
    canvas.drawRightString(182 * mm, 10.5 * mm, f"page {doc.page}")
    canvas.restoreState()


story = []
A = story.append

# ---------------------------------------------------------------- page 1
A(para("How the analysis works", "title"))
A(para("Measuring how much of one DNA barcode archive is also held by the "
       "other — and how much a second query really adds.", "sub"))

A(para("The question, in one page", "h1"))
A(para(
    "Anyone building a library of reference DNA sequences for a group of "
    "organisms queries two public archives: BOLD, built around specimens, and "
    "INSDC, the international sequence archive whose best-known member is "
    "GenBank. Querying both feels like consulting two independent authorities."))
A(para(
    "It usually is not. The two archives exchange content in both directions. "
    "BOLD imports sequences from INSDC; sequences generated in BOLD are "
    "deposited into INSDC. A record retrieved twice is not two pieces of "
    "evidence, and where the archives agree, the agreement may be an echo "
    "rather than a second opinion."))
A(para(
    "This analysis measures the overlap directly. For every taxonomic group it "
    "sorts every record into three states and reports how many fall into each. "
    "The result tells a compiler what the second query is actually worth."))

A(Spacer(1, 4))
A(callout(
    "The three states",
    "<b>Imported</b> — the record came into BOLD from INSDC. "
    "<b>Deposited</b> — the record was produced within BOLD and a copy was "
    "lodged in INSDC. <b>Exclusive</b> — the record exists in BOLD only. "
    "The first two together are the <i>shared</i> fraction: the part that is "
    "held twice. The third is what a BOLD query adds to someone who has "
    "already queried INSDC."))

A(para("What it reads", "h1"))
A(para(
    "One file, and nothing else. There are no live queries, no accounts and no "
    "rate limits."))
A(Spacer(1, 2))
A(datatable(
    ["Input", "What it is", "Why this one"],
    [["<b>BOLD Public<br/>Data Package</b>",
      "A complete quarterly snapshot of the archive, published by BOLD in "
      "columnar (Parquet) format, roughly 24 million records.",
      "Each historical package carries a permanent identifier, so every figure "
      "can be recomputed years later from the same file. A live interface "
      "changes weekly and cannot be cited."],
     ["<b>Its provenance<br/>fields</b>",
      "Each record names the institution holding it, and carries an INSDC "
      "accession number when one exists.",
      "INSDC never has to be queried: BOLD's own records state where they came "
      "from and whether a copy was lodged elsewhere."]],
    [32 * mm, 58 * mm, 63 * mm]))

A(Spacer(1, 4))
A(callout(
    "Why the snapshot rather than the live archive",
    "An earlier version of this work queried both archives through their web "
    "interfaces. It was rate-limited twice in one day, returned figures that "
    "changed between runs, and could not give a reviewer a fixed target to "
    "check. Working from a dated, citable file removed all three problems at "
    "once and made the analysis faster.",
    bg=WARNBG, bar=colors.HexColor("#c47f28")))

A(PageBreak())

# ---------------------------------------------------------------- page 2
A(para("The five stages", "h1"))
A(Spacer(1, 3))

A(stage("1", "Obtain a snapshot",
        "The only manual step.",
        "A historical data package is downloaded once from BOLD and its "
        "permanent identifier recorded. Nothing else enters the analysis."))
A(arrow())
A(stage("2", "Classify every record",
        "Each of the 24 million records is sorted into one of the three states.",
        "The file is read column by column, so the DNA sequences themselves — "
        "which account for almost all the bytes — are never loaded. Only the "
        "institution, the accession, the marker and the taxonomic names are "
        "examined."))
A(arrow())
A(stage("3", "Aggregate by taxon",
        "Counts are totalled at phylum, class and order.",
        "Every group with at least a thousand records is reported. This is a "
        "census, not a sample: no species are selected, so no selection can "
        "bias the outcome."))
A(arrow())
A(stage("4", "Audit the criterion",
        "The rule used to decide provenance is itself tested.",
        "Records are cross-tabulated by two candidate rules and checked against "
        "whether they carry an accession number. The audit is what justifies "
        "the rule adopted, and it caused the stricter of the two to be chosen."))
A(arrow())
A(stage("5", "Report, and test what is reported",
        "Tables for every taxon, plus a check against a statistical trap.",
        "Where an apparent relationship is found between two quantities that "
        "share a denominator, a simulation determines whether the arithmetic "
        "alone could have produced it. In this study one such relationship was "
        "found, tested, and rejected."))

A(Spacer(1, 8))
A(callout(
    "A concrete example of what stage 4 is for",
    "BOLD gives ingested records an identifier beginning with GB, which looks "
    "like a reliable marker of imported material. It is not: some records begin "
    "with those letters simply because they belong to a project whose code does. "
    "Treating the prefix as decisive would have inflated every figure in this "
    "study by roughly a percentage point, and would have produced more imported "
    "records than the archive itself reports. The audit made the difference "
    "visible; a test now prevents the mistake from returning."))

A(PageBreak())

# ---------------------------------------------------------------- page 3
A(para("What the operator supplies", "h1"))
A(para(
    "The procedure is designed to leave no discretionary choices during "
    "execution. Everything that affects the result is fixed in the command and "
    "recorded in the output."))
A(Spacer(1, 2))
A(datatable(
    ["Setting", "Meaning", "Typical value"],
    [["data package", "Which snapshot to analyse.",
      "the file downloaded<br/>in stage 1"],
     ["ranks", "Which taxonomic levels to total.", "phylum, class, order"],
     ["minimum records",
      "Groups below this are omitted, since a percentage computed on a handful "
      "of records is noise.", "1,000"],
     ["COI only",
      "Optional. Restricts the count to the standard animal barcode marker, "
      "for comparison with published figures.", "off by default"]],
    [30 * mm, 78 * mm, 45 * mm]))

A(para("How it is run", "h2"))
A(monobox([
    "python bidirectional.py \\",
    "    --package BOLD_Public.30-Jun-2026.parquet \\",
    "    --out bidirectional.csv",
]))
A(para(
    "A few minutes on an ordinary laptop. No laboratory work is involved and no "
    "new database is created; the analysis only counts what is already public.",
    "small"))

A(para("What comes out", "h1"))
A(para("One row per taxonomic group. The columns that matter:"))
A(Spacer(1, 2))
A(datatable(
    ["Measure", "What it says", "How to read it"],
    [["shared fraction",
      "Records also present in the other archive.",
      "The part held twice. Median across classes: 79%."],
     ["exclusive fraction",
      "Records found only in BOLD.",
      "What a BOLD query adds to someone who already has INSDC. Median: 21%."],
     ["imported / deposited",
      "Which direction the shared records travelled.",
      "Groups with a dominant sequencing centre tend to export; those without "
      "tend to import."],
     ["largest contributor",
      "Share of the group's records held by its biggest native contributor.",
      "Descriptive only. It is <b>not</b> a predictor — see below."]],
    [33 * mm, 57 * mm, 63 * mm]))

A(Spacer(1, 5))
A(callout(
    "What this analysis does not do",
    "It does not identify species, judge whether a record is correct, or say "
    "which of two conflicting records to believe. It counts how many records "
    "are independent, and stops there. In particular it offers <b>no "
    "explanation</b> of why the overlap varies between groups: an apparent "
    "explanation was found, tested against a simulation, and discarded because "
    "the arithmetic of the measurement could have produced it on its own. That "
    "negative result is reported alongside the counts rather than omitted.",
    bg=WARNBG, bar=colors.HexColor("#c47f28")))

doc = BaseDocTemplate(OUT, pagesize=A4,
                      leftMargin=28 * mm, rightMargin=28 * mm,
                      topMargin=20 * mm, bottomMargin=22 * mm,
                      title="BOLDprovenance — how the analysis works",
                      author="F. P. Patti")
frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="n")
doc.addPageTemplates([PageTemplate(id="all", frames=[frame], onPage=footer)])
doc.build(story)
print("written:", OUT)
