"""Build the editable manuscript; numeric tables are read from figure sources."""

import csv
import re
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "results/figures"
DOCS = ROOT / "docs"
GENES = re.compile(r"\b(?:ULK1|ULK2|ATG2A|ATG2B|ATG9A|ATG9B|BECN1|BECN2|ATG16L1|ATG16L2|WIPI1|WIPI2|ARSG)\b")
CITE = re.compile(r"(?:\[\d+\])+")
REF_LABELS = {
    1: "NCBI Gene Expression Omnibus. Series GSE4290.",
    2: "NCBI Gene Expression Omnibus. Series GSE33000.",
    3: "NCBI Gene Expression Omnibus. Series GSE76894.",
    4: "NCBI Gene Expression Omnibus. Series GSE16879.",
    5: "NCBI Gene Expression Omnibus. Curated DataSet GDS1962.",
    6: "NCBI Gene Expression Omnibus. Platform GPL28718: Brainarray HGU133Plus2 Hs Entrez Gene v23.",
    7: "Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43(7):e47. doi:10.1093/nar/gkv007.",
    8: "Gravendeel LAM, Kouwenhoven MCM, Gevaert O, et al. Intrinsic gene expression profiles of gliomas are a better predictor of survival than histology. Cancer Res. 2009;69(23):9065–9072. doi:10.1158/0008-5472.CAN-09-2307.",
    9: "Keir ME, Fuh F, Ichikawa R, et al. Regulation and role of αE integrin and gut homing integrins in migration and retention of intestinal lymphocytes during inflammatory bowel disease. J Immunol. 2021;207(9):2245–2254. doi:10.4049/jimmunol.2100220.",
    10: "Argmann C, Hou R, Ungaro RC, et al. Biopsy and blood-based molecular biomarker of inflammation in IBD. Gut. 2023;72(7):1271–1287. PMID:36109152.",
    11: "NCBI Gene Expression Omnibus. Sample GSM5976650: RNA-seq processing metadata.",
    14: "Klionsky DJ, Abdel-Aziz AK, Abdelfatah S, et al. Guidelines for the use and interpretation of assays for monitoring autophagy (4th edition). Autophagy. 2021;17(1):1–382. doi:10.1080/15548627.2020.1797280.",
    15: "NCBI Gene Expression Omnibus. Series GSE16011.",
    16: "NCBI Gene Expression Omnibus. Series GSE193677.",
    17: "NCBI Gene Expression Omnibus. Series GSE179285.",
}


def rows(stem):
    with (FIG / f"{stem}_source.tsv").open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def format_probability(text):
    value = float(text)
    if value >= .001:
        return f"{value:.3g}"
    base, exponent = f"{value:.2e}".split("e")
    return base + " × 10" + str(int(exponent)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))


def add_text(paragraph, text, bibliography):
    pattern = re.compile(f"{CITE.pattern}|{GENES.pattern}")
    start = 0
    for match in pattern.finditer(text):
        paragraph.add_run(text[start:match.start()])
        token = match.group()
        if token.startswith("["):
            ids = [bibliography.setdefault(int(old), len(bibliography) + 1)
                   for old in re.findall(r"\d+", token)]
            paragraph.add_run(" [" + ", ".join(map(str, sorted(set(ids)))) + "]")
        else:
            paragraph.add_run(token).italic = True
        start = match.end()
    paragraph.add_run(text[start:])
    return paragraph


def add_table(doc, title, headers, records, widths, note, citation_order):
    p = doc.add_paragraph(title, style="Caption")
    p.paragraph_format.keep_with_next = True
    t = doc.add_table(rows=1, cols=len(headers))
    t.style = "Table Grid"
    t.autofit = False
    for col, width in zip(t.columns, widths):
        col.width = Inches(width)
    for i, record in enumerate([headers, *records]):
        row = t.rows[0] if not i else t.add_row()
        props = row._tr.get_or_add_trPr()
        props.append(OxmlElement("w:cantSplit"))
        if not i:
            props.append(OxmlElement("w:tblHeader"))
        for cell, value, width in zip(row.cells, record, widths):
            cell.width = Inches(width)
            if not i:
                shd = OxmlElement("w:shd")
                shd.set(qn("w:fill"), "E9EEF4")
                cell._tc.get_or_add_tcPr().append(shd)
            p = add_text(cell.paragraphs[0], value, citation_order)
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.space_before = Pt(3)
            p.paragraph_format.line_spacing = 1.05
            p.paragraph_format.keep_with_next = i < len(records)
            for run in p.runs:
                run.bold = i == 0
                run.font.size = Pt(9.5)
    doc.add_paragraph(note, style="Caption")


def tables(doc, which, order):
    if which == "{{TABLE1}}":
        records = []
        for row in rows("fig1_design"):
            fit = row["modeled_cases"] != "NA"
            records.append((row["context"], row["series"], f'{row["eligible_cases"]} / {row["eligible_controls"]}',
                            f'{row["modeled_cases"]} / {row["modeled_controls"]}' if fit else "Not fitted",
                            row["primary_pairs"] if fit else "Not tested"))
        add_table(doc, "Table 1. Discovery cohorts and analysis sets",
                  ("Disease context", "GEO series", "Eligible arrays\nCase / control", "Modeled arrays\nCase / control", "Primary tests"),
                  records, (1.42, 1, 1.28, 1.47, 1.3),
                  "Counts are arrays, not verified donor counts. The islet model required complete covariates and shared batches.", order)
        return
    records = []
    for row in rows("external_forest"):
        records.append((row["pair"].replace(" - ", "−"), row["role"], row["gse"],
                        f'{row["n_case"]} / {row["n_control"]}',
                        f'{float(row["estimate"]):+.3f} ({float(row["lower"]):.3f}, {float(row["upper"]):.3f})',
                        format_probability(row["adjusted_p"])))
    add_table(doc, "Table 2. Discovery and external estimates for the three forwarded contrasts",
              ("Contrast", "Stage", "GEO series", "Case / control", "Log₂ shift (95% CI)", "Adjusted p"),
              records, (1.20, .79, .84, .82, 1.72, 1.10),
              "BH q-values are shown for discovery and one-sided Holm-adjusted p-values for external tests. Intervals are two-sided 95% HC3 t intervals. Estimates were not pooled across assays.", order)


def build():
    source = (DOCS / "word-manuscript.md").read_text(encoding="utf-8")
    previous = (DOCS / "manuscript-results-methods.md").read_text(encoding="utf-8")
    old_urls = {int(i): url for i, url in re.findall(r"^\[(\d+)\] (https://\S+)$", previous, re.M)}
    captions = (DOCS / "manuscript-figure-captions.md").read_text(encoding="utf-8").split("## Verification")[0]
    legend_lines = [x.replace("**", "") for x in captions.splitlines() if x.startswith("**Figure ")]
    assert len(legend_lines) == 4
    doc = Document()
    page = doc.sections[0]
    page.page_width, page.page_height = Inches(8.5), Inches(11)
    page.left_margin = page.right_margin = Inches(1)
    page.top_margin, page.bottom_margin = Inches(.85), Inches(.8)
    page.footer_distance = Inches(.36)
    normal = doc.styles["Normal"]
    normal.font.name, normal.font.size = "Times New Roman", Pt(11.5)
    normal.paragraph_format.line_spacing = 1.22
    normal.paragraph_format.space_after = Pt(7)
    for style, size in (("Title", 19), ("Heading 1", 15), ("Heading 2", 12), ("Caption", 10)):
        s = doc.styles[style]
        s.font.name, s.font.size = "Times New Roman", Pt(size)
        s.font.color.rgb = RGBColor.from_string("171717")
        s.font.italic = False
        s.font.bold = style != "Caption"
    f = page.footer.paragraphs[0]
    f.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    field = OxmlElement("w:fldSimple")
    field.set(qn("w:instr"), "PAGE")
    f._p.append(field)
    order = {}
    for block in source.strip().split("\n\n"):
        if block.startswith("# "):
            doc.core_properties.title = block[2:]
            doc.core_properties.author = ""
            add_text(doc.add_paragraph(style="Title"), block[2:], order)
        elif block.startswith("## "):
            doc.add_heading(block[3:], level=1)
        elif block.startswith("### "):
            doc.add_heading(block[4:], level=2)
        elif block in ("{{TABLE1}}", "{{TABLE2}}"):
            tables(doc, block, order)
        else:
            add_text(doc.add_paragraph(), block, order)
    stems = ("fig1_design", "fig2_gene_effects", "fig3_pair_effects", "external_forest")
    for i, (stem, caption) in enumerate(zip(stems, legend_lines)):
        p = doc.add_paragraph()
        p.paragraph_format.page_break_before = True
        p.paragraph_format.keep_with_next = True
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        shape = p.add_run().add_picture(str(FIG / (stem + ".png")), width=Inches((6.5, 5.85, 6.5, 6.5)[i]))
        shape._inline.docPr.set("descr", caption.split(". ", 2)[1])
        add_text(doc.add_paragraph(style="Caption"), caption, order)
    doc.add_heading("References", level=1).paragraph_format.page_break_before = True
    for old, new in order.items():
        doc.add_paragraph(f"{new}. {REF_LABELS[old]} {old_urls[old]}")
    target = ROOT / "results/figures/ATG_paralog_methods_results.docx"
    doc.save(str(target))
    print(target)


if __name__ == "__main__":
    build()
