# Fig. 9 (POU3F2 and the schizophrenia loci): merge panels A and B, validate markers and labels, export PNG at 600 dpi.
# Usage: cd <project_dir> && python3 -B src/analysis/figure9_scripts/assemble_figure.py data/analysis/figure9/outputs
"""Assemble the vector panels and verify the saved marker locations."""
import csv
import struct
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

sys.dont_write_bytecode = True
inputs = Path("data/analysis/figure9/inputs")
from pypdf import PdfReader, PdfWriter, Transformation

build = Path(sys.argv[1])
writer = PdfWriter(clone_from=build/"Panel_B_layout.pdf")
page, = writer.pages
panel, = PdfReader(build/"Panel_A.pdf").pages
with (build/"panel_alignment.csv").open() as f:
    alignment, = csv.DictReader(f)
left,right,scale,offset,label_x = (float(alignment[key]) for key in
    ("left","right","panel_scale","panel_offset","track_label_x"))
assert label_x < left < right
assert abs(float(page.mediabox.width)-482)<.05
page.merge_transformed_page(panel,Transformation().scale(scale).translate(
    tx=offset*72,ty=float(page.mediabox.top)-.17*72-float(panel.mediabox.height)*scale))
pdf=build/"POU3F2_schizophrenia_combined.pdf"
with pdf.open("wb") as f: writer.write(f)
assert not PdfReader(pdf).pages[0].images
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
cells=read(build/"expected_markers.csv")
assert abs(left*scale+offset-min(float(c["x0"]) for c in cells)) < 1e-10
assert abs(right*scale+offset-max(float(c["x1"]) for c in cells)) < 1e-10
e = [r["hg19"] for r in read(inputs/"enhancer_labels.csv")]
records={(e.index(r["enhancer"])+1,r["pid"]):float(r["verified_adjusted"])
         for r in read(inputs/"EP_family_results.csv")}
assert len(records)==len(cells)==21
assert {(int(c["row"]),c["promoter_id"]) for c in cells} == records.keys()
a_text=subprocess.check_output(["pdftotext",str(build/"Panel_A.pdf"),"-"],text=True)
assert all(gene in a_text.split() for gene in
           ("POU3F2","MMS22L","FBXL4","MIR2113","FAXC","KLHL32","PNISR"))
assert a_text.split().count("PNISR")==1 and "COQ3" not in a_text
assert "MIR2113HG" in a_text and "rs9375031" in a_text and "rs6916891" not in a_text
assert all(v in a_text for v in ("96,800.0","99,500.0","100","946 kb","648 kb","Distance"))
geometry=read(build/"arrow_geometry.csv")
assert {(int(r["enhancer_bin_start"]),int(r["promoter_bin_start"])) for r in geometry} == {
    (97880000,98830000),(98180000,98830000)}
assert all(float(r["new_shaft_x"])>float(r["tip_x"]) and
           float(r["new_shaft_y"])<float(r["tip_y"]) for r in geometry)
expected=set()
for c in cells:
    k=(int(c["row"]),c["promoter_id"])
    p=records[k]
    stars="***" if p<=.001 else "**" if p<=.01 else "*" if p<=.05 else ""
    assert abs(float(c["adjusted"])-p)<1e-13 and stars==c["marker"]
    if "ENST00000275053" in k[1] and k[0] in (1, 3):assert p==1
    if stars:expected.add((*k,stars))
bbox=ET.fromstring(subprocess.check_output(["pdftotext","-bbox",str(pdf),"-"]))
found=[]
for word in bbox.findall(".//{*}word"):
    if word.text and set(word.text)=={"*"}:
        x,y=(float(word.attrib[k])/72 for k in ("xMin","yMin"))
        c,=[c for c in cells if float(c["x0"])<=x<=float(c["x1"]) and float(c["top"])<=y<=float(c["bottom"])]
        found.append((int(c["row"]),c["promoter_id"],word.text))
assert len(found)==len(expected) and set(found)==expected
assert {(i,star) for i,pid,star in found if "ENST00000328345" in pid}=={(1,"**"),(3,"*")}
text=subprocess.check_output(["pdftotext",str(pdf),"-"],text=True)
for removed in ("POU3F2 GRB","GRB target","GWAS gene","Fetal cortical plate","10 kb · KR","Within LD","Outside LD","log10(TPM + 1)","pooled FANTOM5 promoter matrix"):
    assert removed not in text,removed
assert "COQ3" not in text
roster = read(inputs/"roster.csv")
b_text = subprocess.check_output(["pdftotext","-layout",str(build/"Panel_B_layout.pdf"),"-"],text=True)
labels = [r["display_label"] for r in roster]
header, = [line for line in b_text.splitlines() if all(label in line.split() for label in labels)]
assert header.split() == ["B", *labels]
assert [(int(c["column"]), c["promoter_id"].split(":")[-1]) for c in cells] == [
    (i, r["transcript_id"]) for _ in e for i, r in enumerate(roster, 1)
]
for label in ("PNISR-1","PNISR-2","FBXL4","rs9375031","GRB"):
    assert label in text,label
subprocess.run(["pdftocairo","-png","-singlefile","-r","600",str(pdf),str(pdf.with_suffix(""))],check=True)
with pdf.with_suffix(".png").open("rb") as png:
    header = png.read(24)
assert header[:8] == b"\x89PNG\r\n\x1a\n"
width, height = struct.unpack(">II",header[16:24])
assert abs(width-float(page.mediabox.width)/72*600)<2
assert abs(height-float(page.mediabox.height)/72*600)<2
print("Validated the vector PDF, 600 dpi PNG, all 21 displayed cells, and",len(found),"rendered significance markers.")

# Export the visible beanplot block as a standalone vector panel.
panel_b = PdfWriter(clone_from=build/"Panel_B_layout.pdf")
page_b, = panel_b.pages
top = float(page_b.mediabox.top) - 5.78*72
page_b.mediabox.top = top
page_b.cropbox.top = top
with (build/"Panel_B.pdf").open("wb") as stream:
    panel_b.write(stream)
