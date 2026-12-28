"""Merge vector panels, validate rendered stars and export at 600 dpi."""
# Fig. 8: assembles Panel A and Panel B.
# Usage: cd <project_dir> && python3 -B src/analysis/figure8_scripts/assemble_figure.py data/analysis/figure8/outputs   (needs pypdf, Pillow, poppler)
import csv
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET

inputs = Path("data/analysis/figure8/inputs")
sys.dont_write_bytecode = True
from PIL import Image
from pypdf import PdfReader, PdfWriter, Transformation

build = Path(sys.argv[1])

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

cells = read(build/"expected_markers.csv")
alignment, = read(build/"alignment.csv")
left,right,scale,offset,label_x = (float(alignment[k]) for k in
                                 ("left","right","scale","offset","label_x"))
assert abs(left*scale+offset-min(float(r["x0"]) for r in cells))<1e-10
assert abs(right*scale+offset-max(float(r["x1"]) for r in cells))<1e-10
assert label_x<left
full = read(inputs/"EP_family_validation.csv")
expected = {(r["enhancer_hg19"],r["promoter_id"]):float(r["adjusted_empP"])
            for r in full if r["enhancer_label"]}
assert len(full)==96 and all(r["bonferroni_n"]=="96" for r in full)
assert len(cells)==len(expected)==30
stars = set()
for r in cells:
    key = r["enhancer"],r["promoter_id"]
    adjusted = expected[key]
    marker = "***" if adjusted<=.001 else "**" if adjusted<=.01 else "*" if adjusted<=.05 else ""
    assert abs(float(r["adjusted"])-adjusted)<1e-13 and r["marker"]==marker
    assert int(r["E0"])+int(r["Eplus"])==309
    if marker:
        stars.add((*key,marker))
tips=read(build/"arrow_geometry.csv")
assert len(tips)==2
assert all(float(r["shaft_x"])<float(r["tip_x"]) and float(r["shaft_y"])<float(r["tip_y"]) for r in tips)
assert {(int(r["promoter_bin"]),int(r["enhancer_bin"])) for r in tips} == {
       (27700000,28110000),(27700000,28670000)}

writer = PdfWriter(clone_from=build/"Panel_B_layout.pdf")
page, = writer.pages
panel, = PdfReader(build/"Panel_A.pdf").pages
page.merge_transformed_page(panel,Transformation().scale(scale).translate(
    tx=offset*72,ty=float(page.mediabox.top)-.17*72-float(panel.mediabox.height)*scale))
pdf = build/"BDNF_combined_figure.pdf"
with pdf.open("wb") as f:
    writer.write(f)
assert not PdfReader(pdf).pages[0].images
bbox=ET.fromstring(subprocess.check_output(["pdftotext","-bbox",str(pdf),"-"]))
found=[]
for word in bbox.findall(".//{*}word"):
    if word.text and set(word.text)=={"*"}:
        x,y=(float(word.attrib[k])/72 for k in ("xMin","yMin"))
        cell,=[r for r in cells if float(r["x0"])<=x<=float(r["x1"])
               and float(r["top"])<=y<=float(r["bottom"])]
        found.append((cell["enhancer"],cell["promoter_id"],word.text))
assert len(found)==len(stars) and set(found)==stars
txt=subprocess.check_output(["pdftotext",str(pdf),"-"],text=True)
assert all(label in txt for label in ("rs10835310","rs7940756","GRB","LINC02758",
                                     "407 kb","411 kb","979 kb","BDNF-T2","KIF18A","LGR4","LIN7C"))
subprocess.run(["pdftocairo","-png","-singlefile","-r","600",str(pdf),str(pdf.with_suffix(""))],
               check=True)
with Image.open(pdf.with_suffix(".png")) as im:
    assert abs(im.width-float(page.mediabox.width)/72*600)<2
    assert abs(im.height-float(page.mediabox.height)/72*600)<2
    first,last=round(600*(left*scale+offset)),round(600*(right*scale+offset))-1
    for row in [2.44,2.86,3.27,4.22]:
        y=round(600*(.17+(2.115+(row-2.115)*.82)*scale))
        band=[x for x in range(im.width) if im.getpixel((x,y))[:3]==(245,245,245)]
        assert abs(min(band)-first)<=2 and abs(max(band)-last)<=2
    y=round(600*(.17+2.02*scale))+2
    baseline=[x for x in range(im.width) if max(im.getpixel((x,y))[:3])<160]
    assert abs(min(baseline)-first)<=2 and abs(max(baseline)-last)<=2
print(f"Validated both panel edges, two contact markers and {len(found)} stars in 30 cells.")
