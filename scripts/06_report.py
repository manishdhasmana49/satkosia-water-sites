"""Build the report (report/REPORT.md) as Word and PDF.

Needs pandoc and LibreOffice. Figures are downscaled to 1,800 px JPEGs for the Word and PDF files,
so the published report stays small; REPORT.md itself links to the full maps in outputs/04_maps.
Usage: python scripts/06_report.py [path/to/soffice]
"""
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "report"
NAME = "Satkosia_Corridor_Water_Sites_Report"
SOFFICE = sys.argv[1] if len(sys.argv) > 1 else shutil.which("soffice") or "/Applications/LibreOffice.app/Contents/MacOS/soffice"
GREEN = "14533A"


def reference_docx(path):
    """Pandoc's default reference document, restyled: A4, Calibri 11 pt, green headings, ruled tables."""
    raw = subprocess.run(["pandoc", "--print-default-data-file", "reference.docx"], capture_output=True, check=True).stdout
    tmp = path.with_suffix(".tmp.docx")
    tmp.write_bytes(raw)
    with zipfile.ZipFile(tmp) as z:
        files = {n: z.read(n) for n in z.namelist()}
    st = files["word/styles.xml"].decode()
    st = st.replace('<w:rFonts w:asciiTheme="minorHAnsi" w:eastAsiaTheme="minorHAnsi" w:hAnsiTheme="minorHAnsi" w:cstheme="minorBidi" />'
                    '\n        <w:sz w:val="24" />\n        <w:szCs w:val="24" />',
                    '<w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:eastAsia="Calibri" w:cs="Calibri" />'
                    '\n        <w:sz w:val="22" />\n        <w:szCs w:val="22" />')
    st = re.sub(r'<w:rFonts w:asciiTheme="majorHAnsi"[^/]*/>', '<w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:cs="Calibri" />', st)
    st = re.sub(r'<w:color [^>]*/>', f'<w:color w:val="{GREEN}" />', st)
    st = st.replace('<w:spacing w:before="180" w:after="180" />', '<w:spacing w:before="0" w:after="140" w:line="264" w:lineRule="auto" />')
    borders = ('<w:tblBorders><w:top w:val="single" w:sz="8" w:color="59675F"/><w:bottom w:val="single" w:sz="8" w:color="59675F"/>'
               '<w:insideH w:val="single" w:sz="4" w:color="D7DFDA"/></w:tblBorders>')
    header = ('<w:tblStylePr w:type="firstRow"><w:rPr><w:b/></w:rPr><w:tcPr><w:shd w:val="clear" w:color="auto" w:fill="EEF3F0"/>'
              '<w:tcBorders><w:bottom w:val="single" w:sz="8" w:color="59675F"/></w:tcBorders></w:tcPr></w:tblStylePr>')
    st = re.sub(r'(<w:style w:type="table" w:default="1" w:styleId="Table">.*?<w:tblPr>)', r'\1' + borders, st, flags=re.S)
    st = re.sub(r'(<w:style w:type="table" w:default="1" w:styleId="Table">.*?)(</w:style>)', r'\1' + header + r'\2', st, count=1, flags=re.S)
    files["word/styles.xml"] = st.encode()
    doc = files["word/document.xml"].decode()
    doc = re.sub(r'<w:pgSz[^>]*/>', '<w:pgSz w:w="11906" w:h="16838" />', doc)
    doc = re.sub(r'<w:pgMar[^>]*/>', '<w:pgMar w:top="1300" w:right="1300" w:bottom="1300" w:left="1300" w:header="708" w:footer="708" w:gutter="0" />', doc)
    files["word/document.xml"] = doc.encode()
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for n, b in files.items():
            z.writestr(n, b)
    tmp.unlink()


with tempfile.TemporaryDirectory() as td:
    td = Path(td)
    md = (REPORT / "REPORT.md").read_text(encoding="utf-8")
    for png in sorted(set(re.findall(r"\.\./outputs/04_maps/([\w]+)\.png", md))):
        im = Image.open(ROOT / "outputs" / "04_maps" / f"{png}.png").convert("RGB")
        im.thumbnail((1800, 1800), Image.LANCZOS)
        im.save(td / f"{png}.jpg", "JPEG", quality=82, optimize=True)
    md = re.sub(r"\.\./outputs/04_maps/([\w]+)\.png", r"\1.jpg", md)
    (td / "report.md").write_text(md, encoding="utf-8")
    ref = td / "reference.docx"
    reference_docx(ref)
    out = REPORT / f"{NAME}.docx"
    subprocess.run(["pandoc", "report.md", "-o", str(out), "--reference-doc", str(ref), "--resource-path", str(td),
                    "--columns", "10"],  # forces full-width column sizing on every table
                   cwd=td, check=True)
    subprocess.run([SOFFICE, "--headless", "--convert-to", "pdf", "--outdir", str(REPORT), str(out)], check=True,
                   capture_output=True)
for f in sorted(REPORT.glob(f"{NAME}.*")):
    print(f.name, round(f.stat().st_size / 1e6, 2), "MB")
