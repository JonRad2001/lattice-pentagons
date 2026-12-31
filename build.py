"""Build the manuscript from source. Run from any directory.

Requirements: pdflatex with the packages listed in the TeX source, Python 3.10+,
pypdf and reportlab. No shell escape, remote assets or downloaded fonts.
"""
from io import BytesIO
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from pypdf import PdfReader, PdfWriter
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

HERE = Path(__file__).resolve().parent
FILE = "Diagonals"
TITLE = "Five diagonals and the symmetries of lattice pentagons"
RUNNING = "LATTICE PENTAGONS"
PAGES = 14
EPOCH = "1798675200"  # date of manuscript, midnight UTC
MARGIN = 30 * 72 / 25.4


def folio(i, w, h):
    buf = BytesIO()
    canvas = Canvas(buf, pagesize=(w, h), invariant=1, pageCompression=1)
    canvas.setFillColor(HexColor("#466072"))
    canvas.setFont("Helvetica", 8.5)
    canvas.drawString(MARGIN, h - 49, "JONATHAN RADECK     /     RESEARCH PREPRINT")
    canvas.setFont("Helvetica-Bold", 8.5)
    canvas.setFillColor(HexColor("#096E67"))
    canvas.drawRightString(w - MARGIN, h - 49, RUNNING)
    canvas.setStrokeColor(HexColor("#B4C7CD"))
    canvas.setLineWidth(0.55)
    canvas.line(MARGIN, h - 57, w - MARGIN, h - 57)
    canvas.line(MARGIN, 61, w - MARGIN, 61)
    canvas.setFillColor(HexColor("#466072"))
    canvas.setFont("Helvetica", 8.5)
    canvas.drawString(MARGIN, 44, "31 December 2026     /     Preprint v1")
    canvas.setFillColor(HexColor("#174862"))
    canvas.setFont("Helvetica-Bold", 9.5)
    canvas.drawRightString(w - MARGIN, 44, f"{i:02}   /   {PAGES:02}")
    canvas.save()
    return PdfReader(buf).pages[0]


def build():
    environment = {**os.environ, "SOURCE_DATE_EPOCH": EPOCH, "FORCE_SOURCE_DATE": "1",
                   "TZ": "UTC", "MIKTEX_ENABLEINSTALLER": "0"}
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        tmp = Path(tmp)
        source = FILE + ".tex"
        shutil.copyfile(HERE / source, tmp / source)
        version = subprocess.check_output(["pdflatex", "--version"], env=environment)
        options = ["--disable-installer"] if b"MiKTeX" in version else []
        for _ in range(3):
            r = subprocess.run(["pdflatex", *options, "-no-shell-escape", "-interaction=nonstopmode",
                                "-halt-on-error", source], cwd=tmp, env=environment,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if r.returncode:
                raise RuntimeError(r.stdout.decode(errors="replace")[-2000:])
        log = (tmp / (FILE + ".log")).read_text(errors="replace")
        for marker in ["Overfull", "Missing character:", "undefined references",
                       "undefined citations", "multiply defined", "Label(s) may have changed"]:
            if marker in log:
                raise RuntimeError("Typesetting error: " + log[log.index(marker):][:350])
        reader = PdfReader(tmp / (FILE + ".pdf"))
        if len(reader.pages) != PAGES:
            raise RuntimeError(f"Check page breaks: found {len(reader.pages)} pages")
        writer = PdfWriter(clone_from=reader)
        for i, page in enumerate(writer.pages, 1):
            page.merge_page(folio(i, float(page.mediabox.width), float(page.mediabox.height)))
            page.compress_content_streams()
        writer.add_metadata({
            "/Title": TITLE,
            "/Subject": "Discrete geometry, research preprint v1, 31 December 2026",
            "/Author": "Jonathan Radeck (project lead), with GPT-6.3 Astra in Codex",
            "/Creator": "pdfLaTeX, ReportLab and pypdf",
            "/Producer": "Jonathan Radeck research project",
            "/CreationDate": "D:20261231", "/ModDate": "D:20261231",
        })
        dest = HERE / (FILE + ".pdf")
        writer.write(dest)
        result = PdfReader(dest)
        if len(result.pages) != PAGES or not result.outline:
            raise RuntimeError("Missing pages or bookmarks")
        print(dest.name, PAGES, "pages")


if __name__ == "__main__":
    build()
