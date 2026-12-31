"""Add vector running heads with ReportLab and preserve the links with pypdf."""
from pathlib import Path
from io import BytesIO
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from pypdf import PdfReader,PdfWriter
here=Path(__file__).resolve().parent
doc=PdfReader(here/'body.pdf')
out=PdfWriter(clone_from=doc)
for i,p in enumerate(out.pages):
    w,h=float(p.mediabox.width),float(p.mediabox.height)
    buf=BytesIO()
    c=canvas.Canvas(buf,pagesize=(w,h),invariant=True)
    c.setFillColor(HexColor('#006e73'))
    c.setFont('Helvetica-Bold',8.5)
    c.drawString(68,h-38,'PC-91565-sharp     /     OPENRSI-PHYSICS')
    c.setFillColor(HexColor('#10355c'))
    c.setFont('Helvetica',8.5)
    c.drawRightString(w-68,h-38,'Yohtaro Soga     /     December 2026')
    c.setStrokeColor(HexColor('#bcd6db'));c.setLineWidth(.55)
    c.line(68,h-46,w-68,h-46)
    c.line(68,49,w-68,49)
    c.drawString(68,34,'Sharp force derivative for conducting spheres')
    c.drawRightString(w-68,34,str(i+1)+'   /   '+str(len(doc.pages)))
    c.save()
    p.merge_page(PdfReader(buf).pages[0])
with (here/'main.pdf').open('wb') as stream:out.write(stream)
f=PdfReader(here/'main.pdf')
for i,p in enumerate(f.pages):
    text=' '.join(p.extract_text().split())
    print(i+1,len(text),text[:75],text[-156:-100])
assert 'Submitted to OpenRSI-Physics' in f.pages[0].extract_text()
print('links:',sum((len(p['/Annots']) if '/Annots' in p else 0) for p in f.pages))
