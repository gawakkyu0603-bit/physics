"""Build the verification supplement with Pandoc, Tectonic, ReportLab and pypdf."""
from pathlib import Path
from io import BytesIO
import os,re,subprocess,tempfile
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from pypdf import PdfReader,PdfWriter
d=Path(__file__).resolve().parent
pc='PC-91128'
issue='10526'
src=(d/'supplement.md').read_text('utf-8')
title,body=src.split('\n',1)
title=title.removeprefix('# ').removeprefix(pc+' · ')
body=re.sub(r'(?m)^\*\*Yohtaro Soga · Independent researcher · PC-\d+\*\*\n','',body)
body=body.replace('Yohtaro Soga · Supplement to','Supplement to')
body=re.sub(r'(?m)^#(?=##? )','',body)
url='https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-'+pc.lower().replace('-','')+'/verification-20261228/'
body=re.sub(r'\]\((check.py|check-output.txt|log.md)\)',lambda m:']('+url+m[1]+')',body)
def latex(s):
 return subprocess.check_output(['pandoc','--from=markdown+tex_math_dollars-implicit_figures','--to=latex','--wrap=none','--no-highlight','--top-level-division=section'],input=s.encode()).decode()
body=latex(body)
body=body.replace('–','--').replace('ö',r'\"{o}')
doc=r"""\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage{lmodern,amsmath,amssymb,booktabs,longtable,array,calc,microtype,xcolor}
\usepackage[margin=23mm,top=24mm,bottom=24mm]{geometry}
\usepackage{titlesec,mathtools}
\definecolor{navy}{HTML}{10355C}\definecolor{teal}{HTML}{006E73}
\usepackage[colorlinks=true,urlcolor=teal,linkcolor=teal,pdftitle={"""+title+r"""},pdfauthor={Yohtaro Soga}]{hyperref}
\titleformat{\section}{\color{navy}\sffamily\large\bfseries}{}{0pt}{}
\titleformat{\subsection}{\color{teal}\sffamily\normalsize\bfseries}{}{0pt}{}
\setlength{\parindent}{0pt}\setlength{\parskip}{.42em plus .12em minus .12em}
\setlength{\emergencystretch}{2em}\setcounter{secnumdepth}{0}
\pagestyle{empty}\raggedbottom\allowdisplaybreaks[2]
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\providecommand{\pandocbounded}[1]{#1}
\renewcommand{\arraystretch}{1.15}\setlength{\tabcolsep}{4pt}
\widowpenalty=10000\clubpenalty=10000
\begin{document}
{\color{teal}\sffamily\bfseries VERIFICATION SUPPLEMENT\quad /\quad 28 DECEMBER 2026\par}
\vspace{2mm}
{\color{navy}\sffamily\bfseries\fontsize{22}{25}\selectfont\raggedright """+title+r"""\par}
\vspace{2mm}
{\sffamily\bfseries Yohtaro Soga}\quad{\sffamily Independent researcher}\par
{\sffamily\small Original result submitted to OpenRSI-Physics as
\href{https://github.com/OpenRSI-Foundation/physics-commons/issues/"""+issue+r"""}{Physics Commons \#"""+issue+r"""}.}
\smallskip\par\textcolor{teal}{\rule{\linewidth}{.8pt}}
"""+body+"\n"+r"\end{document}"+"\n"
with tempfile.TemporaryDirectory(dir=d) as tmp:
 p=Path(tmp)
 (p/'main.tex').write_bytes(doc.encode())
 subprocess.run(['tectonic','--keep-logs','main.tex'],cwd=p,check=True)
 if os.environ.get('SAVE_TEX_LOG')=='1':
  for ext in ['tex','log']:(d/('main.'+ext)).write_bytes((p/('main.'+ext)).read_bytes())
 reader=PdfReader(p/'main.pdf')
 writer=PdfWriter(clone_from=reader)
 for i,page in enumerate(writer.pages):
  w,h=float(page.mediabox.width),float(page.mediabox.height)
  buf=BytesIO()
  c=canvas.Canvas(buf,pagesize=(w,h),invariant=True)
  c.setFont('Helvetica-Bold',8.3)
  c.setFillColor(HexColor('#006e73'));c.drawString(65,h-39,pc+'     /     OPENRSI-PHYSICS')
  c.setFont('Helvetica',8.3);c.setFillColor(HexColor('#324e67'))
  c.drawRightString(w-65,h-39,'VERIFICATION    /    '+issue)
  c.setStrokeColor(HexColor('#aec3ce'));c.line(65,h-47,w-65,h-47)
  c.line(65,48,w-65,48);c.drawString(65,34,'Yohtaro Soga     /     Independent researcher')
  c.drawRightString(w-65,34,str(i+1)+'   /   '+str(len(writer.pages)))
  c.save();buf.seek(0);page.merge_page(PdfReader(buf).pages[0])
 with (d/'supplement.pdf').open('wb')as f:writer.write(f)
