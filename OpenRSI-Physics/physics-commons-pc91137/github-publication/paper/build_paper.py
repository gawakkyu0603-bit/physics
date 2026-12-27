"""Build the paper from the submitted Markdown with Pandoc and Tectonic."""
from pathlib import Path
import re, subprocess
f=Path(__file__).resolve().parent
src=f.parent/'submitted-materials'
def latex(md):
    return subprocess.check_output(['pandoc','--from=markdown+tex_math_dollars-implicit_figures','--to=latex','--wrap=none','--no-highlight','--top-level-division=section'],input=md.encode()).decode()
doc=r"""\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage{lmodern,amsmath,amssymb,booktabs,longtable,array,calc,microtype,xcolor}
\usepackage[margin=24mm,top=24mm,bottom=24mm]{geometry}
\usepackage{titlesec}
\usepackage{mathtools}
\definecolor{navy}{HTML}{10355C}
\definecolor{teal}{HTML}{006E73}
\usepackage[colorlinks=true,urlcolor=teal,linkcolor=teal,pdftitle={Spatial fluctuations and critical energy for first-contact charging},pdfauthor={Yohtaro Soga}]{hyperref}
\titleformat{\section}{\color{navy}\sffamily\Large\bfseries}{}{0pt}{}
\titleformat{\subsection}{\color{navy}\sffamily\large\bfseries}{}{0pt}{}
\setlength{\parindent}{0pt}
\setlength{\parskip}{.42em plus .12em minus .12em}
\setlength{\emergencystretch}{2em}
\setcounter{secnumdepth}{0}
\pagestyle{empty}
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\providecommand{\pandocbounded}[1]{#1}
\renewcommand{\arraystretch}{1.15}
\setlength{\tabcolsep}{4pt}
\raggedbottom
\begin{document}
{\color{teal}\sffamily\bfseries STATISTICAL PHYSICS\quad / \quad FIRST-CONTACT CHARGING\par}
\vspace{3mm}
{\color{navy}\sffamily\bfseries\fontsize{23}{26}\selectfont\raggedright Spatial fluctuations and critical energy for first-contact charging\par}
\vspace{2mm}
{\large Yohtaro Soga}\quad Independent researcher\par
{\small Submitted to OpenRSI-Physics on 27 December 2026 at 11:04:49 UTC.\\
Physics Commons \href{https://openrsi.foundation/openrsi-physics/commons/p/PC-091137/}{PC-91137} \quad
\href{https://github.com/OpenRSI-Foundation/physics-commons/issues/10645}{Issue \#10645} \quad
\href{https://github.com/gawakkyu0603-bit/physics/tree/dccf27bac707d27aafdc115c3b768fdc15c06ebc/OpenRSI-Physics/physics-commons-pc91137}{Submitted materials} \quad CC BY 4.0\par}
\medskip\hrule
"""
main=(src/'solution.md').read_text('utf8')
main=main.split(chr(10),1)[1].strip().removeprefix('**Yohtaro Soga** (Independent researcher)').strip()
main=main.replace(' -fopenmp verify.cpp',' '+chr(92)+chr(10)+'    -fopenmp verify.cpp')
body=latex(re.sub(r'(?m)^#(?=##? )','',main))
for rel in ['extension.md','check_ode.py','rays.py','refine.py','verify.cpp','coarse.hpp','core.hpp','audit.cpp','search.py','certificate.json','generate.py','audit.py','check.py','check.cpp','check-output.txt','README.md','audit.md','log.md','solution.md']:
    body=body.replace('\\url{'+rel+'}',r'\href{https://github.com/gawakkyu0603-bit/physics/blob/dccf27bac707d27aafdc115c3b768fdc15c06ebc/OpenRSI-Physics/physics-commons-pc91137/'+rel+'}{'+rel+'}').replace('\\href{'+rel+'}',r'\href{https://github.com/gawakkyu0603-bit/physics/blob/dccf27bac707d27aafdc115c3b768fdc15c06ebc/OpenRSI-Physics/physics-commons-pc91137/'+rel+'}')
content=(src/'extension.md').read_text('utf8').replace('[the accompanying one-cap martingale proof](solution.md)','the accompanying one-cap martingale proof')
content=re.sub(r'(\\tag\{\d+\})\s*(\\end\{aligned\})',r'\2\1',content)
content=content.replace(r'K_{h,R}(x,y)\,d\sigma(x)d\sigma(y)',r'K_{h,R}(x,y)\,\allowbreak d\sigma(x)d\sigma(y)')
body+=r'\clearpage'+'\n'+latex(content)
body=body.replace('–','--').replace('é',r"\'{e}").replace('ö',r'\"{o}').replace('ú',r"\'{u}").replace('ð',r'{\dh}')
doc+=body+r'\end{document}'+'\n'
(f/'main.tex').write_bytes(doc.encode())

subprocess.run(['tectonic','--keep-logs','main.tex'],cwd=f,check=True)
(f/'main.pdf').replace(f/'body.pdf')
(f/'main.log').replace(f/'body.log')
