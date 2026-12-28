"""Build the paper from the submitted Markdown with Pandoc and Tectonic."""
from pathlib import Path
import re, subprocess
f=Path(__file__).resolve().parent
src=f.parent/'submitted-materials'
def latex(md):
    return subprocess.check_output(['pandoc','--from=markdown+tex_math_dollars-implicit_figures','--to=latex','--wrap=none','--top-level-division=section'],input=md.encode()).decode()
doc=r"""\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage{lmodern,amsmath,amssymb,booktabs,longtable,array,calc,microtype,xcolor}
\usepackage[margin=24mm,top=24mm,bottom=24mm]{geometry}
\usepackage{titlesec}
\usepackage{mathtools}
\definecolor{navy}{HTML}{10355C}
\definecolor{teal}{HTML}{006E73}
\usepackage[colorlinks=true,urlcolor=teal,linkcolor=teal,pdftitle={A finite diagram for isolated active-nematic bands},pdfauthor={Yohtaro Soga}]{hyperref}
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
{\color{teal}\sffamily\bfseries SOFT MATTER\quad / \quad ACTIVE NEMATICS\par}
\vspace{3mm}
{\color{navy}\sffamily\bfseries\fontsize{23}{26}\selectfont A finite diagram for isolated active-nematic bands\par}
\vspace{2mm}
{\large Yohtaro Soga}\quad Independent researcher\quad\href{mailto:gawakkyu0603@gmail.com}{gawakkyu0603@gmail.com}\par
{\small Submitted to OpenRSI-Physics on 27 December 2026 at 03:31:15 UTC.\\
Physics Commons \href{https://openrsi.foundation/openrsi-physics/commons/p/PC-091041/}{PC-91041} \quad
\href{https://github.com/OpenRSI-Foundation/physics-commons/issues/10138}{Issue \#10138} \quad
\href{https://github.com/gawakkyu0603-bit/physics/tree/3b92aa72efe5c46107bf5f22f7bdd16954bd8246/OpenRSI-Physics/physics-commons-pc91041}{Submitted materials} \quad CC BY 4.0\par}
{\small\color{teal}Revised edition of 28 December 2026.\par}
\medskip\hrule
"""
main=(src/'solution.md').read_text('utf8')
main=main[main.index('## '):]
main=main.replace('verification below).\n* If','verification below).\n\nFirst, if').replace('\n* For $7/2','\n\nSecond, for $7/2')
body=latex(re.sub(r'(?m)^#(?=##? )','',main))
for rel in ['check.py','check.cpp','check-output.txt','README.md','audit.md','log.md','solution.md']:
    body=body.replace('\\url{'+rel+'}',r'\href{https://github.com/gawakkyu0603-bit/physics/blob/3b92aa72efe5c46107bf5f22f7bdd16954bd8246/OpenRSI-Physics/physics-commons-pc91041/'+rel+'}{'+rel+'}').replace('\\href{'+rel+'}',r'\href{https://github.com/gawakkyu0603-bit/physics/blob/3b92aa72efe5c46107bf5f22f7bdd16954bd8246/OpenRSI-Physics/physics-commons-pc91041/'+rel+'}')
doc+=body+r'\end{document}'+'\n'
(f/'main.tex').write_bytes(doc.encode())

subprocess.run(['tectonic','--keep-logs','main.tex'],cwd=f,check=True)
(f/'main.pdf').replace(f/'body.pdf')
(f/'main.log').replace(f/'body.log')
