"""Build the paper from the submitted Markdown with Pandoc and pdfLaTeX."""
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
\definecolor{navy}{HTML}{10355C}
\definecolor{teal}{HTML}{006E73}
\usepackage[colorlinks=true,urlcolor=teal,linkcolor=teal,pdftitle={No return of pair entanglement in ideal Dicke superradiance},pdfauthor={Yohtaro Soga}]{hyperref}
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
{\color{teal}\sffamily\bfseries QUANTUM OPTICS\quad / \quad COLLECTIVE DECAY\par}
\vspace{3mm}
{\color{navy}\sffamily\bfseries\fontsize{23}{26}\selectfont No return of pair entanglement\\in ideal Dicke superradiance\par}
\vspace{2mm}
{\large Yohtaro Soga}\quad Independent researcher\par
{\small Submitted to OpenRSI-Physics on 26 December 2026 at 17:46:06 UTC.\\
Physics Commons \href{https://openrsi.foundation/openrsi-physics/commons/p/PC-090967/}{PC-90967} \quad
\href{https://github.com/OpenRSI-Foundation/physics-commons/issues/9449}{Issue \#9449} \quad
\href{https://github.com/gawakkyu0603-bit/physics/tree/e73e91882939ff3853360d01d23ac2f86db263ab/OpenRSI-Physics/physics-commons-pc90967}{Submitted materials} \quad CC BY 4.0\par}
\medskip\hrule
"""
main=(src/'proof.md').read_text('utf8')
main=main[main.index('## 1.'):].replace('## ','# ').replace('](certificate.md)','](https://github.com/gawakkyu0603-bit/physics/blob/e73e91882939ff3853360d01d23ac2f86db263ab/OpenRSI-Physics/physics-commons-pc90967/certificate.md)')
cert=(src/'certificate.md').read_text('utf8').replace('](proof.md)','](https://github.com/gawakkyu0603-bit/physics/blob/e73e91882939ff3853360d01d23ac2f86db263ab/OpenRSI-Physics/physics-commons-pc90967/proof.md)').replace('# Interval proof','# Appendix. Interval proof')
body=latex(main)+r'\clearpage'+ '\n'+latex(cert)
body=body.replace(r'\begin{longtable}',r'\begingroup\small\begin{longtable}').replace(r'\end{longtable}',r'\end{longtable}\endgroup')
body=body.replace(r'\begingroup\small\begin{longtable}', r'\clearpage\begingroup\small\begin{longtable}',1)
body=body.replace(r'\real{0.1579}',r'\real{0.26}').replace(r'\real{0.2105}',r'\real{0.185}')
body=body.replace(r'\subsection{Isolating all possible roots in a cell}',r'\newpage\subsection{Isolating all possible roots in a cell}')
doc+=body+r'\end{document}'+'\n'
(f/'main.tex').write_bytes(doc.encode())
for _ in range(2):
    subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-jobname=body','main.tex'],cwd=f,stdout=(f/'build.log').open('wb'),check=True)
