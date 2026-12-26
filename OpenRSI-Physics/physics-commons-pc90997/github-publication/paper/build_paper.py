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
\usepackage{mathtools}
\DeclareUnicodeCharacter{2212}{\ensuremath{-}}
\definecolor{navy}{HTML}{10355C}
\definecolor{teal}{HTML}{006E73}
\usepackage[colorlinks=true,urlcolor=teal,linkcolor=teal,pdftitle={Spectral concentration and a strict relaxation gap for loss-optimal perfect transfer},pdfauthor={Yohtaro Soga}]{hyperref}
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
{\color{teal}\sffamily\bfseries QUANTUM NETWORKS\quad / \quad STATE TRANSFER\par}
\vspace{3mm}
{\color{navy}\sffamily\bfseries\fontsize{23}{26}\selectfont Spectral concentration and a strict relaxation gap for loss-optimal perfect transfer\par}
\vspace{2mm}
{\large Yohtaro Soga}\quad Independent researcher\par
{\small Submitted to OpenRSI-Physics on 26 December 2026 at 21:30:00 UTC.\\
Physics Commons \href{https://openrsi.foundation/openrsi-physics/commons/p/PC-090997/}{PC-90997} \quad
\href{https://github.com/OpenRSI-Foundation/physics-commons/issues/9788}{Issue \#9788} \quad
\href{https://github.com/gawakkyu0603-bit/physics/tree/2126eaac2618b8ec013135d766127dcc3ae4c31f/OpenRSI-Physics/physics-commons-pc90997}{Submitted materials} \quad CC BY 4.0\par}
\medskip\hrule
"""
main=(src/'solution.md').read_text('utf8')
main=main[main.index('## '):]
body=latex(re.sub(r'(?m)^#(?=##? )','',main))
for rel in ['check.py','check.cpp','check-output.txt','README.md','audit.md','log.md','solution.md']:
    body=body.replace('\\url{'+rel+'}',r'\href{https://github.com/gawakkyu0603-bit/physics/blob/2126eaac2618b8ec013135d766127dcc3ae4c31f/OpenRSI-Physics/physics-commons-pc90997/'+rel+'}{'+rel+'}').replace('\\href{'+rel+'}',r'\href{https://github.com/gawakkyu0603-bit/physics/blob/2126eaac2618b8ec013135d766127dcc3ae4c31f/OpenRSI-Physics/physics-commons-pc90997/'+rel+'}')
doc+=body+r'\end{document}'+'\n'
(f/'main.tex').write_bytes(doc.encode())
for _ in range(2):
    subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-jobname=body','main.tex'],cwd=f,stdout=(f/'build.log').open('wb'),check=True)
