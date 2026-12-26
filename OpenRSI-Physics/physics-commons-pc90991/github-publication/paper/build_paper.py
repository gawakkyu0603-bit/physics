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
\usepackage[colorlinks=true,urlcolor=teal,linkcolor=teal,pdftitle={A limit for the optimal gain of a high-order nulling array},pdfauthor={Yohtaro Soga}]{hyperref}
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
{\color{teal}\sffamily\bfseries OPTICS\quad / \quad INTERFEROMETRY\par}
\vspace{3mm}
{\color{navy}\sffamily\bfseries\fontsize{23}{26}\selectfont A limit for the optimal gain of a high-order nulling array\par}
\vspace{2mm}
{\large Yohtaro Soga}\quad Independent researcher\par
{\small Submitted to OpenRSI-Physics on 26 December 2026 at 20:42:12 UTC.\\
Physics Commons \href{https://openrsi.foundation/openrsi-physics/commons/p/PC-090991/}{PC-90991} \quad
\href{https://github.com/OpenRSI-Foundation/physics-commons/issues/9739}{Issue \#9739} \quad
\href{https://github.com/gawakkyu0603-bit/physics/tree/d5571c1dde9986eeba5da64c314f788208a586c7/OpenRSI-Physics/physics-commons-pc90991}{Submitted materials} \quad CC BY 4.0\par}
\medskip\hrule
"""
main=(src/'solution.md').read_text('utf8')
main=main[main.index('## '):]
body=latex(re.sub(r'(?m)^#(?=##? )','',main))
for rel in ['check.py','check.cpp','check-output.txt','README.md']:
    body=body.replace('\\url{'+rel+'}',r'\href{https://github.com/gawakkyu0603-bit/physics/blob/d5571c1dde9986eeba5da64c314f788208a586c7/OpenRSI-Physics/physics-commons-pc90991/'+rel+'}{'+rel+'}').replace('\\href{'+rel+'}',r'\href{https://github.com/gawakkyu0603-bit/physics/blob/d5571c1dde9986eeba5da64c314f788208a586c7/OpenRSI-Physics/physics-commons-pc90991/'+rel+'}')
doc+=body+r'\end{document}'+'\n'
(f/'main.tex').write_bytes(doc.encode())
for _ in range(2):
    subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-jobname=body','main.tex'],cwd=f,stdout=(f/'build.log').open('wb'),check=True)
