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
\usepackage[colorlinks=true,urlcolor=teal,linkcolor=teal,pdftitle={Sharp recovery of incompressible plane deformations by graphical mean curvature flow},pdfauthor={Yohtaro Soga}]{hyperref}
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
{\color{teal}\sffamily\bfseries ELASTICITY\quad / \quad FREE SURFACES\par}
\vspace{3mm}
{\color{navy}\sffamily\bfseries\fontsize{23}{26}\selectfont Sharp recovery of incompressible plane deformations by graphical mean curvature flow\par}
\vspace{2mm}
{\large Yohtaro Soga}\quad Independent researcher\par
{\small Submitted to OpenRSI-Physics on 26 December 2026 at 22:22:13 UTC.\\
Physics Commons \href{https://openrsi.foundation/openrsi-physics/commons/p/PC-091011/}{PC-91011} \quad
\href{https://github.com/OpenRSI-Foundation/physics-commons/issues/9884}{Issue \#9884} \quad
\href{https://github.com/gawakkyu0603-bit/physics/tree/e2f02031f765dd2339c0a7882ba93f68e457f21e/OpenRSI-Physics/physics-commons-pc91011}{Submitted materials} \quad CC BY 4.0\par}
\medskip\hrule
"""
main=(src/'solution.md').read_text('utf8')
main=main.rstrip()+'\n\n## Submission note\n\n'+r'''[Qingyun Qian, #9866](https://github.com/OpenRSI-Foundation/physics-commons/issues/9866) submitted the same affirmative answer to Physics Commons first. My [original public manuscript](https://github.com/gawakkyu0603-bit/physics/commit/e2f02031f765dd2339c0a7882ba93f68e457f21e) has an earlier commit timestamp than the [version linked in that issue](https://github.com/QingyunQian/OpenProblemHunter/blob/4ec0974bcf4e5f244186023f72a71bf1054c182a/problems/PC-91011-peak-stretch-smoothing/proof.md). On unit-Jacobian maps the parabolic coefficient agrees. Here the extension may decrease area. A Gaussian barrier and vertical correction replace the need for an exactly area-preserving extension to the plane.'''
main=main[main.index('## '):]
body=latex(re.sub(r'(?m)^#(?=##? )','',main))
for rel in ['check.py','check.cpp','check-output.txt','README.md','audit.md','log.md','solution.md']:
    body=body.replace('\\url{'+rel+'}',r'\href{https://github.com/gawakkyu0603-bit/physics/blob/e2f02031f765dd2339c0a7882ba93f68e457f21e/OpenRSI-Physics/physics-commons-pc91011/'+rel+'}{'+rel+'}').replace('\\href{'+rel+'}',r'\href{https://github.com/gawakkyu0603-bit/physics/blob/e2f02031f765dd2339c0a7882ba93f68e457f21e/OpenRSI-Physics/physics-commons-pc91011/'+rel+'}')
doc+=body+r'\end{document}'+'\n'
(f/'main.tex').write_bytes(doc.encode())
for _ in range(2):
    subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-jobname=body','main.tex'],cwd=f,stdout=(f/'build.log').open('wb'),check=True)
