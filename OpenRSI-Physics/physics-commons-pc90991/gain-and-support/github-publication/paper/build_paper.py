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
\usepackage[colorlinks=true,urlcolor=teal,linkcolor=teal,pdftitle={Certified gain and the unique radial law for high-order nulling arrays},pdfauthor={Yohtaro Soga}]{hyperref}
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
{\color{teal}\sffamily\bfseries ASTRONOMICAL OPTICS\quad / \quad NULLING ARRAYS\par}
\vspace{3mm}
{\color{navy}\sffamily\bfseries\fontsize{23}{26}\selectfont\raggedright Certified gain and the unique radial law for high-order nulling arrays\par}
\vspace{2mm}
{\large Yohtaro Soga}\quad Independent researcher\par
{\small Submitted to OpenRSI-Physics on 27 December 2026 at 09:19:26 UTC.\\
Physics Commons \href{https://openrsi.foundation/openrsi-physics/commons/p/PC-090991/}{PC-90991} \quad
\href{https://github.com/OpenRSI-Foundation/physics-commons/issues/9739\#issuecomment-8116779384}{Issue \#9739 supplement} \quad
\href{https://github.com/gawakkyu0603-bit/physics/tree/c8b0690d6078d83276497e55fd53b8edbdb09858/OpenRSI-Physics/physics-commons-pc90991/gain-and-support}{Submitted materials} \quad CC BY 4.0\par}
\medskip\hrule
"""
base="https://github.com/gawakkyu0603-bit/physics/blob/c8b0690d6078d83276497e55fd53b8edbdb09858/OpenRSI-Physics/physics-commons-pc90991/gain-and-support/"
body=''
for rel in ['solution.md','primal/lower.md','dual/upper.md','finite/support.md','finite/numerical.md','details.md']:
    main=(src/rel).read_text('utf8')
    if rel=='solution.md':
        main=main.split('Independent researcher',1)[1].strip()
        main=main.split('## Reading order')[0]
        main=main.replace('* For the scaled','For the scaled').replace('* At each','\nAt each').replace('* The scaled','\nThe scaled').replace('\n  Both bounds','\n\nBoth bounds')
    else:
        body+=r'\clearpage'+'\n'
    main=main.replace('](support.md)',']('+base+'finite/support.md)')
    part=latex(main)
    part=part.replace(r'\begin{longtable}',r'\begingroup\footnotesize\setlength{\tabcolsep}{2.5pt}\begin{longtable}').replace(r'\end{longtable}',r'\end{longtable}\endgroup')
    body+=part+'\n'
body=body.replace('–','--').replace('é',r"\'{e}").replace('ö',r'\"{o}').replace('ú',r"\'{u}").replace('ð',r'{\dh}')
doc+=body+r'\end{document}'+'\n'
(f/'main.tex').write_bytes(doc.encode())

subprocess.run(['tectonic','--keep-logs','main.tex'],cwd=f,check=True)
(f/'main.pdf').replace(f/'body.pdf')
(f/'main.log').replace(f/'body.log')
