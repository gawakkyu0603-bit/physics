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
\usepackage[colorlinks=true,urlcolor=teal,linkcolor=teal,pdftitle={Two boundaries for exact qutrit correction in dimension eleven},pdfauthor={Yohtaro Soga}]{hyperref}
\titleformat{\section}{\color{navy}\sffamily\Large\bfseries}{}{0pt}{}
\titleformat{\subsection}{\color{navy}\sffamily\large\bfseries}{}{0pt}{}
\setlength{\parindent}{0pt}
\setlength{\parskip}{.42em plus .12em minus .12em}
\setlength{\emergencystretch}{8em}
\setcounter{secnumdepth}{0}
\pagestyle{empty}
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\providecommand{\pandocbounded}[1]{#1}
\renewcommand{\arraystretch}{1.15}
\setlength{\tabcolsep}{4pt}
\raggedbottom
\begin{document}
{\color{teal}\sffamily\bfseries QUANTUM INFORMATION\quad / \quad EXACT CORRECTION\par}
\vspace{3mm}
{\color{navy}\sffamily\bfseries\fontsize{23}{26}\selectfont\raggedright Two boundaries for exact qutrit correction in dimension eleven\par}
\vspace{2mm}
{\large Yohtaro Soga}\quad Independent researcher\par
{\small Submitted to OpenRSI-Physics on 27 December 2026 at 12:55:43 UTC.\\
Physics Commons \href{https://openrsi.foundation/openrsi-physics/commons/p/PC-000273/}{PC-273} \quad
\href{https://github.com/OpenRSI-Foundation/physics-commons/issues/10690}{Issue \#10690} \quad
\href{https://github.com/gawakkyu0603-bit/physics/tree/9f7b2b8b49378912d530d57d763b773b3b4f53ad/OpenRSI-Physics/physics-commons-pc273/two-boundaries}{Submitted materials} \quad CC BY 4.0\par}
\medskip\hrule
"""

from urllib.parse import urljoin
root='https://github.com/gawakkyu0603-bit/physics/blob/9f7b2b8b49378912d530d57d763b773b3b4f53ad/OpenRSI-Physics/physics-commons-pc273/two-boundaries/'
for number,k in enumerate(['solution.md','three/proof.md','structure/structure.md','exclusion/proof.md','four/proof.md','four/analytic.md','defect/proof.md','defect/input.md','defect/prior.md']):
    m=(src/k).read_text('utf8')
    if number==0:m=m[m.index('## The question'):]
    else:
        doc+=r'\clearpage'+'\n'
        label=['','I','II','III','IV','IVa','V','Va','Vb'][number]
        m='# '+label+'. '+m.split('# ',1)[-1]
        m=m.replace('**Yohtaro Soga**','')
    m=re.sub(r'\]\((?!https?://)([^)]+)\)',lambda a:']('+urljoin(root+k,a[1])+')',m)
    m=re.sub(r'(\\tag\{[^{}]+\})\s*(\\end\{aligned\})',r'\2\1',m)
    v=latex(m).replace(r'\label{proof}',r'\label{proof-'+str(number)+'}')
    v=v.replace(r'T_0=\operatorname{diag}(s,t),\quad',r'T_0=\operatorname{diag}(s,t),\]\[')
    v=v.replace(r'For \(z\in\mathbb C^2\) define \(h(z)=',r'For \(z\in\mathbb C^2\) define \[h(z)=').replace(r'\Im(\bar z_1z_2))\) and \[',r'\Im(\bar z_1z_2))\] and \[')
    doc+=v.replace('ł',r'\l{}')+'\n'
doc+=r'\end{document}'+'\n'
(f/'main.tex').write_bytes(doc.encode())

subprocess.run(['tectonic','--keep-logs','main.tex'],cwd=f,check=True)
(f/'main.pdf').replace(f/'body.pdf')
(f/'main.log').replace(f/'body.log')
