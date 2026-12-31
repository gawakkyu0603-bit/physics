"""Build the paper from the submitted Markdown with Pandoc and Tectonic."""
from pathlib import Path
import re, subprocess
f=Path(__file__).resolve().parent
src=f.parent/'submitted-materials'
def latex(md):
    return subprocess.check_output(['pandoc','--from=markdown+tex_math_dollars-implicit_figures','--to=latex','--wrap=none','--no-highlight','--top-level-division=section'],input=md.encode()).decode()
doc=r"""\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage{lmodern,amsmath,amssymb,mathtools,booktabs,longtable,array,calc,microtype,xcolor}
\usepackage[margin=24mm,top=24mm,bottom=24mm]{geometry}
\usepackage{titlesec}
\definecolor{navy}{HTML}{10355C}
\definecolor{teal}{HTML}{006E73}
\usepackage[colorlinks=true,urlcolor=teal,linkcolor=teal,pdftitle={Ellipse rigidity via the tangent slope and disk rigidity on rational lemniscates},pdfauthor={Yohtaro Soga}]{hyperref}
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
{\color{teal}\sffamily\bfseries FLUID DYNAMICS / VORTEX PATCHES\par}
\vspace{3mm}
{\color{navy}\sffamily\bfseries\fontsize{23}{26}\selectfont\raggedright Ellipse rigidity via the tangent slope\\and disk rigidity on rational lemniscates\par}
\vspace{2mm}
{\large Yohtaro Soga}\quad Independent researcher\quad\href{mailto:gawakkyu0603@gmail.com}{gawakkyu0603@gmail.com}\par
{\small Submitted to OpenRSI-Physics on 31 December 2026 at 16:33:08 UTC.\\
Physics Commons \href{https://openrsi.foundation/openrsi-physics/commons/p/PC-091642/}{PC-91642}\quad \href{https://github.com/OpenRSI-Foundation/physics-commons/issues/16394}{Issue \#16394}\quad \href{https://github.com/gawakkyu0603-bit/physics/tree/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91642}{Submitted materials}\quad CC BY 4.0\par}
\medskip\hrule
"""
url="https://github.com/gawakkyu0603-bit/physics/blob/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91642/"
n=91642
files=['proof.md', 'equality.md', 'example.md', 'exterior.md', 'limits.md', 'rational.md', 'residue.md', 'all-levels.md']

for i,name in enumerate(files):
    md=(src/name).read_text('utf8')
    if n==91576 and name=='field/length11.md':
        md=md.replace('](proof.md)','](field/proof.md)')
    if not i:
        md=md.split('\n',1)[1].strip()
        md=re.sub(r'^Yohtaro Soga[^\n]*\n','',md).strip()
        md=re.sub(r'^## ','# ',md,flags=re.M)
        if n==91642:
            md='**Overview.** Tangent slope bounds give ellipse rigidity for smooth projective models and for immersed affine branches when the projective curve avoids the isotropic points. The final proof shows that every rotating patch on a rational lemniscate is a disk, including when infinity lies on the level. The general case is open.\n\n# A pole bound for the tangent direction\n\n'+md
        if n==91645:
            md=r'**Overview.** We give an analytic argument at exponent $1/2$ and then improve the exponent to $9/20$ with a rational certificate. The last section compares two quantitative hypotheses on affine images. The general $C^2$ question is open.'+'\n\n'+md
        if n==91576:
            md='**Overview.** For five parties and a purifier, the connectivity vector of a finite abelian $p$-group profile of total subgroup length at most eleven belongs to every cyclic-qudit cone. The transfer at length thirteen preserves the residue characteristic. The final two sections give separate results for six cyclic coordinates, including all codes at a prime square. The unrestricted cone question remains open.\n\n# Six subspaces of total rank at most four\n\n'+md
    else:
        doc+=(r'\par\bigskip' if n in (91613,91640) or (n==91642 and name in ('example.md','all-levels.md')) else r'\clearpage')+'\n'
    if n==91642 and name=='residue.md':
        md=md.replace('## Scope of the example',r'\clearpage'+'\n\n## Scope of the example')
    md=re.sub(r'\]\((?!https:)([\w./-]+)\)',lambda m:']('+url+m[1]+')' if (src/m[1]).is_file() else m[0],md)
    if n==91630:
        md=md.replace(r'\qquad m_0=1',r'\quad m_0=1')
    if n==91621:
        md=md.replace('A measured state space with a uniform obstruction to finite-dimensional approximation','A uniform obstruction to finite-dimensional approximation')
    if n==91627:
        md=md.replace(r'c_5=c_2/16,\quad c_6',r'c_5=c_2/16,'+'\n$$\n$$\n '+r'c_6')
        md=md.replace(r'\tag{10}'+'\n'+r' \end{split}',r'\end{split}\tag{10}')
    if n==91597:
        md=md.replace(r'z_0=-\rho,\quad',r'z_0=-\rho,'+'\n$$\n$$')
    if n==91610:
        md=md.replace(r'{split}',r'{aligned}')
    if n==91555:
        md=md.replace(r'\quad D_0=',r'\, D_0=').replace(r'\qquad D_0=',r'\, D_0=').replace(r'using $\frac12\int_0^1 y^{23/4}',r'using'+'\n$$\n'+r'\frac12\int_0^1 y^{23/4}').replace(r'1/2)/27$.',r'1/2)/27.'+'\n$$')
    if n==91573:
        md=md.replace(r'(-x,y),\qquad',r'(-x,y),'+ '\n$$\n$$').replace(r'C=\frac{(1+D)^2}{2D},\quad',r'C=\frac{(1+D)^2}{2D},'+'\n$$\n$$')
    if n==91558:
        md=md.replace(r'1.724<\rho<1.725,\quad',r'1.724<\rho<1.725,\\')
    if n==91547:
        md=md.replace(r'Clock remainder for $0<t\le k^2$','Clock remainder through the diffusive time').replace(r'A period-independent bound for $t\ge k^2$','A period-independent bound at later times')
    if n==91570:
        md=md.replace(r'The product and the mixture for $N\ge84$','The product and the mixture for sizes 84 and above')
    if n==91565:
        md=md.replace(r'H=I+L,\quad',r'H=I+L,\qquad').replace(r's^{m+1/2},\quad',r's^{m+1/2},\,').replace(r'pmatrix},\quad H=I+L,\qquad',r'pmatrix},\, H=I+L,\,').replace('The accompanying check_spheres.py','The script check_spheres.py')
    md=re.sub(r'(\\tag\{[^}]+\})\s*(\\end\{aligned\})',r'\2\1',md)
    body=latex(md).replace('–','--').replace('—','---').replace('é',r"\'{e}").replace('ô',r'\^{o}').replace('§',r'\S{}')
    body=re.sub(r'\\href\{(https:[^}]+)\}',lambda z:z[0].replace(r'\_','_'),body)
    if n==91630:
        body=body.replace('e19b5db23cf20',r'e19b5db\allowbreak{}23cf20')
    if n==91640:
        body=body.replace(r'\qquad q_i=f(X_i),\qquad M_i^0=',r'\quad q_i=f(X_i),\quad M_i^0=')
        if name=='rectangular/example.md':
            body=body.replace('the rectangular theorem in proof.md','the preceding rectangular theorem')
    if n==91613:
        body=body.replace('Ż',r'\.{Z}').replace('Ś',r"\'{S}")
    body=body.replace(r'\passthrough',r'\mbox')
    if n==91576 and name=='groups/square.md':
        body=r'\begingroup\setlength{\parskip}{.28em plus .10em minus .10em}\setlength{\abovedisplayskip}{6pt}\setlength{\belowdisplayskip}{6pt}'+'\n'+body+'\n'+r'\par\endgroup'
    if n==91548 and name=='extension.md':
        body=r'\begingroup\setlength{\parskip}{.28em plus .10em minus .10em}\setlength{\abovedisplayskip}{6pt}\setlength{\belowdisplayskip}{6pt}'+'\n'+body+'\n'+r'\par\endgroup'
    if n==91609:
        body=body.replace(r'\qquad C_a=2',r'\]\[ C_a=2').replace(r'2\cos(rv) f_j(Mv)',r'2\cos(rv)\allowbreak f_j(Mv)')
    if n==91549:
        if name=='README.md':
            body=body.replace(r'\section{Reproduction}',r'\small\section{Reproduction}')+'\n'+r'\normalsize'+'\n'
        body=body.replace("p=F'(y),\\quad \\lambda=rw,\\quad z=y^2t,\\quad","p=F'(y),\\quad \\lambda=rw,\\quad z=y^2t,\\]\n\\[")
        body=body.replace(r"\qquad 0<p'/p\le.051,\qquad",r"\]\[0<p'/p\le.051,\qquad")
        body=body.replace(r'M\int_J w_{k,N}<m\int_{I_\pm}',r'M\int_J w_{k,N}<\allowbreak m\int_{I_\pm}').replace('in either respective case','in each case')
    assert not re.search(r'\]\(https://github.com/gawakkyu',body)
    doc+=body+'\n'
doc+=r'\end{document}'+'\n'
(f/'main.tex').write_bytes(doc.encode())
subprocess.run(['tectonic','--keep-logs','main.tex'],cwd=f,check=True)
(f/'main.pdf').replace(f/'body.pdf')
(f/'main.log').replace(f/'body.log')
