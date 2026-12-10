"""Build and package the PC-621 two-terminal rotor paper from intact reviewed sources.

Requires Python 3.10+ and pdflatex with the standard article, amsmath, geometry,
xcolor, hyperref, fancyhdr and lmodern packages. Local processing only.
"""

import argparse
from datetime import datetime, timezone
import hashlib
from pathlib import Path
import os
import re
import shutil
import subprocess
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED


HERE = Path(__file__).resolve().parent
BASE = "PC-621-two-terminal"
MS_HASH = "1ae84c5e99522232435c02550806b1384c4ca86ba0ffbc15fb6a2f92ed10d560"
TITLE = "Conditional total positivity of nonlocal pair observables in a two-terminal rotor network"
PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern,amsmath,amssymb}
\usepackage[a4paper,margin=24mm,top=26mm,bottom=24mm,headheight=14pt]{geometry}
\usepackage{xcolor,fancyhdr}
\definecolor{ink}{HTML}{17314C}
\definecolor{accent}{HTML}{135575}
\usepackage[colorlinks=true,linkcolor=accent,urlcolor=accent]{hyperref}
\hypersetup{pdftitle={Conditional total positivity of nonlocal pair observables in a two-terminal rotor network},pdfauthor={Yohtaro Soga}}
\pagestyle{fancy}\fancyhf{}
\fancyhead[L]{\small\color{ink}PC-621 \enspace|\enspace Classical rotor networks}
\fancyfoot[R]{\small\thepage}
\renewcommand{\headrulewidth}{0.3pt}
\setlength{\parindent}{0pt}\setlength{\parskip}{5pt plus 1pt minus 1pt}
\setlength{\emergencystretch}{1.7em}
\setlength{\abovedisplayskip}{8pt}\setlength{\belowdisplayskip}{8pt}
\raggedbottom
\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15
\begin{document}
"""


def read_source(source):
    listed = {}
    for line in (source/"SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ",1)
        path = source/name
        if (not path.resolve().is_relative_to(source.resolve())
                or hashlib.sha256(path.read_bytes()).hexdigest() != digest):
            raise ValueError(f"Source digest or path mismatch for {name}")
        listed[name] = digest
    actual = {p.relative_to(source).as_posix() for p in source.rglob("*") if p.is_file()}
    if actual != set(listed)|{"SHA256SUMS"} or listed["paper.md"] != MS_HASH:
        raise ValueError("Expected the complete approved PC-621 source tree.")
    return (source/"paper.md").read_text(encoding="utf-8")


def link(match):
    label, url = match.groups()
    return r"\href{" + url.replace("#",r"\#") + "}{" + label.replace("#",r"\#")+"}"


def typeset(raw, url, posted):
    lines = raw.splitlines()
    assert lines[0] == "# " + TITLE and lines[2] == "Yohtaro Soga · Independent researcher"
    body = "\n".join(lines[3:])
    source_url = "https://github.com/gawakkyu0603-bit/physics/blob/d4c7efde66b75508e3f68112f532b2350b1ad9ac/OpenRSI-Physics/physics-commons-pc621/two-terminal/"
    for name in ("sources.md", "check.py"):
        body = body.replace("](" + name + ")", "](" + source_url + name + ")")
    body = re.sub(r"\[([^]\n]+)\]\((https?://[^)\s]+)\)",link,body)
    body = re.sub(r"(?m)^### (.+)$",lambda m:r"\section*{"+m[1]+"}",body)
    body = re.sub(r"\*([^*\n]+)\*",lambda m:r"\emph{"+m[1]+"}",body)
    body = re.sub(r"(?ms)^\$\$\s*\n(.*?)\n\$\$$",lambda m:r"\["+"\n"+m[1]+"\n"+r"\]",body)
    body = body.replace(r"H(z)=\sum_{i\ge0}",r"\begin{gathered}H(z)=\sum_{i\ge0}")
    body = body.replace(r",\quad U_j(t)=",r",\\ U_j(t)=")
    body = body.replace(r"+2p_jq_j z .",r"+2p_jq_j z .\end{gathered}")
    if url:
        stamp = posted.strftime("%Y-%m-%d %H:%M:%S UTC")
        status = "Submitted to OpenRSI-Physics on "+stamp+r". \href{"+url.replace("#",r"\#")+r"}{Public submission in Issue \#143}."
    else:
        status = "Local preview. The public filing record is pending verification."
    heading = r"{\raggedright\LARGE\bfseries\color{ink}"+TITLE+r"\par}"+"\n"
    heading += r"\smallskip Yohtaro Soga \hfill Independent researcher\par"+"\n"
    heading += r"{\small Manuscript dated 10 December 2026.\par "+status+r"\par}"+"\n"+r"\medskip"
    return PREAMBLE+heading+"\n"+body+"\n"+r"\end{document}"+"\n"


def run(source, target, url, posted):
    raw = read_source(source)
    text = typeset(raw, url, posted)
    timestamp = posted or datetime(2026,12,10,tzinfo=timezone.utc)
    if target.exists():
        raise FileExistsError(f"Choose a fresh output directory: {target}")
    if target.resolve().is_relative_to(source.resolve()):
        raise ValueError("Output must be outside the original materials directory.")
    target.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as workspace:
        stage = Path(workspace)
        expanded = stage/"delivery"/"expanded"
        expanded.mkdir(parents=True)
        build = stage/"tex"
        build.mkdir()
        (build/"paper.tex").write_text(text,encoding="utf-8",newline="\n")
        env = {**os.environ,"SOURCE_DATE_EPOCH":str(int(timestamp.timestamp())),"FORCE_SOURCE_DATE":"1","TZ":"UTC"}
        for _ in range(2):
            result = subprocess.run(["pdflatex","-halt-on-error","-interaction=nonstopmode",
                                     "-no-shell-escape","paper.tex"],cwd=build,env=env,
                                    stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if result.returncode:
                raise RuntimeError(result.stdout.decode(errors="replace")[-3200:])
        log = (build/"paper.log").read_text(errors="replace")
        if "Overfull \\hbox" in log or "Missing character:" in log:
            raise ValueError("\n".join(line for line in log.splitlines()
                                        if "Overfull" in line or "Missing character" in line))
        shutil.copytree(source,expanded/"submitted-materials")
        shutil.copyfile(build/"paper.pdf",expanded/(BASE+"-paper.pdf"))
        shutil.copyfile(build/"paper.tex",expanded/"paper.tex")
        shutil.copyfile(__file__,expanded/"build.py")
        stamp = posted.strftime("%Y-%m-%dT%H:%M:%SZ") if posted else None
        status = (f"Submitted to OpenRSI-Physics on {stamp}. [Public comment]({url})."
                  if url else "Local preview. The public filing record is pending verification.")
        args = f"--comment-url '{url}' --posted-utc '{stamp}'" if url else "--preview"
        readme = f"""# PC-621 · two-terminal rotor networks

Yohtaro Soga, Independent researcher

{status}

The [typeset paper]({BASE}-paper.pdf) reproduces the [approved manuscript](submitted-materials/paper.md). The twelve files in `submitted-materials/` are preserved byte for byte. The [research instructions](submitted-materials/README.md) cover the determinant, angular and independent reproducibility checks and the licenses. The [source references](submitted-materials/sources.md) and [independent audit](submitted-materials/review.md) accompany the proof.

To rebuild the PDF, ZIP and expanded files with Python 3.10+ and pdfLaTeX, run from this folder into a fresh output directory.

    python build.py --source submitted-materials --out ../rebuilt {args}

Text and data are licensed under CC BY 4.0. The code is licensed under Apache-2.0. PDF and ZIP byte identity depends on matching the TeX and compression environments.
"""
        (expanded/"README.md").write_text(readme,encoding="utf-8",newline="\n")
        files = sorted(p for p in expanded.rglob("*") if p.is_file())
        checks = "".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(expanded).as_posix()}\n" for p in files)
        (expanded/"SHA256SUMS").write_text(checks,encoding="utf-8",newline="\n")
        zip_path = stage/"delivery"/(BASE+"-reproducibility.zip")
        with ZipFile(zip_path,"w",compression=ZIP_DEFLATED,compresslevel=9) as archive:
            for p in sorted(expanded.rglob("*")):
                if p.is_file():
                    entry = ZipInfo(p.relative_to(expanded).as_posix(),timestamp.timetuple()[:6])
                    entry.create_system = 3
                    entry.external_attr = 0o100644 << 16
                    archive.writestr(entry,p.read_bytes(),compress_type=ZIP_DEFLATED,compresslevel=9)
        with ZipFile(zip_path) as archive:
            paths = sorted(p.relative_to(expanded).as_posix() for p in expanded.rglob("*") if p.is_file())
            assert paths == sorted(archive.namelist()) and archive.testzip() is None
            for path in paths:
                assert archive.read(path) == (expanded/path).read_bytes()
        (stage/"delivery").rename(target)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,default=HERE/"submitted-materials")
    parser.add_argument("--out",type=Path,required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--preview",action="store_true")
    group.add_argument("--comment-url")
    parser.add_argument("--posted-utc")
    args = parser.parse_args()
    if bool(args.posted_utc) != bool(args.comment_url):
        parser.error("Provide the real comment URL and UTC posting time together.")
    if args.comment_url and not re.fullmatch(r"https://github\.com/OpenRSI-Foundation/physics-commons/issues/143#issuecomment-[1-9]\d*",args.comment_url):
        parser.error("The public record must be a comment in the PC-621 Issue #143.")
    dt = datetime.strptime(args.posted_utc,"%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc) if args.posted_utc else None
    run(args.source.resolve(),args.out.resolve(),args.comment_url,dt)
