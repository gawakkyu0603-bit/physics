"""Build and package the Frontier 99 finite sharing paper from intact reviewed sources.

Requires Python 3.10+ and pdfLaTeX or Tectonic with the standard article, amsmath,
geometry, xcolor, hyperref, fancyhdr and lmodern packages. Local processing only.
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
BASE = "Problem-99-ppt-sharing"
MS_HASH = "51bf7df8c7b227bf696ed646dab6ce5d64d426a16f5e1d9b28c6b54b556ea02f"
TITLE = "A finite sharing obstruction from product vectors in a state kernel"
PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern,amsmath,amssymb}
\usepackage[a4paper,margin=24mm,top=26mm,bottom=24mm,headheight=14pt]{geometry}
\usepackage{xcolor,fancyhdr}
\definecolor{ink}{HTML}{17314C}
\definecolor{accent}{HTML}{135575}
\usepackage[colorlinks=true,linkcolor=accent,urlcolor=accent]{hyperref}
\hypersetup{pdftitle={A finite sharing obstruction from product vectors in a state kernel},pdfauthor={Yohtaro Soga}}
\pagestyle{fancy}\fancyhf{}
\fancyhead[L]{\small\color{ink}Frontier Problem 99 \enspace|\enspace Quantum channels}
\fancyfoot[R]{\small\thepage}
\renewcommand{\headrulewidth}{0.3pt}
\setlength{\parindent}{0pt}\setlength{\parskip}{5pt plus 1pt minus 1pt}
\setlength{\emergencystretch}{1.7em}
\setlength{\abovedisplayskip}{8pt}\setlength{\belowdisplayskip}{8pt}
\raggedbottom
\ifdefined\pdfinfoomitdate\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=15\fi
\begin{document}
"""


def read_source(source):
    if hashlib.sha256((source/"SHA256SUMS").read_bytes()).hexdigest() != "fb9a6a42618384e6a1e6a6b1cb08b34b0597231f202cb01eb8732d1846dc14d4":
        raise ValueError("Expected the reviewed source manifest.")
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
        raise ValueError("Expected the complete approved Problem 99 source tree.")
    return (source/"paper.md").read_text(encoding="utf-8")


def prose(text):
    """Typeset the limited Markdown outside, but never inside, inline math."""
    text = text.replace("#", r"\#").replace("\u00b7", r"\textperiodcentered{}")
    text = text.replace("\u2013", "--").replace("\u2014", "---")
    text = text.replace("\u00a7", r"\S{}").replace("\u0110", r"\DJ{}")
    text = text.replace("\u0107", r"\'c")
    text = re.sub(r"\[([^]\n]+)\]\((https?://[^)\s]+)\)",
                  lambda m: r"\href{" + m[2] + "}{" + m[1] + "}", text)
    text = re.sub(r"\*\*([^*\n]+)\*\*", lambda m: r"\textbf{" + m[1] + "}", text)
    return text


def typeset(raw, url, posted):
    lines = raw.splitlines()
    assert lines[0] == "# " + TITLE and lines[2] == "Yohtaro Soga \u00b7 Independent researcher"
    body_lines = []
    display = False
    for line in lines[3:]:
        if line == "$$":
            body_lines.append(r"\]" if display else r"\[")
            display = not display
        elif line.startswith("### "):
            body_lines.append(r"\section*{" + line[4:] + "}")
        elif display:
            body_lines.append(line)
        else:
            segments = re.split(r"(\$[^$\n]+\$)", line)
            body_lines.append("".join(part if part.startswith("$") else prose(part)
                                      for part in segments))
    assert not display
    body = "\n".join(body_lines)
    if url:
        stamp = posted.strftime("%Y-%m-%d %H:%M:%S UTC")
        status = "Submitted to OpenRSI-Physics on "+stamp+r". \href{"+url.replace("#",r"\#")+r"}{Public submission in Issue \#" + url.rsplit("/",1)[1] + "}."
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
        if shutil.which("pdflatex"):
            commands = [["pdflatex","-halt-on-error","-interaction=nonstopmode",
                         "-no-shell-escape","paper.tex"]] * 2
        elif shutil.which("tectonic"):
            commands = [["tectonic","--keep-logs","paper.tex"]]
        else:
            raise RuntimeError("Install pdfLaTeX or Tectonic before typesetting the paper.")
        for command in commands:
            result = subprocess.run(command,cwd=build,env=env,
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
        status = (f"Submitted to OpenRSI-Physics on {stamp}. [Public Issue]({url})."
                  if url else "Local preview. The public filing record is pending verification.")
        args = f"--issue-url '{url}' --posted-utc '{stamp}'" if url else "--preview"
        readme = f"""# Frontier Problem 99, finite sharing of quantum marginals

Yohtaro Soga, Independent researcher

{status}

The [typeset paper]({BASE}-paper.pdf) reproduces the [approved manuscript](submitted-materials/paper.md). The fourteen files in `submitted-materials/` are preserved byte for byte. The [research instructions](submitted-materials/README.md) cover the standard-library checks, the official control and the licenses. The [source references](submitted-materials/sources.md) and [independent audit](submitted-materials/review.md) accompany the proof.

The [submitted source manifest](submitted-materials/SHA256SUMS) has SHA-256 fb9a6a42618384e6a1e6a6b1cb08b34b0597231f202cb01eb8732d1846dc14d4. The [public materials directory](https://github.com/gawakkyu0603-bit/physics/tree/f5442f338ed6517bfd9d00cdd6e724bc0b102aef/OpenRSI-Physics/problem-99-ppt-sharing) is pinned to the commit that published the fourteen originals. The included two-dimensional control scores A/L0, zero points. A separately obtained benchmark certificate is needed only for the optional independent reproduction of the earlier ten-output result.

To rebuild the PDF, ZIP and expanded files with Python 3.10+ and pdfLaTeX or Tectonic, run from this folder into a fresh output directory.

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
    group.add_argument("--issue-url")
    parser.add_argument("--posted-utc")
    args = parser.parse_args()
    if bool(args.posted_utc) != bool(args.issue_url):
        parser.error("Provide the real Issue URL and UTC posting time together.")
    if args.issue_url and not re.fullmatch(r"https://github\.com/OpenRSI-Foundation/physics-commons/issues/[1-9]\d*",args.issue_url):
        parser.error("The public record must be a new Issue in the organizer repository.")
    dt = datetime.strptime(args.posted_utc,"%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc) if args.posted_utc else None
    run(args.source.resolve(),args.out.resolve(),args.issue_url,dt)
