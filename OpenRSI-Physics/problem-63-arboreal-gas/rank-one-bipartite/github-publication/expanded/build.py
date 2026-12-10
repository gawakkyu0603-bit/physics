"""Build and package the Frontier 63 rank-one forest paper from intact reviewed sources.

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
BASE = "Problem-63-rank-one"
MS_HASH = "ec715b93282a4c8a87718ac89f663bdee46f2cd60ed08f52666591efe1139390"
TITLE = "Coefficientwise negative edge correlation for rank-one weighted forests on four-by-n complete bipartite graphs"
PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern,amsmath,amssymb}
\usepackage[a4paper,margin=24mm,top=26mm,bottom=24mm,headheight=14pt]{geometry}
\usepackage{xcolor,fancyhdr}
\definecolor{ink}{HTML}{17314C}
\definecolor{accent}{HTML}{135575}
\usepackage[colorlinks=true,linkcolor=accent,urlcolor=accent]{hyperref}
\hypersetup{pdftitle={Coefficientwise negative edge correlation for rank-one weighted forests on four-by-n complete bipartite graphs},pdfauthor={Yohtaro Soga}}
\pagestyle{fancy}\fancyhf{}
\fancyhead[L]{\small\color{ink}Frontier Problem 63 \enspace|\enspace Weighted forests}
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
    if hashlib.sha256((source/"SHA256SUMS").read_bytes()).hexdigest() != "d04516bb61f3292febfd42edf00f7f0bcdc88d427bb17b90e8269c9614e2ad04":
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
    if actual != set(listed)|{"SHA256SUMS"} or listed["proof.md"] != MS_HASH:
        raise ValueError("Expected the complete approved Problem 63 source tree.")
    return (source/"proof.md").read_text(encoding="utf-8")


def inline(text):
    """Convert only the Markdown constructs used in the fixed approved text."""
    text = text.replace("#", r"\#")
    text = re.sub(r"\[([^]\n]+)\]\((https?://[^)\s]+)\)",
                  lambda m: r"\href{" + m[2] + "}{" + m[1] + "}", text)
    text = re.sub(r"\x60([^\x60]+)\x60",
                  lambda m: r"\texttt{" + m[1].replace("_", r"\_") + "}", text)
    text = re.sub(r"\*\*([^*\n]+)\*\*", lambda m: r"\textbf{" + m[1] + "}", text)
    text = re.sub(r"\*([^*\n]+)\*", lambda m: r"\emph{" + m[1] + "}", text)
    return text


def typeset(raw, url, posted, sources):
    lines = raw.splitlines()
    assert lines[0] == "# " + TITLE and lines[2] == "Yohtaro Soga, Independent researcher"
    body_lines = []
    display = False
    in_table = False
    for line in lines[3:]:
        if line.startswith("|"):
            cells = [c.strip() for c in line.strip("|").split("|")]
            if not in_table:
                in_table = True
                body_lines += [r"\begin{center}\small",
                               r"\begin{tabular}{@{}lrrrr@{}}\hline",
                               r"Marked positions & Positive & Negative & Minimum positive & Maximum\\ \hline"]
            elif not cells[0].startswith("---"):
                body_lines.append(" & ".join(cells) + r" \\")
            continue
        if in_table:
            body_lines.extend([r"\hline\end{tabular}", r"\end{center}"])
            in_table = False
        if line == "$$":
            body_lines.append(r"\]" if display else r"\[")
            display = not display
        elif line.startswith("## "):
            body_lines.append(r"\section*{" + line[3:] + "}")
        elif display:
            body_lines.append(line)
        else:
            body_lines.append(inline(line))
    assert not display and not in_table
    body = "\n".join(body_lines)
    # Break the long coefficient expansion at a multiplication point.
    body = body.replace(r"\Delta=\sum_{U\subseteq [n]", r"\begin{aligned}\Delta&=\sum_{U\subseteq [n]")
    body = body.replace(r"C_{\mathrm{sort}(d),\alpha,r}" + "\n ",
                        r"C_{\mathrm{sort}(d),\alpha,r}\\" + "\n " + r"&\qquad{}\times ")
    body = body.replace(r"\prod_{j\in U}t_j^{d_j}.", r"\prod_{j\in U}t_j^{d_j}.\end{aligned}")
    # Preserve the source notes with the package and supply linked citations in the paper.
    citations = []
    for row in sources.splitlines():
        if row.startswith("| ") and "](" in row:
            title, details = row.strip("|").split("|")
            urls = re.findall(r"\[[^]]+\]\((https?://[^)\s]+)\)", details)
            citations.append(r"\item\href{" + urls[0].replace("#", r"\#") + "}{" +
                             inline(title.strip()) + "}.")
    assert len(citations) == 8
    body += "\n" + r"\section*{References}" + "\n" + r"\begin{enumerate}" + "\n"
    body += "\n".join(citations) + "\n" + r"\end{enumerate}" + "\n"
    if url:
        stamp = posted.strftime("%Y-%m-%d %H:%M:%S UTC")
        status = "Submitted to OpenRSI-Physics on "+stamp+r". \href{"+url.replace("#",r"\#")+r"}{Public submission in Issue \#150}."
    else:
        status = "Local preview. The public filing record is pending verification."
    heading = r"{\raggedright\LARGE\bfseries\color{ink}"+TITLE+r"\par}"+"\n"
    heading += r"\smallskip Yohtaro Soga \hfill Independent researcher\par"+"\n"
    heading += r"{\small Manuscript dated 10 December 2026.\par "+status+r"\par}"+"\n"+r"\medskip"
    return PREAMBLE+heading+"\n"+body+"\n"+r"\end{document}"+"\n"


def run(source, target, url, posted):
    raw = read_source(source)
    text = typeset(raw, url, posted, (source/"sources.md").read_text(encoding="utf-8"))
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
        readme = f"""# Frontier Problem 63, rank-one weighted forests

Yohtaro Soga, Independent researcher

{status}

The [typeset paper]({BASE}-paper.pdf) reproduces the [approved manuscript](submitted-materials/proof.md). The fifteen files in `submitted-materials/` are preserved byte for byte. The [research instructions](submitted-materials/README.md) cover the standard-library checks, the official control and the licenses. The [source references](submitted-materials/sources.md) and [independent audit](submitted-materials/audit/review.md) accompany the proof.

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
    if args.comment_url and not re.fullmatch(r"https://github\.com/OpenRSI-Foundation/physics-commons/issues/150#issuecomment-[1-9]\d*",args.comment_url):
        parser.error("The public record must be a comment in the Problem 63 Issue #150.")
    dt = datetime.strptime(args.posted_utc,"%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc) if args.posted_utc else None
    run(args.source.resolve(),args.out.resolve(),args.comment_url,dt)
