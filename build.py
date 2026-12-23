"""Rebuild any paper, or all nineteen, with Python 3.10+ and XeLaTeX."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

base = Path(__file__).resolve().parent
inputs = sorted((base / "preprints").glob("*/paper.tex"))
wanted = {str(int(s)).zfill(3) for s in sys.argv[1:]}
if wanted - {p.parent.name[:3] for p in inputs}:
    raise SystemExit("Choose a paper number from 1 to 19")
with tempfile.TemporaryDirectory() as tmp:
    env = os.environ.copy()

    env.setdefault("FORCE_SOURCE_DATE", "1")
    fmt = subprocess.run(["kpsewhich", "-engine=xetex", "-format=fmt", "xelatex.fmt"],
                         capture_output=True, text=True).stdout
    if not fmt.strip():
        env.setdefault("TEXMF", "{/usr/share/texmf,/etc/texmf,/usr/share/texlive/texmf-dist}")
        subprocess.run(["xetex", "-ini", "-etex", "-jobname=xelatex", "-progname=xelatex",
                        "-interaction=nonstopmode", "xelatex.ini"], env=env, cwd=tmp,
                       stdout=subprocess.DEVNULL, check=True)
        env["TEXFORMATS"] = tmp + os.pathsep
    for p in inputs:
        if wanted and p.parent.name[:3] not in wanted:
            continue
        work = Path(tmp) / p.parent.name
        work.mkdir()
        shutil.copy(p, work / "paper.tex")
        for figure in p.parent.glob("*.pdf"):
            if figure.name != "paper.pdf":
                shutil.copy(figure, work / figure.name)
        date = "1797984000" if int(p.parent.name[:3]) >= 16 else "1797897600" if int(p.parent.name[:3]) >= 12 else "1797811200" if int(p.parent.name[:3]) >= 5 else "1797206400"
        env["SOURCE_DATE_EPOCH"] = os.environ.get("SOURCE_DATE_EPOCH", date)
        for _ in range(2):
            pr = subprocess.run(["xetex", "-fmt=xelatex", "-no-shell-escape", "-halt-on-error",
                                 "-interaction=nonstopmode", "paper.tex"], env=env, cwd=work,
                                capture_output=True, text=True)
            if pr.returncode:
                raise RuntimeError(pr.stdout[-2600:])
        log = (work / "paper.log").read_text()
        for line in log.splitlines():
            if any(term in line for term in ("Overfull", "Missing character", "undefined","Warning:")):
                print(line)
        shutil.copyfile(work / "paper.pdf", p.with_suffix(".pdf"))
        print("Built", p.parent.name, flush=True)
