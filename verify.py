"""Run the proof index, finite replays and structural checks. Python 3.12."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

base = Path(__file__).resolve().parent
lean = base / "lean"
plan = json.loads((lean / "coverage.json").read_text(encoding="utf-8"))
allowed = {"propext", "Classical.choice", "Quot.sound"}
env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")


def check(ok, reason):
    if not ok:
        raise SystemExit(reason)


def run(args, cwd):
    proc = subprocess.run(args, cwd=cwd, env=env, stderr=subprocess.STDOUT,
                          stdout=subprocess.PIPE, text=True, encoding="utf-8")
    check(proc.returncode == 0, proc.stdout)
    return proc.stdout.strip()



def returns(compile_sources):
    from lean.check_series import parse
    mapping = json.loads((lean/"returns.json").read_text())
    for path, names in mapping.items():
        src = base/path
        check(not re.search(r"\b(sorry|admit|native_decide|axiom)\b", src.read_text()), str(src))
        stored = src.with_suffix(".axioms.txt").read_text().strip()
        parse(stored, names, path)
        if compile_sources:
            actual = run(["lean", str(src)], lean)
            parse(actual, names, path)
            check(actual == stored, f"Compiler report differs for {path}")
    print("PASS:", sum(map(len, mapping.values())), "additional declarations" if compile_sources else "additional reports")

def check_index():
    returns(False)
    for number in range(1, 20):
        paths = list((base/"preprints").glob(f"{number:03d}-*"))
        check(len(paths) == 1, f"Missing or ambiguous article {number}")
        root = paths[0]
        for name in ("paper.tex", "paper.pdf", "README.md", "cite.bib"):
            check((root/name).is_file(), f"Missing {root/name}")
        check((root/"paper.pdf").read_bytes().startswith(b"%PDF-"), f"Bad PDF in {root}")
        tex = (root/"paper.tex").read_text(encoding="utf-8")
        title = re.search(r"\\newcommand\{\\articletitle\}\{([^}]+)\}", tex).group(1)
        for doc in (root/"README.md", root/"cite.bib", base/"README.md", base/"CONTENTS.md"):
            contents = doc.read_text(encoding="utf-8")
            check(title in contents and "Vajra Institute" in contents, f"Inconsistent {doc}")
        check("pdfauthor={Vajra Institute}" in tex, str(root))
    for path in base.rglob("*.md"):
        if any(p.startswith(".") for p in path.relative_to(base).parts):
            continue
        for target in re.findall(r"\]\(([^)\n]+)\)",path.read_text(encoding="utf-8")):
            if "://" in target or target.startswith("#"):
                continue
            check((path.parent/target.split("#")[0]).exists(), f"Broken link in {path}: {target}")
    print(run([sys.executable, "-B", "lean/check_series.py", "--reports"], base))
    print("PASS: nineteen preprint records, titles, local links and citations", flush=True)


def check_lean():
    ver = run(["lean", "--version"], lean)
    check("version " + plan["lean"] + "," in ver, ver)
    check((lean / "lean-toolchain").read_text().strip() ==
          "leanprover/lean4:v" + plan["lean"], "Check lean-toolchain")
    print(ver, flush=True)
    check(set(plan["files"]) == {p.name for p in lean.glob("*.lean")}, "Check declaration map")
    returns(True)
    total = 0
    for name, claims in plan["files"].items():
        src = (lean / name).read_text(encoding="utf-8")
        check(not re.search(r"\b(sorry|admit|native_decide|axiom)\b", src),
              "Unexpected declaration or proof placeholder in " + name)
        output = run(["lean", name], lean)
        seen = set()
        for line in output.splitlines():
            match = re.fullmatch(r"'([^']+)' depends on axioms: \[([^\]]*)\]", line)
            check(match, "Unexpected Lean output: " + line)
            claim, axioms = match.groups()
            used = set(axioms.split(", ")) if axioms else set()
            check(used <= allowed, "Unexpected axiom for " + claim)
            check(claim not in seen, "Duplicate report for " + claim)
            seen.add(claim)
            print(line)
        check(seen == set(claims), "Coverage differs from axiom reports for " + name)
        total += len(seen)
    print(f"PASS: {total} mapped Lean declarations", flush=True)


def replay(exact):
    files = sorted((base/"preprints").glob("*/replay/*.py"))
    for program in files:
        root = program.parent
        expected = {"trees.py": "min.txt", "check.py": "expected.txt"}.get(program.name)
        if bool(expected) != exact:
            continue
        print("\n",program.relative_to(base),flush=True)
        output = run([sys.executable, "-B", program.name], root)
        if exact:
            check(output == (root / expected).read_text(encoding="utf-8").strip(),
                  "Output changed:\n" + output)
        print(output, flush=True)
    print("PASS: exact replays" if exact else "PASS: numerical replays", flush=True)


def hashes():
    for line in (base/"SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        check(hashlib.sha256((base/name).read_bytes()).hexdigest() == digest, f"Changed: {name}")
    print("PASS: release file hashes", flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tasks",nargs="*",help="index, lean, exact, numerical or hashes")
    args=parser.parse_args()
    check(sys.version_info >= (3,10), "Use Python 3.10 or newer")
    check(sys.flags.optimize == 0, "Enable assertions")
    stages={"index":check_index, "lean":check_lean, "exact":lambda: replay(True),
            "numerical":lambda: replay(False), "hashes":hashes}
    for task in args.tasks or ["index","lean","exact","numerical"]:
        check(task in stages, f"Unknown check: {task}")
        stages[task]()
