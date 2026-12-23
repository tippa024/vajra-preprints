"""Check the per-paper proof files for 005–011 and 017–019 with Lean 4.35.0."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile

base = Path(__file__).resolve().parents[1]
project = base / "lean/series"
plan = json.loads((project / "coverage.json").read_text(encoding="utf-8"))
allowed = {"propext", "Classical.choice", "Quot.sound"}


def check(ok, message):
    if not ok:
        raise SystemExit(message)


def run(command, directory):
    p = subprocess.run(command, cwd=directory, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True, encoding="utf-8")
    check(p.returncode == 0, p.stdout)
    return p.stdout


def parse(report, expected, name):
    seen = set()
    for line in report.strip().splitlines():
        m = re.fullmatch(r"'([^']+)' (?:does not depend on any axioms|depends on axioms: \[([^]]*)\])", line)
        check(m, f"{name}: unexpected output {line}")
        claim, raw = m.groups()
        check(claim not in seen, f"{name}: repeated {claim}")
        seen.add(claim)
        used = set(raw.split(", ")) if raw else set()
        check(used <= allowed, f"{claim}: {used - allowed}")
    check(seen == set(expected) and len(seen) == len(expected) > 0,
          f"{name}: reports differ from index {seen ^ set(expected)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--reports", action="store_true", help="validate stored reports without compiling")
    mode.add_argument("--setup", type=Path, help="offline Lake module setup JSON in PROJECT/setup/")
    args = parser.parse_args()
    files = {p.relative_to(base).as_posix() for p in base.glob("preprints/*/replay/*.lean")}
    added = set(json.loads((base/"lean/returns.json").read_text()))
    check(files == set(plan["files"]) | added and not (added & set(plan["files"])), "Proof files differ from index")
    check((project/"lean-toolchain").read_text().strip() == "leanprover/lean4:v"+plan["lean"],
          "Wrong compiler pin")
    check(plan["mathlib"] in (project/"lakefile.toml").read_text(), "Wrong Mathlib pin")
    if not args.reports:
        version = run(["lean", "--version"], project)
        check("version "+plan["lean"]+"," in version, version)
    total = 0
    for name, claims in plan["files"].items():
        p = base / name
        src = p.read_text(encoding="utf-8")
        check(not re.search(r"\b(sorry|admit|native_decide|axiom)\b", src), name)
        statements = re.findall(r"^#print axioms (\S+)", src, re.M)
        check(statements == [c.rsplit(".", 1)[-1] for c in claims], name)
        stored = p.with_suffix(".axioms.txt").read_text(encoding="utf-8")
        parse(stored, claims, name)
        if not args.reports:
            if "public import Mathlib" not in src:
                output = run(["lean", str(p)], project)
            elif args.setup:
                setup = args.setup.resolve()
                data = json.loads(setup.read_text(encoding="utf-8"))
                data["name"] = p.stem
                with tempfile.TemporaryDirectory() as scratch:
                    target = Path(scratch)/"module.json"
                    target.write_text(json.dumps(data), encoding="utf-8")
                    output = run(["lean", "--setup", str(target), str(p)], setup.parent.parent)
            else:
                output = run(["lake", "env", "lean", str(p)], project)
            parse(output, claims, name)
            if int(p.parents[1].name[:3]) >= 17:
                check(output.strip() == stored.strip(), f"Changed compiler report for {name}")
        print(f"{name}  {len(claims)}", flush=True)
        total += len(claims)
    print("PASS:", total, "stored axiom reports" if args.reports else "fresh Lean axiom reports")


if __name__ == "__main__":
    main()
