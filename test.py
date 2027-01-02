#!/usr/bin/env python3
"""Unified smoke & exact-certificate verification across all five papers."""
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent

def run(cmd, cwd):
    print(f"[RUN] ({cwd.name}) {' '.join(cmd)}")
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout)
        print(r.stderr)
        sys.exit(r.returncode)
    print(f"[OK]  ({cwd.name})")

def main():
    # 1. Verify all 5 papers exist
    for d in [
        "01-repeat-readout",
        "02-delayed-readout-flags",
        "03-sequential-markov-readout",
        "04-pair-probe-design",
        "05-entanglement-depth-phase-tests",
    ]:
        p = ROOT / d
        assert (p / "paper.tex").is_file(), f"Missing {p/'paper.tex'}"
        assert (p / "paper.pdf").is_file(), f"Missing {p/'paper.pdf'}"

    # 2. Pure-Python exact checks (no external numpy/scipy required for 02 & 04)
    run([sys.executable, "verify.py"], ROOT / "02-delayed-readout-flags")
    run([sys.executable, "certificate.py"], ROOT / "04-pair-probe-design")
    # 3. Syntax check all remaining scripts
    for py in sorted(ROOT.rglob("*.py")):
        subprocess.run([sys.executable, "-m", "py_compile", str(py)], check=True)
    print("ALL_CHECKS_PASSED")

if __name__ == "__main__":
    main()
