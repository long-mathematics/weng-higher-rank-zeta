"""Reproduce the exact computations in the accompanying research note."""

from pathlib import Path
import subprocess
import sys


def main():
    base = Path(__file__).resolve().parent
    scripts = (
        "check_sl4_middle.py",
        "check_sl4_family.py",
        "check_weyl_residues.py",
        "check_trace_polynomials.py",
        "check_rank3_periods.py",
        "check_short_identity.py",
        "check_curve_examples.py",
    )
    for script in scripts:
        print(f"\n{script}", flush=True)
        subprocess.run([sys.executable, str(base / script)], check=True)


if __name__ == "__main__":
    main()
