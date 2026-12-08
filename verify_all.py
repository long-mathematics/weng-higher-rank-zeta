"""Run all in-tree finite-field Weng checks with assertions enabled."""

import json
import re
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DERIVED = ROOT / "research/derived-rh/verification"
EXTENSIONS = ROOT / "research/extensions/verification"
STABILITY = ROOT / "research/stability"
BASE = ROOT / "verification"


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def receipts():
    for version, directory, count in [("2612.00486v1", BASE, 6), ("2612.00498v1", STABILITY, 8)]:
        folder = ROOT / "submissions"
        files = json.loads((folder / f"{version}.json").read_text())["files"]
        require(len(files) == count, f"incomplete receipt for {version}")
        for name, digest in files.items():
            if name == "anc/reproduction.json":
                path = folder / f"{version}-reproduction.json"
            elif name.startswith("anc/"):
                path = directory / Path(name).name
            else:
                path = (ROOT if directory == BASE else directory) / name
            require(sha256(path.read_bytes()).hexdigest() == digest, f"SHA-256 mismatch for {path}")
        print(f"{version} matched all {count} file hashes", flush=True)


def run(path):
    command = ["gp", "-fq"] if path.suffix == ".gp" else [sys.executable, "-B"]
    command.append(path.name)
    if path.name == "check_resultants.py":
        command.append("--direct")
    result = subprocess.run(command, check=False, cwd=path.parent, capture_output=True, text=True)
    require(
        result.returncode == 0 and result.stdout.strip() and not result.stderr,
        f"{path.name} failed or emitted diagnostics\n{result.stdout}{result.stderr}",
    )
    print(f"Finished {path.relative_to(ROOT)}", flush=True)
    return result.stdout


def transcripts(logs):
    # These transcripts include every prefix, the GP completion line and the
    # seven Weyl, trace and curve checks. GP exit status alone is insufficient.
    for folder in (DERIVED, EXTENSIONS):
        expected = (folder / "verification.txt").read_text()
        if folder == DERIVED:
            actual = "\n".join(
                f"$ {command} verification/{name}\n{logs[name]}"
                for command, name in [
                    ("python3 -B", "verify.py"),
                    ("python3 -B", "crosscheck.py"),
                    ("gp -fq", "audit.gp"),
                ]
            )
        else:
            names = re.findall(r"^check_\w+\.py$", expected, re.MULTILINE)
            require(
                Counter(names) == Counter(p.name for p in folder.glob("check_*.py")),
                "extension inventory",
            )
            actual = "".join(f"\n{name}\n{logs[name]}" for name in names)
        require(actual == expected, f"output differs from {folder}/verification.txt")


def coverage(logs):
    for name, marker in {
        "verify_phase.py": "445859375/1019215872 < 1/2.",
        "rank3_crosscheck.py": "Exact component minima:",
        "check_determinants.py": "Symbolic elliptic boundary identities pass in ranks 3 and 4.",
        "check_boundary_cancellation.py": "rational contour checks passed.",
    }.items():
        require(marker in logs[name], f"{name} incomplete output")

    phase = re.findall(r"g=(\d+), q=(\d+), n=(\d+):", logs["verify_phase.py"])
    expected = [(3, 2, n) for n in range(7, 20)] + [
        (g, q, n) for g, q in [(3, 3), (4, 2)] for n in (5, 6)
    ]
    require(Counter(tuple(map(int, row)) for row in phase) == Counter(expected), "phase coverage")
    require(
        "215 ordinary inputs and 860 strict sextics" in logs["verify_sextics.py"]
        and "All 860 Taylor" in logs["check_sextics_independent.py"]
        and "215 sextics pass" in logs["rank3_crosscheck.py"],
        "sextic coverage",
    )

    require(
        sum(map(int, re.findall(r"checked (\d+) phase bounds", logs["check_phase_independent.py"])))
        == 17,
        "independent phase coverage",
    )
    contour = logs["check_contours.py"].splitlines()
    require(
        len(contour) == 13 and contour[0] == "All ranks from 80 pass the analytic tail bounds.",
        "contour ranges",
    )
    require(logs["check_composition_audit.py"].count("disk checks passed.") == 2, "Schur controls")
    require(
        logs["check_stability.py"].count("exactly one half-sum root") == 2, "central isolations"
    )

    cases = {(2, 2): range(3, 9), (2, 3): range(3, 7), (2, 4): (3, 5), (3, 2): (3, 4), (3, 3): (3,)}
    cubes = [
        (q, g, n, k) for (q, g), ranks in cases.items() for n in ranks for k in range(g // 2 + 1)
    ]
    for name, total, depth in [("check_families.py", 1864, 15), ("check_half_families.py", 77, 5)]:
        rows = [tuple(map(int, re.findall(r"\d+", line))) for line in logs[name].splitlines()]
        require(Counter(row[:4] for row in rows) == Counter(cubes), f"{name} parameter cubes")
        require(
            sum(row[4] for row in rows) == total and max(row[5] for row in rows) == depth,
            f"{name} subdivision totals",
        )
        if name == "check_half_families.py":
            require(all(row[6:] == (1,) for row in rows), "endpoint coverage")

    elliptic = logs["check_half_elliptic.py"]
    primes = [p for p in range(2, 64) if all(p % d for d in range(2, p))]
    fields = sorted({p**k for p in primes for k in range(1, 6) if p**k < 64})
    require(
        list(map(int, re.findall(r"^q=(\d+):", elliptic, re.MULTILINE))) == fields,
        "elliptic fields",
    )
    require(
        sum(map(int, re.findall(r"(\d+) interval-tested ranks", elliptic))) == 210,
        "elliptic interval coverage",
    )
    require(logs["check_resultants.py"].count(", direct ") == 7, "resultant coverage")


def main():
    require(__debug__, "Disable Python optimization to run the entire suite.")
    receipts()
    paths = [
        *STABILITY.glob("check_*.py"),
        *BASE.glob("*.py"),
        *DERIVED.glob("*.py"),
        DERIVED / "audit.gp",
        *EXTENSIONS.glob("check_*.py"),
    ]
    require(len({path.name for path in paths}) == len(paths) == 24, "unexpected check inventory")
    paths.sort(key=lambda path: path.name != "check_resultants.py")
    with ThreadPoolExecutor(max_workers=4) as pool:
        logs = dict(zip((path.name for path in paths), pool.map(run, paths)))
    transcripts(logs)
    coverage(logs)
    print("All 24 checks, both transcripts and the finite coverage checks passed.")


if __name__ == "__main__":
    main()
