#!/usr/bin/env python3
"""Build the independent proof kernel, replay a theorem, then check its provenance."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPLAY = ROOT / "verification" / "bin" / "proof_replay"


def run(label: str, command: list[str]) -> None:
    print(f"[{label}]", flush=True)
    subprocess.run(command, cwd=ROOT, check=True)
    print(f"[{label}] passed", flush=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify one HEXPROOF theorem file.")
    parser.add_argument("theorem_file", type=Path, help="theorem.cert")
    parser.add_argument("--skip-audit", action="store_true", help="check only the mathematical theorem")
    args = parser.parse_args()
    theorem_file = args.theorem_file.resolve()

    run("native build", ["make", "native-checker"])
    run("mathematical replay", [str(REPLAY), str(theorem_file)])
    if not args.skip_audit:
        audit = theorem_file.with_name("audit.json")
        run("reproduction audit", [sys.executable, str(ROOT / "verification" / "audit.py"), str(audit)])
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, subprocess.CalledProcessError, ValueError) as error:
        print(f"verification failed: {error}", file=sys.stderr)
        raise SystemExit(1)
