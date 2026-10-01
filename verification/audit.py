#!/usr/bin/env python3
"""Check reproduction metadata without participating in theorem acceptance."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.source_manifest import build as build_source_manifest


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def under(root: Path, path: Path) -> Path:
    root, path = root.resolve(), path.resolve()
    try:
        path.relative_to(root)
    except ValueError as exc:
        raise ValueError(f"audit path escapes repository: {path}") from exc
    return path


def verify(audit_path: Path) -> dict:
    audit_path = audit_path.resolve()
    data = json.loads(audit_path.read_text(encoding="utf-8"))
    if data.get("version") != 1 or data.get("purpose") != "reproduction metadata; not a theorem premise":
        raise ValueError("unsupported audit metadata")

    current = build_source_manifest(ROOT)
    if data.get("verifier_source") != current:
        raise ValueError("verifier source manifest does not match audit metadata")

    tooling = data.get("tooling_sha256")
    if not isinstance(tooling, dict) or not tooling:
        raise ValueError("audit metadata has no tooling hashes")
    for name, expected in tooling.items():
        if not isinstance(name, str) or not isinstance(expected, str):
            raise ValueError("invalid tooling hash entry")
        path = under(ROOT, ROOT / name)
        if not path.is_file() or sha256(path) != expected:
            raise ValueError(f"tooling hash mismatch: {name}")

    bundle = data.get("mathematical_bundle_sha256")
    if not isinstance(bundle, dict) or "theorem.cert" not in bundle:
        raise ValueError("audit metadata has no mathematical bundle hashes")
    for name, expected in bundle.items():
        if Path(name).name != name:
            raise ValueError("invalid mathematical bundle path")
        path = audit_path.parent / name
        if not path.is_file() or sha256(path) != expected:
            raise ValueError(f"mathematical bundle hash mismatch: {name}")

    return data


def main() -> int:
    parser = argparse.ArgumentParser(description="Check non-mathematical proof provenance metadata.")
    parser.add_argument("audit", type=Path)
    args = parser.parse_args()
    data = verify(args.audit)
    print(f"AUDIT VERIFIED: {len(data['tooling_sha256'])} tooling files")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as error:
        print(f"audit failed: {error}", file=sys.stderr)
        raise SystemExit(1)
