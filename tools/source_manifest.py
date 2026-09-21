#!/usr/bin/env python3
"""Hash only the mathematical verifier trust boundary."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STATIC_FILES = (
    "Makefile",
    "verify_release.sh",
    "format/certificate.md",
    "verification/verify.py",
    "verification/audit.py",
    "tools/source_manifest.py",
)


def files(root=ROOT):
    root = Path(root)
    names = list(STATIC_FILES)
    names += [p.relative_to(root).as_posix() for p in sorted((root / "verifier").glob("*.hpp"))]
    names += [p.relative_to(root).as_posix() for p in sorted((root / "verifier").glob("*.cpp"))]
    return [root / name for name in names if (root / name).is_file()]


def build(root=ROOT):
    root = Path(root)
    manifest, digest = {}, hashlib.sha256()
    for path in files(root):
        name, data = path.relative_to(root).as_posix(), path.read_bytes()
        manifest[name] = hashlib.sha256(data).hexdigest()
        digest.update(name.encode() + b"\0" + data)
    revision = "tree-sha256:" + digest.hexdigest()
    manifest_hash = hashlib.sha256(
        json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    return {"revision": revision, "manifest_hash": manifest_hash, "files": manifest}


def write(path, root=ROOT):
    payload = build(root)
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(payload, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    result = write(args.output)
    print(result["revision"])
    print(result["manifest_hash"])
