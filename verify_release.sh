#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
if [[ $# -eq 0 || "$1" == -* ]]; then
  set -- "$ROOT/proof-42/theorem.cert" "$@"
fi
exec python3 "$ROOT/verification/verify.py" "$@"
