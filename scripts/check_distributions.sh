#!/usr/bin/env bash
# Adapted from PyRverse/saturna add09ff (GPL-3.0-or-later).
# Run from the repository root after python -m build.
set -euo pipefail
python scripts/check_distributions.py
root="$PWD"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
for artifact in "$root"/dist/*.whl "$root"/dist/*.tar.gz; do
    env_dir="$work/$(basename "$artifact")"
    python -m venv "$env_dir"
    (
        cd "$work"
        "$env_dir/bin/python" -m pip install --no-compile --no-cache-dir "$artifact" "$@"
        "$env_dir/bin/python" -m pip check
        "$env_dir/bin/python" -I "$root/scripts/check_installed.py"
    )
done
