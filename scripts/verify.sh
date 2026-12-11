#!/usr/bin/env bash
# Validate every fixture's SHA-256 against manifest.json.
# Exit 0 on success, non-zero on mismatch or a missing file.

set -e
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

if ! command -v jq >/dev/null; then
    echo "verify: jq not in PATH; install with 'brew install jq'" >&2
    exit 2
fi

# shasum ships with macOS; Linux and Git Bash have sha256sum.
if command -v sha256sum >/dev/null; then
    sha256() { sha256sum "$1" | awk '{print $1}'; }
elif command -v shasum >/dev/null; then
    sha256() { shasum -a 256 "$1" | awk '{print $1}'; }
else
    echo "verify: need sha256sum or shasum" >&2
    exit 2
fi

fail=0
# Read from a here-string, not a pipe: a `jq | while` loop runs in a
# subshell, so `fail=1` set inside it never reached `exit $fail` and verify
# always passed. `tr -d '\r'` drops the CRs a Windows jq emits.
while read -r path expected; do
    if [ ! -f "$path" ]; then
        echo "MISSING $path"
        fail=1
        continue
    fi
    actual=$(sha256 "$path")
    if [ "$actual" = "$expected" ]; then
        echo "OK      $path"
    else
        echo "DRIFT   $path"
        echo "  expected $expected"
        echo "  actual   $actual"
        fail=1
    fi
done <<< "$(jq -r '.fixtures[] | "\(.path) \(.sha256)"' manifest.json | tr -d '\r')"
exit $fail
