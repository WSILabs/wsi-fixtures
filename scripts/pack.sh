#!/usr/bin/env bash
# Build the release tarballs in dist/ from manifest.json.
# Each fixture's "tarball_asset" names the tarball it ships in. A tarball
# holds its fixtures plus their .LICENSE and .PROVENANCE sidecars, at their
# paths under fixtures/: `tar xf svs.tar` extracts
# `svs/CMU-1-Small-Region.svs` (etc.). Most formats have one `<format>.tar`;
# a large fixture can ship in its own tarball (dicom-grundium.tar) so
# consumers that don't need it don't download it.

set -e
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

if ! command -v jq >/dev/null; then
    echo "pack: jq not in PATH; install with 'brew install jq'" >&2
    exit 2
fi

rm -rf dist
mkdir -p dist

# tr -d '\r': a Windows jq emits CRLF.
for asset in $(jq -r '[.fixtures[].tarball_asset] | unique[]' manifest.json | tr -d '\r'); do
    list="dist/${asset}.files"
    jq -r --arg a "$asset" '
        .fixtures[] | select(.tarball_asset == $a)
        | .path, .license_file, (.license_file | sub("\\.LICENSE$"; ".PROVENANCE"))
    ' manifest.json | tr -d '\r' | sed 's#^fixtures/##' | sort -u > "$list"
    while read -r f; do
        if [ ! -f "fixtures/$f" ]; then
            echo "pack: missing fixtures/$f" >&2
            exit 1
        fi
    done < "$list"
    # COPYFILE_DISABLE keeps macOS AppleDouble (._*) resource-fork junk out of
    # the tarball — it breaks consumers that glob the fixture directory (e.g.
    # opening ._Philips-4.tiff as a slide). The file list already excludes
    # .DS_Store and anything else not in the manifest.
    (cd fixtures && COPYFILE_DISABLE=1 tar -cf "../dist/$asset" -T "../$list")
    rm "$list"
    size=$(stat -f%z "dist/$asset" 2>/dev/null || stat -c%s "dist/$asset")
    printf "packed  %-24s  %12d bytes\n" "dist/$asset" "$size"
done
