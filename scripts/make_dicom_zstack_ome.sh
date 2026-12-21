#!/usr/bin/env bash
# Build fixtures/ome-tiff/3DHISTECH-ZSTACK-crop.ome.tiff: Bio-Formats'
# OME-TIFF of fixtures/dicom/3DHISTECH-ZSTACK-crop (a brightfield DICOM
# Z-stack of 5 focal planes 1 um apart plus its extended-depth-of-field
# image), with PhysicalSizeZ added.
#
# Bio-Formats 9.0.0 converts the series with its tiles copied where it can
# (-precompressed) and every resolution kept as a pyramid (-noflat), but
# writes no PhysicalSizeZ for a DICOM source. The one change made after it
# is PhysicalSizeZ="0.001" PhysicalSizeZUnit="mm" on Image 0's Pixels (the
# source's Spacing Between Slices, 0.001 mm), written back with Bio-Formats'
# own tiffcomment.
#
# Usage (BFTOOLS = an unpacked bftools.zip of Bio-Formats 9.0.0; Java on
# PATH; on Windows Git Bash the .bat launchers are used):
#
#   BFTOOLS=/path/to/bftools scripts/make_dicom_zstack_ome.sh \
#       [fixtures/dicom/3DHISTECH-ZSTACK-crop] [fixtures/ome-tiff]
#
# The output is not byte-for-byte reproducible: Bio-Formats writes a random
# OME UUID. Its tiles and pixels are (wsireader's tests pin them by hash).
set -euo pipefail

: "${BFTOOLS:?set BFTOOLS to an unpacked bftools 9.0.0}"
SRC="${1:-fixtures/dicom/3DHISTECH-ZSTACK-crop}"
OUTDIR="${2:-fixtures/ome-tiff}"
NAME=3DHISTECH-ZSTACK-crop.ome.tiff

ext=""
case "$(uname -s)" in MINGW* | MSYS* | CYGWIN*) ext=".bat" ;; esac
bfconvert="$BFTOOLS/bfconvert$ext"
tiffcomment="$BFTOOLS/tiffcomment$ext"

first="$(ls "$SRC"/*.dcm | head -1)"
src_abs="$(cd "$(dirname "$first")" && pwd)/$(basename "$first")"
case "$ext" in .bat) src_abs="$(cygpath -w "$src_abs")" ;; esac

mkdir -p "$OUTDIR"
cd "$OUTDIR"
rm -f "$NAME"
# Written in the output directory under its final name: the OME-XML records
# the file name in every <TiffData><UUID FileName>.
BF_MAX_MEM="${BF_MAX_MEM:-2g}" "$bfconvert" -no-upgrade -noflat -precompressed \
    -compression JPEG -tilex 1024 -tiley 1024 "$src_abs" "$NAME"

xml="$(mktemp)"
trap 'rm -f "$xml" "$xml.new"' EXIT
"$tiffcomment" -no-upgrade "$NAME" 2>/dev/null | grep -v '^WARNING' > "$xml"
anchor='ID="Pixels:0" Interleaved="true"'
if [ "$(grep -o "$anchor" "$xml" | wc -l)" -ne 1 ]; then
    echo "make_dicom_zstack_ome: Image 0's Pixels not found once in the OME-XML" >&2
    exit 1
fi
if grep -q 'PhysicalSizeZ=' "$xml"; then
    echo "make_dicom_zstack_ome: Bio-Formats wrote a PhysicalSizeZ; review before adding one" >&2
    exit 1
fi
sed "s|$anchor|$anchor PhysicalSizeZ=\"0.001\" PhysicalSizeZUnit=\"mm\"|" "$xml" > "$xml.new"
"$tiffcomment" -no-upgrade -set "$(case "$ext" in .bat) cygpath -w "$xml.new" ;; *) echo "$xml.new" ;; esac)" "$NAME"
ls -l "$NAME"
