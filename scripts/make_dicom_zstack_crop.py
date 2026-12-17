#!/usr/bin/env python3
"""Build fixtures/dicom/3DHISTECH-ZSTACK-crop/ from the 3DHISTECH Z-stack.

The source is the DICOM WG-26 2025 Connectathon dataset
25SP_3DHISTECH^NOLIS_BF_ZSTACK (ftp://medical.nema.org/MEDICAL/Dicom/
DataSets/WG26/WG26Connectathon2025_SP/, CC BY 4.0): a 3DHISTECH Pannoramic
MIDI brightfield scan stored as DICOM VL Whole Slide Microscopy, 10 levels
from 48128 x 68608 (~0.19 um/px), TILED_FULL, 1024 x 1024 JPEG frames. Each
level is stored twice in one series: a Z-stack instance holding all 5 focal
planes 1 um apart (ExtendedDepthOfField NO) and its extended-depth-of-field
image (ExtendedDepthOfField YES). Level 0's Z-stack is a concatenation of
two instances (11545 + 4200 frames, split inside focal plane 3, without
In-concatenation Total Number). The series also has a label, an overview
and a thumbnail (the thumbnail pictures the whole slide area, not the
scanned region, and its Total Pixel Matrix columns and rows are swapped).
Blank tiles at levels 0-3 are one canned progressive 4:2:0 JPEG; every
other frame is a baseline 4:2:2 JPEG (Intel IPP encoder).

This script cuts the same rectangle from every focal plane of every level
of one series and keeps everything else:

- Every instance keeps every attribute, except what the crop changes:
  Total Pixel Matrix Columns/Rows, Number of Frames, Imaged Volume
  Width/Height, the Total Pixel Matrix Origin (moved to the crop's corner
  along Image Orientation (Slide)), Concatenation Frame Offset Number, and
  the UIDs below. Rows/Columns (1024) and the transfer syntax are kept.
- New UIDs, derived from the source's (2.25 + 128 bits of SHA-256 of the
  source UID and the crop rectangle, so the output is reproducible): SOP
  Instance (and Media Storage SOP Instance), Series Instance,
  Concatenation, SOP Instance UID of Concatenation Source and Dimension
  Organization UIDs, everywhere they occur (the thumbnail references the
  volume instances). Study, Frame of Reference and Specimen UIDs are kept:
  the crop is the same specimen in the same frame of reference.
- Frames: where the crop's corner falls on a tile corner of a level (x and
  y multiples of 1024 at that level), its frames are the source's frames,
  byte for byte, including the canned blank tiles; an edge frame keeps the
  source pixels past the crop's edge. Elsewhere (the small levels, where
  the crop sits inside a tile), the crop is decoded, padded with white past
  its edge (as the source pads its small levels) and re-encoded as
  1024 x 1024 baseline JPEG with the source frame's quantization tables and
  4:2:2 sampling (Pillow), without the JFIF marker Pillow adds (the source
  frames have none): lossy, so those levels' pixels differ slightly.
- Level 0's Z-stack stays a two-part concatenation, split in the source's
  proportion (round(frames x 11545 / 15745)), which again falls inside a
  focal plane, and without In-concatenation Total Number.
- The label, overview and thumbnail keep their pixel data unchanged.
- Basic Offset Tables are rebuilt (the source fills them); no Extended
  Offset Table (the source has none).

After writing, the script verifies the result against the source: every
copied frame byte-identical to its source frame, every re-encoded level
decoded within a small difference of the source region, the frame counts,
geometry and UID references.

Usage:
    python make_dicom_zstack_crop.py SOURCE_DIR OUTPUT_DIR \\
        [--series UID] [--x 0 --y 16384 --width 8192 --height 4096]

x, y, width and height must be multiples of 512 (level 9 = level 0 / 512),
so every level crops on whole pixels. Requires numpy, pydicom and Pillow
(built with pydicom 3.0.2, Pillow 13.0.0, numpy 2.5.5 on Python 3.14).
"""

from __future__ import annotations

import argparse
import glob
import hashlib
import io
import math
import os
import sys

import struct

import numpy as np
import pydicom
from PIL import Image
from pydicom.encaps import encapsulate

SERIES = "2.25.91079874586216225907992461759926770079"  # complete; its overview is intact
TILE = 1024
SOURCE_SPLIT = (11545, 15745)  # level-0 Z-stack frames in part 1, in all
REMAP = ("SOPInstanceUID", "MediaStorageSOPInstanceUID", "SeriesInstanceUID", "ConcatenationUID",
         "SOPInstanceUIDOfConcatenationSource", "DimensionOrganizationUID")


def new_uid(old: str, crop: tuple[int, int, int, int]) -> str:
    h = hashlib.sha256(f"{old}|crop x={crop[0]} y={crop[1]} w={crop[2]} h={crop[3]}".encode()).digest()
    return "2.25." + str(int.from_bytes(h[:16], "big"))


def walk(ds, fn):
    """Call fn(element) on every element of ds, nested sequences included."""
    for el in ds:
        if el.VR == "SQ":
            for item in el.value:
                walk(item, fn)
        else:
            fn(el)


class Frames:
    """Random access to the frames of path's encapsulated Pixel Data: one
    fragment item per frame (checked), located by walking the item headers
    once; frames are read when asked for, so a 1.3 GB instance isn't loaded
    whole."""

    def __init__(self, path: str, n: int):
        self.path = path
        el = pydicom.dcmread(path, defer_size=1024).get_item(0x7FE00010)
        self.items = []
        with open(path, "rb") as f:
            f.seek(el.file_tell)
            first = True
            while True:
                group, elem, length = struct.unpack("<HHI", f.read(8))
                if (group, elem) == (0xFFFE, 0xE0DD):
                    break
                assert (group, elem) == (0xFFFE, 0xE000), (path, hex(group), hex(elem))
                if not first:
                    self.items.append((f.tell(), length))
                first = False
                f.seek(length, os.SEEK_CUR)
        assert len(self.items) == n, (path, len(self.items), n)

    def __len__(self) -> int:
        return len(self.items)

    def __getitem__(self, i: int) -> bytes:
        off, length = self.items[i]
        with open(self.path, "rb") as f:
            f.seek(off)
            return f.read(length)


def frames_of(path: str, n: int) -> list[bytes]:
    fr = Frames(path, n)
    return [fr[i] for i in range(len(fr))]


def decode(frame: bytes) -> np.ndarray:
    return np.asarray(Image.open(io.BytesIO(frame)).convert("RGB"))


def strip_jfif(jpeg: bytes) -> bytes:
    """Drop the APP0 (JFIF) segment Pillow writes after SOI."""
    if jpeg[2:4] == b"\xff\xe0":
        n = int.from_bytes(jpeg[4:6], "big")
        return jpeg[:2] + jpeg[4 + n:]
    return jpeg


def encode(pixels: np.ndarray, like: bytes) -> bytes:
    """Baseline JPEG of pixels with like's quantization tables, 4:2:2."""
    src = Image.open(io.BytesIO(like))
    out = io.BytesIO()
    Image.fromarray(pixels).save(out, "JPEG", qtables=src.quantization, subsampling=1, comment=src.info.get("comment", b""))
    return strip_jfif(out.getvalue())


def is_progressive(frame: bytes) -> bool:
    i = 2
    while i < len(frame) - 4 and frame[i] == 0xFF:
        m = frame[i + 1]
        if m in (0xC0, 0xC1):
            return False
        if m == 0xC2:
            return True
        i += 2 + int.from_bytes(frame[i + 2:i + 4], "big")
    return False


class Level:
    """One VOLUME level of the source: its parts in frame order."""

    def __init__(self, parts):
        self.parts = sorted(parts, key=lambda p: int(p[1].get("ConcatenationFrameOffsetNumber", 0)))
        ds = self.parts[0][1]
        self.ds = ds
        self.cols, self.rows = int(ds.TotalPixelMatrixColumns), int(ds.TotalPixelMatrixRows)
        self.planes = int(ds.get("TotalPixelMatrixFocalPlanes", 1))
        self.across, self.down = math.ceil(self.cols / TILE), math.ceil(self.rows / TILE)
        self.index = []  # (start frame, Frames) per part
        start = 0
        for path, d in self.parts:
            assert int(d.get("ConcatenationFrameOffsetNumber", 0)) == start, path
            fr = Frames(path, int(d.NumberOfFrames))
            self.index.append((start, fr))
            start += len(fr)
        assert start == self.planes * self.across * self.down, (self.cols, start)

    def frame(self, z: int, tx: int, ty: int) -> bytes:
        i = (z * self.down + ty) * self.across + tx
        for start, fr in reversed(self.index):
            if i >= start:
                return fr[i - start]
        raise IndexError(i)

    def region(self, z: int, x: int, y: int, w: int, h: int) -> np.ndarray:
        """Decoded pixels [x, x+w) x [y, y+h) of plane z (inside the matrix)."""
        out = np.zeros((h, w, 3), np.uint8)
        for ty in range(y // TILE, (y + h - 1) // TILE + 1):
            for tx in range(x // TILE, (x + w - 1) // TILE + 1):
                t = decode(self.frame(z, tx, ty))
                x0, y0 = max(x, tx * TILE), max(y, ty * TILE)
                x1, y1 = min(x + w, (tx + 1) * TILE), min(y + h, (ty + 1) * TILE)
                out[y0 - y:y1 - y, x0 - x:x1 - x] = t[y0 - ty * TILE:y1 - ty * TILE, x0 - tx * TILE:x1 - tx * TILE]
        return out


def ds_str(v: float) -> str:
    """A decimal string (DS) of at most 16 characters."""
    for digits in range(15, 0, -1):
        s = f"{v:.{digits}g}"
        if len(s) <= 16:
            return s
    raise ValueError(v)


def crop_level(lv: Level, k: int, crop, uidmap) -> list[tuple[pydicom.Dataset, list[bytes]]]:
    """The cropped instance(s) of level lv (k: its level index), with frames."""
    x, y, w, h = (v >> k for v in crop)
    across, down = math.ceil(w / TILE), math.ceil(h / TILE)
    aligned = x % TILE == 0 and y % TILE == 0
    frames = []
    for z in range(lv.planes):
        for ty in range(down):
            for tx in range(across):
                if aligned:
                    frames.append(lv.frame(z, x // TILE + tx, y // TILE + ty))
                    continue
                tile = np.full((TILE, TILE, 3), 255, np.uint8)
                rw, rh = min(TILE, w - tx * TILE), min(TILE, h - ty * TILE)
                tile[:rh, :rw] = lv.region(z, x + tx * TILE, y + ty * TILE, rw, rh)
                like = lv.frame(z, (x + tx * TILE) // TILE, (y + ty * TILE) // TILE)
                frames.append(encode(tile, like))

    # Level 0's Z-stack stays a two-part concatenation.
    if len(lv.parts) > 1:
        assert len(lv.parts) == 2
        split = round(len(frames) * SOURCE_SPLIT[0] / SOURCE_SPLIT[1])
        chunks = [(lv.parts[0][1], frames[:split], 0), (lv.parts[1][1], frames[split:], split)]
    else:
        chunks = [(lv.ds, frames, None)]

    out = []
    for src, fr, offset in chunks:
        ds = pydicom.dcmread(src.filename, stop_before_pixels=True)  # a fresh copy of the header
        ds.TotalPixelMatrixColumns, ds.TotalPixelMatrixRows = w, h
        ds.NumberOfFrames = str(len(fr))
        if offset is not None:
            ds.ConcatenationFrameOffsetNumber = offset
        sp = ds.SharedFunctionalGroupsSequence[0].PixelMeasuresSequence[0].PixelSpacing
        row_sp, col_sp = float(sp[0]), float(sp[1])  # PixelSpacing: [between rows, between columns]
        ds.ImagedVolumeWidth = (crop[2] >> k) * col_sp
        ds.ImagedVolumeHeight = (crop[3] >> k) * row_sp
        r = [float(v) for v in ds.ImageOrientationSlide[:3]]
        c = [float(v) for v in ds.ImageOrientationSlide[3:]]
        o = ds.TotalPixelMatrixOriginSequence[0]
        dx, dy = x * col_sp, y * row_sp
        o.XOffsetInSlideCoordinateSystem = ds_str(float(o.XOffsetInSlideCoordinateSystem) + dx * r[0] + dy * c[0])
        o.YOffsetInSlideCoordinateSystem = ds_str(float(o.YOffsetInSlideCoordinateSystem) + dx * r[1] + dy * c[1])
        ds.add_new(0x7FE00010, "OB", encapsulate(fr, has_bot=True))
        ds["PixelData"].is_undefined_length = True
        out.append((ds, fr))
    return out


def remap(ds: pydicom.Dataset, uidmap: dict[str, str]) -> None:
    def fn(el):
        if el.VR == "UI" and isinstance(el.value, str) and el.value in uidmap:
            el.value = uidmap[el.value]
    walk(ds.file_meta, fn)
    walk(ds, fn)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("source")
    ap.add_argument("output")
    ap.add_argument("--series", default=SERIES)
    ap.add_argument("--x", type=int, default=0)
    ap.add_argument("--y", type=int, default=16384)
    ap.add_argument("--width", type=int, default=8192)
    ap.add_argument("--height", type=int, default=4096)
    a = ap.parse_args()
    crop = (a.x, a.y, a.width, a.height)
    if any(v % 512 for v in crop) or a.width <= 0 or a.height <= 0:
        ap.error("x, y, width and height must be positive multiples of 512")

    insts = []
    for p in sorted(glob.glob(os.path.join(a.source, "*.dcm"))):
        ds = pydicom.dcmread(p, stop_before_pixels=True)
        if str(ds.SeriesInstanceUID) == a.series:
            ds.filename = p
            insts.append((p, ds))
    if not insts:
        sys.exit(f"no instance of series {a.series} in {a.source}")

    uidmap = {}
    for _, ds in insts:
        def collect(el):
            if el.keyword in REMAP and el.value:
                uidmap.setdefault(str(el.value), new_uid(str(el.value), crop))
        walk(ds.file_meta, collect)
        walk(ds, collect)

    vols = [(p, ds) for p, ds in insts if ds.ImageType[2] == "VOLUME"]
    w0 = max(int(ds.TotalPixelMatrixColumns) for _, ds in vols)
    h0 = max(int(ds.TotalPixelMatrixRows) for _, ds in vols)
    if a.x + a.width > w0 or a.y + a.height > h0:
        ap.error(f"crop outside level 0 ({w0} x {h0})")
    groups = {}
    for p, ds in vols:
        key = (ds.ExtendedDepthOfField == "YES", int(ds.TotalPixelMatrixColumns))
        groups.setdefault(key, []).append((p, ds))

    os.makedirs(a.output, exist_ok=True)
    written = []
    report = []
    for (edf, cols), parts in sorted(groups.items(), key=lambda kv: (not kv[0][0], -kv[0][1])):
        lv = Level(parts)
        k = round(math.log2(w0 / cols))
        assert w0 >> k == lv.cols and h0 >> k == lv.rows, (cols, k)
        for ds, fr in crop_level(lv, k, crop, uidmap):
            remap(ds, uidmap)
            path = os.path.join(a.output, ds.SOPInstanceUID + ".dcm")
            ds.save_as(path, enforce_file_format=True)
            written.append(path)
        report.append((edf, k, lv))
    for p, ds in insts:
        if ds.ImageType[2] == "VOLUME":
            continue
        full = pydicom.dcmread(p)
        remap(full, uidmap)
        path = os.path.join(a.output, full.SOPInstanceUID + ".dcm")
        full.save_as(path, enforce_file_format=True)
        written.append(path)

    verify(a.output, insts, report, crop, uidmap)
    total = sum(os.path.getsize(p) for p in written)
    print(f"wrote {len(written)} files, {total} bytes, to {a.output}")
    return 0


def verify(outdir, insts, report, crop, uidmap) -> None:
    """Check the written crop against the source."""
    out = {}
    for p in glob.glob(os.path.join(outdir, "*.dcm")):
        ds = pydicom.dcmread(p, stop_before_pixels=True)
        ds.filename = p
        out[str(ds.SOPInstanceUID)] = ds
    assert len(out) == len(insts), (len(out), len(insts))
    series = {str(ds.SeriesInstanceUID) for ds in out.values()}
    assert series == {uidmap[str(insts[0][1].SeriesInstanceUID)]}, series
    old = set(uidmap)

    def no_old(el):
        assert not (el.VR == "UI" and str(el.value) in old), (el.keyword, el.value)
    for ds in out.values():
        walk(ds, no_old)

    for edf, k, lv in report:
        x, y, w, h = (v >> k for v in crop)
        parts = sorted([ds for ds in out.values() if ds.ImageType[2] == "VOLUME" and (ds.ExtendedDepthOfField == "YES") == edf
                        and int(ds.TotalPixelMatrixColumns) == w],
                       key=lambda ds: int(ds.get("ConcatenationFrameOffsetNumber", 0)))
        got = []
        for ds in parts:
            assert int(ds.get("ConcatenationFrameOffsetNumber", 0)) == len(got)
            got += frames_of(ds.filename, int(ds.NumberOfFrames))
        across, down = math.ceil(w / TILE), math.ceil(h / TILE)
        assert len(got) == lv.planes * across * down, (k, len(got))
        aligned = x % TILE == 0 and y % TILE == 0
        worst, prog = 0, 0
        for z in range(lv.planes):
            for ty in range(down):
                for tx in range(across):
                    f = got[(z * down + ty) * across + tx]
                    prog += is_progressive(f)
                    if aligned:
                        assert f == lv.frame(z, x // TILE + tx, y // TILE + ty), (k, z, tx, ty)
                        continue
                    rw, rh = min(TILE, w - tx * TILE), min(TILE, h - ty * TILE)
                    a = decode(f)[:rh, :rw].astype(int)
                    b = lv.region(z, x + tx * TILE, y + ty * TILE, rw, rh).astype(int)
                    worst = max(worst, int(np.abs(a - b).max()))
                    assert np.abs(a - b).mean() < 2, (k, z, tx, ty, np.abs(a - b).mean())
        how = "frames copied" if aligned else f"re-encoded, max diff {worst}"
        print(f"{'EDF' if edf else 'Z  '} level {k}: {w} x {h}, {lv.planes} plane(s) x {across * down} tiles, "
              f"{len(parts)} instance(s), {prog} canned blank (progressive) frames, {how}")


if __name__ == "__main__":
    sys.exit(main())
