#!/usr/bin/env python3
"""Build the QPTIFF crops in fixtures/qptiff/ from PerkinElmer Vectra scans.

The sources are two scans of the OME sample set
(downloads.openmicroscopy.org/images/Vectra-QPTIFF/perkinelmer/PKI_scans/,
(c) PerkinElmer, CC BY 4.0):

    hande  HandEcompressed_Scan1.qptiff -> HandEcompressed_crop.qptiff
           brightfield RGB, classic TIFF, 8 directories: level 0, thumbnail,
           levels 1-3 (JPEG tiles), level 4 (JPEG strips), overview, label.
    luca   LuCa-7color_Scan1.qptiff -> LuCa-7color_crop.qptiff
           fluorescence, 5 x 8-bit bands, BigTIFF, 33 directories: 5 bands of
           level 0, thumbnail, 5 bands of each of levels 1-4 (LZW tiles) and
           level 5 (LZW strips), overview, label.

Each crop cuts one rectangle from every pyramid level (level k = level 0 /
2**k on whole pixels) and keeps the source's file structure, so a reader
takes the same code paths:

- The source's directories in the source's order. Each keeps the source's tag
  entries in the source's order with the source's types, counts and values
  (Software, the ImageDescription XML byte for byte, resolution rationals,
  ResolutionUnit, XPosition/YPosition, SMin/SMaxSampleValue, DateTime,
  NewSubfileType, Photometric, PlanarConfiguration, SampleFormat,
  Compression, tile size, RowsPerStrip). Only ImageWidth/ImageLength and the
  data offset and byte count tables change. XPosition/YPosition and
  SMin/SMaxSampleValue therefore describe the source image, not the crop.
- As in the source, every directory sits at the head of the file before any
  image data, each followed by its out-of-line values in the source's order,
  word-aligned. Image data follows, directory by directory, tiles and strips
  in row-major order (the source interleaves levels; within a level it is
  row-major too).
- JPEG tiled levels (hande levels 0-3) keep the source's tiles byte for byte.
  The crop must sit on every such level's 512-px tile grid, so its origin is
  a multiple of 4096 (level 3); copied edge tiles carry source pixels beyond
  the crop as tile padding.
- The JPEG strip level (hande level 4) is re-encoded from the decoded source
  region as 16-row strips, RGB-encoded like the source: no YCbCr conversion,
  component IDs R,G,B, 1x1 sampling, optimized Huffman tables, quality =
  ScanProfile JPEGQuality. libjpeg writes an Adobe APP14 marker (transform 0)
  for RGB; the source's JPEGs have none, so the script removes it and checks
  that each strip's markers are the source strips' (DQT, SOF0, DHT, DHT, SOS).
- LZW levels (luca, every band of every level) are re-encoded as LZW without
  predictor from the decoded source pixels: 512x512 tiles (zero padding at
  the crop's edges) or 16-row strips, as in the source.
- Thumbnail, overview and label are copied unchanged (their LZW strips byte
  for byte). They show the whole slide.

The TIFF writer is this script's own rather than tifffile's: it copies each
source tag entry as stored, so tag types, counts and order need no patching.
tifffile and imagecodecs read the source and check the result.

After writing, the script verifies: the tag layout of every directory equals
the source's (same entries, types and counts; same values except sizes and
data locations; same order of out-of-line values); copied tiles and strips
byte-identical; every band and level pixel-identical to the source region
(source tiles decoded straight from their bytes with imagecodecs,
independently of the tifffile decode that built the crop; output read with
tifffile), except the re-encoded hande level 4, whose difference is reported;
the re-encoded JPEG strips' markers; tifffile reading the crop as a QPI file
with the source's series structure (Baseline with its levels, Thumbnail,
Macro, Label); libtiff (imagecodecs.tiff_decode) decoding every directory as
tifffile does. For luca, when the OME-TIFF crop of the same scan is given
(--ome, default ../ome-tiff/LuCa-7color_crop.ome.tiff next to the output's
directory), every band and level must equal it pixel for pixel.

Usage:
    python make_qptiff_crops.py hande HandEcompressed_Scan1.qptiff \
        fixtures/qptiff/HandEcompressed_crop.qptiff \
        [--x 16384 --y 4096 --width 3840 --height 3520] [--rank]
    python make_qptiff_crops.py luca LuCa-7color_Scan1.qptiff \
        fixtures/qptiff/LuCa-7color_crop.qptiff \
        [--x 2592 --y 6432 --width 2528 --height 2656] [--ome PATH]

--rank (hande) prints the tissue fraction of every allowed window on level 4
and exits. Output is byte-for-byte reproducible. Requires numpy, tifffile
and imagecodecs (built with tifffile 2026.12.12, imagecodecs 2026.11.11
[libjpeg-turbo 3.2.1], numpy 2.5.5 on Python 3.14). Reads only the source
tiles and strips the crop needs; never loads a whole level 0 image.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import os
import re
import struct
import sys

import imagecodecs
import numpy as np
import tifffile
from tifffile import TiffFile

SIZE_TAGS = (256, 257)
OFFSET_TAGS = (273, 324)  # StripOffsets, TileOffsets
COUNT_TAGS = (279, 325)  # StripByteCounts, TileByteCounts
DATA_TAGS = OFFSET_TAGS + COUNT_TAGS
TYPE_SIZE = {1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 6: 1, 7: 1, 8: 2, 9: 4, 10: 8,
             11: 4, 12: 8, 16: 8, 17: 8, 18: 8}
UINT_FORMAT = {3: 'H', 4: 'I', 16: 'Q'}
JPEG, LZW = 7, 5

# Tissue on H&E: a pixel whose darkest channel is below 200. The slide's
# background (glass) has its darkest channel at 236-240 on level 4.
TISSUE_MAX = 200

MARKER_NAMES = {0xC0: 'SOF0', 0xC4: 'DHT', 0xDA: 'SOS', 0xDB: 'DQT',
                0xDD: 'DRI', 0xE0: 'APP0', 0xEE: 'APP14', 0xFE: 'COM'}


# --------------------------------------------------------------------------
# Raw TIFF directories


class Entry:
    """One IFD entry as stored: raw value bytes, and where they were."""

    __slots__ = ('code', 'dtype', 'count', 'raw', 'srcpos')

    def __init__(self, code, dtype, count, raw, srcpos):
        self.code, self.dtype, self.count = code, dtype, count
        self.raw, self.srcpos = raw, srcpos

    @property
    def size(self):
        return self.count * TYPE_SIZE[self.dtype]

    def uints(self):
        fmt = UINT_FORMAT[self.dtype]
        return struct.unpack(f'<{self.count}{fmt}', self.raw)


class Directory:
    def __init__(self, offset, entries):
        self.offset = offset
        self.entries = entries
        self.tags = {e.code: e for e in entries}

    def value(self, code):
        return self.tags[code].uints()[0]

    @property
    def width(self):
        return self.value(256)

    @property
    def height(self):
        return self.value(257)

    @property
    def tiled(self):
        return 324 in self.tags

    @property
    def spp(self):
        return self.value(277)

    @property
    def compression(self):
        return self.value(259)

    @property
    def offsets(self):
        return self.tags[324 if self.tiled else 273].uints()

    @property
    def counts(self):
        return self.tags[325 if self.tiled else 279].uints()

    @property
    def description(self):
        return self.tags[270].raw

    def shape(self):
        """(rows, columns[, samples]) like tifffile's page.shape."""
        return ((self.height, self.width) if self.spp == 1
                else (self.height, self.width, self.spp))


def read_directories(fh):
    """Walk the IFD chain from the header; return (bigtiff, [Directory])."""
    fh.seek(0)
    head = fh.read(16)
    if head[:2] != b'II':
        raise SystemExit('not a little-endian TIFF')
    (magic,) = struct.unpack('<H', head[2:4])
    if magic == 42:
        bigtiff = False
        (offset,) = struct.unpack('<I', head[4:8])
    elif magic == 43 and struct.unpack('<HH', head[4:8]) == (8, 0):
        bigtiff = True
        (offset,) = struct.unpack('<Q', head[8:16])
    else:
        raise SystemExit('not a TIFF or BigTIFF file')
    nfmt, esize, vsize, efmt, ofmt = (
        ('<Q', 20, 8, '<HHQ', '<Q') if bigtiff else ('<H', 12, 4, '<HHI', '<I'))
    dirs = []
    while offset:
        fh.seek(offset)
        (n,) = struct.unpack(nfmt, fh.read(struct.calcsize(nfmt)))
        block = fh.read(n * esize + vsize)  # entries + next-IFD offset
        entries = []
        for i in range(n):
            e = block[i * esize:(i + 1) * esize]
            code, dtype, count = struct.unpack(efmt, e[:esize - vsize])
            field = e[esize - vsize:]
            size = count * TYPE_SIZE[dtype]
            if size <= vsize:
                entries.append(Entry(code, dtype, count, field[:size], None))
            else:
                (voff,) = struct.unpack(ofmt, field)
                fh.seek(voff)
                entries.append(Entry(code, dtype, count, fh.read(size), voff))
        dirs.append(Directory(offset, entries))
        (offset,) = struct.unpack(ofmt, block[n * esize:])
    return bigtiff, dirs


def pack_uints(dtype, values):
    fmt = UINT_FORMAT[dtype]
    limit = 1 << (8 * TYPE_SIZE[dtype])
    if any(v < 0 or v >= limit for v in values):
        raise SystemExit(f'value does not fit TIFF type {dtype}')
    return struct.pack(f'<{len(values)}{fmt}', *values)


def write_tiff(path, bigtiff, directories):
    """Write [(entries, chunks)]: IFDs and their values first, then data.

    Each IFD is followed by its out-of-line values in the order the source
    stored them (Entry.srcpos), every IFD and value at an even offset; image
    data follows right after the last directory, directory by directory.
    Offset and byte count entries (raw None) are filled in here.
    """
    vsize, esize = (8, 20) if bigtiff else (4, 12)
    pos = 16 if bigtiff else 8
    layout = []
    for entries, _ in directories:
        pos += pos & 1
        ifd = pos
        pos += (8 if bigtiff else 2) + len(entries) * esize + vsize
        values = {}
        outofline = [e for e in entries if e.size > vsize]
        outofline.sort(key=lambda e: (e.srcpos is None, e.srcpos or 0))
        for e in outofline:
            pos += pos & 1
            values[e.code] = pos
            pos += e.size
        layout.append((ifd, values))
    for entries, chunks in directories:
        offsets = []
        for c in chunks:
            offsets.append(pos)
            pos += len(c)
        for e in entries:
            if e.code in OFFSET_TAGS:
                e.raw = pack_uints(e.dtype, offsets)
            elif e.code in COUNT_TAGS:
                e.raw = pack_uints(e.dtype, [len(c) for c in chunks])
    total = pos

    head = bytearray()
    if bigtiff:
        head += b'II' + struct.pack('<HHHQ', 43, 8, 0, layout[0][0])
    else:
        head += b'II' + struct.pack('<HI', 42, layout[0][0])
    for i, ((entries, _), (ifd, values)) in enumerate(zip(directories,
                                                           layout)):
        head += b'\x00' * (ifd - len(head))
        nxt = layout[i + 1][0] if i + 1 < len(layout) else 0
        head += struct.pack('<Q' if bigtiff else '<H', len(entries))
        for e in entries:
            if e.raw is None or len(e.raw) != e.size:
                raise SystemExit(f'tag {e.code}: no value')
            head += struct.pack('<HHQ' if bigtiff else '<HHI', e.code,
                                e.dtype, e.count)
            if e.size <= vsize:
                head += e.raw + b'\x00' * (vsize - e.size)
            else:
                head += struct.pack('<Q' if bigtiff else '<I', values[e.code])
        head += struct.pack('<Q' if bigtiff else '<I', nxt)
        for code, off in values.items():
            head += b'\x00' * (off - len(head))
            head += next(e for e in entries if e.code == code).raw
    with open(path, 'wb') as f:
        f.write(head)
        for _, chunks in directories:
            for c in chunks:
                f.write(c)
        if f.tell() != total:
            raise SystemExit('internal error: file size')


# --------------------------------------------------------------------------
# QPTIFF structure


class Layout:
    """Directory indices of a QPTIFF by the format note's rule."""

    def __init__(self, dirs):
        shape0 = dirs[0].shape()
        n = 0
        while n < len(dirs) and dirs[n].shape() == shape0:
            n += 1
        self.bands = n
        self.thumbnail = n
        self.levels = [list(range(n))]
        i = n + 1
        shape = shape0
        while i + n <= len(dirs):
            shape = (shape[0] // 2, shape[1] // 2, *shape[2:])
            group = list(range(i, i + n))
            if any(dirs[j].shape() != shape for j in group):
                break
            self.levels.append(group)
            i += n
        self.overview, self.label = i, i + 1
        if self.label != len(dirs) - 1:
            raise SystemExit(f'unexpected QPTIFF layout: {len(dirs)} IFDs, '
                             f'{n} bands, {len(self.levels)} levels')
        self.associated = [self.thumbnail, self.overview, self.label]
        self.level_of = {j: k for k, g in enumerate(self.levels) for j in g}


def scan_profile_value(desc: bytes, name: str):
    m = re.search(rb'<%s>([^<]*)</%s>' % (name.encode(), name.encode()), desc)
    return m.group(1).decode() if m else None


# --------------------------------------------------------------------------
# Reading regions


def paste(out, block, by0, bx0, y0, x0):
    """Copy the part of block (placed at by0, bx0) inside out (at y0, x0)."""
    h, w = out.shape[:2]
    sy0, sx0 = max(y0, by0), max(x0, bx0)
    sy1 = min(y0 + h, by0 + block.shape[0])
    sx1 = min(x0 + w, bx0 + block.shape[1])
    out[sy0 - y0:sy1 - y0, sx0 - x0:sx1 - x0] = block[sy0 - by0:sy1 - by0,
                                                      sx0 - bx0:sx1 - bx0]


def chunk_grid(d: Directory, y0, x0, h, w):
    """Yield (index, row, column) of the tiles or strips covering a region."""
    if d.tiled:
        th, tw = d.value(323), d.value(322)
        ntx = math.ceil(d.width / tw)
        for ty in range(y0 // th, (y0 + h - 1) // th + 1):
            for tx in range(x0 // tw, (x0 + w - 1) // tw + 1):
                yield ty * ntx + tx, ty * th, tx * tw
    else:
        rps = d.value(278)
        for s in range(y0 // rps, (y0 + h - 1) // rps + 1):
            yield s, s * rps, 0


def read_chunk(fh, d: Directory, index):
    fh.seek(d.offsets[index])
    return fh.read(d.counts[index])


def region_tifffile(tf, page, d: Directory, y0, x0, h, w):
    """Build path: decode the needed tiles/strips with tifffile."""
    out = np.empty((h, w, *d.shape()[2:]), np.uint8)
    for index, by0, bx0 in chunk_grid(d, y0, x0, h, w):
        block, _, shape = page.decode(read_chunk(tf.filehandle, d, index),
                                      index)
        block = block.reshape(shape[1:])
        paste(out, block if d.spp > 1 else block[..., 0], by0, bx0, y0, x0)
    return out


def region_raw(fh, d: Directory, y0, x0, h, w):
    """Check path: decode the needed tiles/strips with imagecodecs only."""
    out = np.empty((h, w, *d.shape()[2:]), np.uint8)
    for index, by0, bx0 in chunk_grid(d, y0, x0, h, w):
        data = read_chunk(fh, d, index)
        if d.compression == JPEG:
            block = imagecodecs.jpeg8_decode(data)
        elif d.compression == LZW:
            if 317 in d.tags and d.value(317) != 1:
                raise SystemExit('predictor not supported')
            bh = d.value(323) if d.tiled else min(d.value(278),
                                                  d.height - by0)
            bw = d.value(322) if d.tiled else d.width
            raw = imagecodecs.lzw_decode(data)
            n = bh * bw * d.spp
            block = np.frombuffer(raw, np.uint8)[:n].reshape(
                (bh, bw, d.spp) if d.spp > 1 else (bh, bw))
        else:
            raise SystemExit(f'compression {d.compression} not supported')
        paste(out, block, by0, bx0, y0, x0)
    return out


# --------------------------------------------------------------------------
# JPEG markers


def jpeg_segments(b: bytes):
    """[(marker, start, end)] of the marker segments up to and incl. SOS."""
    if b[:2] != b'\xff\xd8':
        raise SystemExit('JPEG without SOI')
    segs, i = [], 2
    while True:
        if b[i] != 0xFF:
            raise SystemExit(f'JPEG: no marker at {i}')
        m = b[i + 1]
        (length,) = struct.unpack('>H', b[i + 2:i + 4])
        segs.append((m, i, i + 2 + length))
        i += 2 + length
        if m == 0xDA:
            return segs


def jpeg_markers(b: bytes) -> list[str]:
    """Readable marker list, e.g. ['SOI', 'DQT', 'SOF0 240x16 R,G,B 1x1']."""
    out = ['SOI']
    for m, s, e in jpeg_segments(b):
        name = MARKER_NAMES.get(m, f'0x{m:02X}')
        if m == 0xC0:
            p = b[s + 4:e]
            comps = [p[6 + 3 * k:9 + 3 * k] for k in range(p[5])]
            name += ' %dx%d %s %s' % (
                struct.unpack('>H', p[3:5])[0], struct.unpack('>H', p[1:3])[0],
                ','.join(chr(c[0]) for c in comps),
                ','.join(f'{c[1] >> 4}x{c[1] & 15}' for c in comps))
        out.append(name)
    out.append('EOI' if b[-2:] == b'\xff\xd9' else 'no EOI')
    return out


def segment_payloads(b: bytes, marker: int) -> list[bytes]:
    return [b[s + 4:e] for m, s, e in jpeg_segments(b) if m == marker]


def encode_rgb_jpeg_strip(strip, quality):
    """RGB-encoded baseline JPEG like the source's, without libjpeg's APP14."""
    enc = imagecodecs.jpeg8_encode(strip, level=quality, colorspace='RGB',
                                   outcolorspace='RGB', optimize=True)
    app14 = [(s, e) for m, s, e in jpeg_segments(enc) if m == 0xEE]
    if len(app14) != 1:
        raise SystemExit(f'encoder wrote {len(app14)} APP14 segments')
    s, e = app14[0]
    return enc, enc[:s] + enc[e:]


# --------------------------------------------------------------------------
# Building


def tile_chunks_lzw(img, th, tw):
    h, w = img.shape[:2]
    chunks = []
    for y in range(0, h, th):
        for x in range(0, w, tw):
            tile = np.zeros((th, tw, *img.shape[2:]), np.uint8)
            block = img[y:y + th, x:x + tw]
            tile[:block.shape[0], :block.shape[1]] = block
            chunks.append(imagecodecs.lzw_encode(tile.tobytes()))
    return chunks


def strip_chunks(img, rps, encode):
    return [encode(np.ascontiguousarray(img[y:y + rps]))
            for y in range(0, img.shape[0], rps)]


def crop_entries(d: Directory, width, height):
    out = []
    for e in d.entries:
        if e.code in SIZE_TAGS:
            raw = pack_uints(e.dtype, [width if e.code == 256 else height])
            out.append(Entry(e.code, e.dtype, 1, raw, e.srcpos))
        elif e.code in DATA_TAGS:
            out.append(Entry(e.code, e.dtype, None, None, e.srcpos))
        else:
            out.append(Entry(e.code, e.dtype, e.count, e.raw, e.srcpos))
    return out


def build(src, out_path, x, y, w, h, report):
    """Write the crop; return what verification needs."""
    fh = src.filehandle
    bigtiff, dirs = read_directories(fh)
    lay = Layout(dirs)
    src.pages.useframes = False
    pages = [src.pages[i] for i in range(len(dirs))]
    for p, d in zip(pages, dirs):
        if p.offset != d.offset:
            raise SystemExit('tifffile and the IFD walk disagree')
    quality = scan_profile_value(dirs[0].description, 'JPEGQuality')

    plan = []  # per directory: (crop rectangle or None, how)
    outdirs = []
    for i, d in enumerate(dirs):
        if i in lay.associated:
            chunks = [read_chunk(fh, d, j) for j in range(len(d.offsets))]
            entries = crop_entries(d, d.width, d.height)
            plan.append((None, 'copied'))
        else:
            k = lay.level_of[i]
            ry, rx, rh, rw = y >> k, x >> k, h >> k, w >> k
            if (ry + rh) > d.height or (rx + rw) > d.width:
                raise SystemExit(f'IFD {i}: crop outside level {k}')
            if d.compression == JPEG and d.tiled:
                th, tw = d.value(323), d.value(322)
                if ry % th or rx % tw:
                    raise SystemExit(f'IFD {i}: crop not on the tile grid')
                chunks = [read_chunk(fh, d, j)
                          for j, _, _ in chunk_grid(d, ry, rx, rh, rw)]
                how = 'tiles copied'
            elif d.compression == JPEG:
                rps = d.value(278)
                if ry % rps or rx % 8:
                    raise SystemExit(f'IFD {i}: crop not on strip/MCU grid')
                if quality is None:
                    raise SystemExit('no ScanProfile JPEGQuality')
                img = region_tifffile(src, pages[i], d, ry, rx, rh, rw)
                if d.spp == 3:
                    fraction = float((img.min(axis=2) < TISSUE_MAX).mean())
                    report['tissue'] = (k, fraction)
                encoded = []

                def encode(strip, encoded=encoded):
                    with_app14, chunk = encode_rgb_jpeg_strip(strip,
                                                              int(quality))
                    encoded.append(with_app14)
                    return chunk

                chunks = strip_chunks(img, rps, encode)
                report['encoder_markers'] = jpeg_markers(encoded[0])
                how = f'strips re-encoded JPEG q{quality}'
            elif d.compression == LZW:
                if 317 in d.tags and d.value(317) != 1:
                    raise SystemExit('predictor not supported')
                img = region_tifffile(src, pages[i], d, ry, rx, rh, rw)
                if d.tiled:
                    chunks = tile_chunks_lzw(img, d.value(323), d.value(322))
                    how = 'tiles re-encoded LZW'
                else:
                    chunks = strip_chunks(img, d.value(278), lambda s:
                                          imagecodecs.lzw_encode(s.tobytes()))
                    how = 'strips re-encoded LZW'
            else:
                raise SystemExit(f'IFD {i}: compression {d.compression}')
            entries = crop_entries(d, rw, rh)
            plan.append(((ry, rx, rh, rw), how))
        for e in entries:
            if e.code in DATA_TAGS:
                e.count = len(chunks)
        outdirs.append((entries, chunks))
    write_tiff(out_path, bigtiff, outdirs)
    return bigtiff, dirs, lay, plan, quality


# --------------------------------------------------------------------------
# Verification


def compare_layout(src_dirs, out_dirs, plan, out_bigtiff,
                   src_bigtiff) -> list[str]:
    problems = []
    if out_bigtiff != src_bigtiff:
        problems.append('BigTIFF flag differs')
    if len(out_dirs) != len(src_dirs):
        return problems + [f'{len(out_dirs)} IFDs, source {len(src_dirs)}']
    vsize = 8 if src_bigtiff else 4
    for i, (sd, od) in enumerate(zip(src_dirs, out_dirs)):
        sig_s = [(e.code, e.dtype) for e in sd.entries]
        sig_o = [(e.code, e.dtype) for e in od.entries]
        if sig_s != sig_o:
            problems.append(f'IFD {i}: entries {sig_o} != source {sig_s}')
            continue
        rect = plan[i][0]
        for se, oe in zip(sd.entries, od.entries):
            if se.code in DATA_TAGS:
                if rect is None and oe.count != se.count:
                    problems.append(f'IFD {i} tag {se.code}: count')
                continue
            if se.code in SIZE_TAGS and rect is not None:
                want = rect[3] if se.code == 256 else rect[2]
                if oe.uints() != (want,):
                    problems.append(f'IFD {i}: size tag {se.code}')
                continue
            if (oe.count, oe.raw) != (se.count, se.raw):
                problems.append(f'IFD {i} tag {se.code}: value differs')
        order_s = [e.code for e in sorted(
            (e for e in sd.entries if e.size > vsize), key=lambda e: e.srcpos)]
        order_o = [e.code for e in sorted(
            (e for e in od.entries if e.size > vsize), key=lambda e: e.srcpos)]
        if [c for c in order_s if c in order_o] != order_o:
            problems.append(f'IFD {i}: out-of-line value order {order_o}')
        if od.offset > min(min(d.offsets) for d in out_dirs):
            problems.append(f'IFD {i} not before the image data')
    return problems


def compare_tifffile_tags(src_tf, out_tf) -> list[str]:
    """Second opinion on the tag layout, through tifffile's parser."""
    problems = []
    for i in range(len(src_tf.pages)):
        sp, op = src_tf.pages[i], out_tf.pages[i]
        s = [(t.code, t.dtype, t.count) for t in sp.tags.values()]
        o = [(t.code, t.dtype, t.count) for t in op.tags.values()]
        s = [(c, t, n if c not in DATA_TAGS else None) for c, t, n in s]
        o = [(c, t, n if c not in DATA_TAGS else None) for c, t, n in o]
        if s != o:
            problems.append(f'tifffile IFD {i}: tags {o} != {s}')
        for a in ('compression', 'photometric', 'planarconfig', 'predictor',
                  'is_tiled', 'tilewidth', 'tilelength', 'rowsperstrip',
                  'subfiletype', 'samplesperpixel', 'bitspersample', 'dtype',
                  'software', 'description', 'is_qpi'):
            if getattr(sp, a) != getattr(op, a):
                problems.append(f'tifffile IFD {i} {a}: '
                                f'{getattr(op, a)!r} != {getattr(sp, a)!r}')
    return problems


def verify(src, out_path, bigtiff, src_dirs, lay, plan, report, ome_path):
    problems = []
    fh = src.filehandle
    with TiffFile(out_path) as out:
        out_bigtiff, out_dirs = read_directories(out.filehandle)
        problems += compare_layout(src_dirs, out_dirs, plan, out_bigtiff,
                                   bigtiff)
        out.pages.useframes = False
        if len(out.pages) == len(src.pages):
            problems += compare_tifffile_tags(src, out)
        print(f'tag layout: {len(out_dirs)} IFDs, '
              f'{"BigTIFF" if out_bigtiff else "classic TIFF"}, '
              f'{"equal to the source" if not problems else "DIFFERENT"}')

        # Raw chunks, located through tifffile's parser of the output.
        ofh = out.filehandle
        for i, (rect, how) in enumerate(plan):
            if how not in ('copied', 'tiles copied'):
                continue
            d = src_dirs[i]
            op = out.pages[i]
            got = []
            for off, n in zip(op.dataoffsets, op.databytecounts):
                ofh.seek(off)
                got.append(ofh.read(n))
            if rect is None:
                want = [read_chunk(fh, d, j) for j in range(len(d.offsets))]
            else:
                want = [read_chunk(fh, d, j)
                        for j, _, _ in chunk_grid(d, *rect)]
            same = got == want
            print(f'IFD {i}: {len(got)} {"tiles" if d.tiled else "strips"} '
                  f'{"byte-identical" if same else "DIFFERENT"} to the source')
            if not same:
                problems.append(f'IFD {i}: copied data differs')

        # Series as tifffile's QPI reader sees them.
        ss, os_ = src.series, out.series
        names = [s.name for s in os_]
        if not out.is_qpi or names != [s.name for s in ss] or names != [
                'Baseline', 'Thumbnail', 'Macro', 'Label']:
            problems.append(f'QPI series {names}')
        base_s, base_o = ss[0], os_[0]
        if len(base_o.levels) != len(base_s.levels):
            problems.append(f'{len(base_o.levels)} levels, source '
                            f'{len(base_s.levels)}')
        print(f'tifffile: is_qpi={out.is_qpi} series '
              + ', '.join(f'{s.name} {s.shape}' for s in os_)
              + f'; Baseline levels '
              + ', '.join(str(lev.shape) for lev in base_o.levels))

        # Pyramid pixels: output (tifffile) vs source (imagecodecs, raw).
        for k, group in enumerate(lay.levels):
            lev = base_o.levels[k].asarray()
            # tifffile squeezes the band axis of a 1-band (RGB) series.
            nd = 3 if src_dirs[group[0]].spp > 1 else 2
            lev = lev.reshape((len(group), *lev.shape[-nd:]))
            for c, i in enumerate(group):
                rect = plan[i][0]
                want = region_raw(fh, src_dirs[i], *rect)
                got = lev[c]
                if got.shape != want.shape:
                    problems.append(f'level {k} band {c} shape {got.shape}')
                    continue
                if plan[i][1].startswith('strips re-encoded JPEG'):
                    diff = np.abs(got.astype(np.int16) - want)
                    rows = np.nonzero(diff.reshape(diff.shape[0], -1).max(
                        axis=1))[0]
                    print(f'level {k} band {c} {got.shape} re-encoded: '
                          f'max diff {diff.max()}, mean {diff.mean():.4f}, '
                          f'{(diff > 0).mean() * 100:.3f}% of samples differ'
                          + (f', in rows {rows.min()}-{rows.max()} '
                             f'({len(rows)} rows; the others identical)'
                             if len(rows) else ''))
                    continue
                same = got.shape == want.shape and np.array_equal(got, want)
                print(f'level {k} band {c} {got.shape} '
                      f'{"identical" if same else "DIFFERENT"}')
                if not same:
                    problems.append(f'pixels differ: level {k} band {c}')
            del lev

        # Re-encoded JPEG strips: markers like the source strips'.
        for i, (rect, how) in enumerate(plan):
            if not how.startswith('strips re-encoded JPEG'):
                continue
            d = src_dirs[i]
            op = out.pages[i]
            src_strips = [read_chunk(fh, d, j)
                          for j, _, _ in chunk_grid(d, *rect)]
            for n, (off, cnt) in enumerate(zip(op.dataoffsets,
                                               op.databytecounts)):
                ofh.seek(off)
                b = ofh.read(cnt)
                mk = jpeg_markers(b)
                smk = jpeg_markers(src_strips[n])
                # Same marker sequence; sizes differ (crop width / rows).
                strip = [re.sub(r' \d+x\d+ ', ' ', m) for m in mk]
                sstrip = [re.sub(r' \d+x\d+ ', ' ', m) for m in smk]
                rows = min(d.value(278), rect[2] - n * d.value(278))
                if (strip != sstrip or mk[2] != f'SOF0 {rect[3]}x{rows} '
                        'R,G,B 1x1,1x1,1x1'
                        or segment_payloads(b, 0xDB) != segment_payloads(
                            src_strips[n], 0xDB)):
                    problems.append(f'IFD {i} strip {n}: markers {mk}, '
                                    f'source {smk}')
                if n == 0:
                    report['strip_markers'] = mk
                    report['source_strip_markers'] = smk
            print(f'IFD {i}: {len(op.dataoffsets)} re-encoded strips, markers '
                  + ' '.join(report['strip_markers']))
            print(f'   encoder output before removing APP14: '
                  + ' '.join(report['encoder_markers']))
            print(f'   source strip: ' + ' '.join(
                report['source_strip_markers']))

        # Associated images, decoded.
        for n in (1, 2, 3):
            same = (os_[n].shape == ss[n].shape
                    and np.array_equal(os_[n].asarray(), ss[n].asarray()))
            print(f'series {n} {os_[n].name!r} {os_[n].shape} '
                  f'{"identical" if same else "DIFFERENT"}')
            if not same:
                problems.append(f'associated {os_[n].name} differs')

        # A third TIFF parser: libtiff must read every directory and decode
        # what tifffile decodes (the writer here is this script's own).
        with open(out_path, 'rb') as f:
            data = f.read()
        nsame = 0
        for i in range(len(out.pages)):
            try:
                a = imagecodecs.tiff_decode(data, index=i)
            except Exception as exc:
                problems.append(f'libtiff IFD {i}: {exc}')
                continue
            b = out.pages[i].asarray()
            if a.size == b.size and np.array_equal(a.reshape(b.shape), b):
                nsame += 1
            else:
                problems.append(f'libtiff IFD {i}: {a.shape} differs')
        print(f'{imagecodecs.tiff_version()} (imagecodecs.tiff_decode): '
              f'{nsame} of {len(out.pages)} IFDs decode as with tifffile')
        del data

        if ome_path:
            problems += compare_ome(ome_path, out, lay)
    return problems


def compare_ome(ome_path, out, lay) -> list[str]:
    """The OME-TIFF crop of the same scan must decode to the same pixels."""
    problems = []
    with open(ome_path, 'rb') as f:
        sha = hashlib.file_digest(f, 'sha256').hexdigest()
    print(f'OME-TIFF crop {ome_path} sha256 {sha}')
    with TiffFile(ome_path) as ome:
        so, sq = ome.series[0], out.series[0]
        if len(so.levels) != len(sq.levels):
            return [f'OME crop has {len(so.levels)} levels']
        for k in range(len(sq.levels)):
            a, b = so.levels[k].asarray(), sq.levels[k].asarray()
            if a.shape != b.shape:
                problems.append(f'OME level {k} shape {a.shape} != {b.shape}')
                continue
            for c in range(a.shape[0]):
                same = np.array_equal(a[c], b[c])
                print(f'vs OME-TIFF crop: level {k} band {c} {b[c].shape} '
                      f'{"identical" if same else "DIFFERENT"}')
                if not same:
                    problems.append(f'OME crop differs: level {k} band {c}')
        for n, name in ((1, 'Thumbnail'), (2, 'Macro'), (3, 'Label')):
            # Not required to match: reported only.
            qa = out.series[n].asarray()
            oa = ome.series[n].asarray()
            if oa.ndim == 3 and oa.shape[0] == 3 and qa.shape[-1] == 3:
                oa = np.moveaxis(oa, 0, -1)
            same = oa.shape == qa.shape and np.array_equal(oa, qa)
            print(f'vs OME-TIFF crop: {name} {ome.series[n].name!r} '
                  f'{"identical" if same else "different"} (informational)')
    return problems


# --------------------------------------------------------------------------


def rank_windows(src, x_step, w, h):
    """Print the tissue fraction of every allowed window on the strip level."""
    _, dirs = read_directories(src.filehandle)
    lay = Layout(dirs)
    i = lay.levels[-1][0]
    k = len(lay.levels) - 1
    src.pages.useframes = False
    img = src.pages[i].asarray()
    tissue = img.min(axis=2) < TISSUE_MAX
    rows = []
    for y in range(0, dirs[0].height - h + 1, x_step):
        for x in range(0, dirs[0].width - w + 1, x_step):
            f = tissue[y >> k:(y + h) >> k, x >> k:(x + w) >> k].mean()
            rows.append((f, x, y))
    rows.sort(key=lambda r: (-r[0], r[2], r[1]))
    print(f'tissue fraction (darkest channel < {TISSUE_MAX}) on level {k}, '
          f'{w}x{h} windows with origins multiples of {x_step}:')
    for f, x, y in rows:
        print(f'  x={x:6d} y={y:6d} {f:.4f}')


DEFAULTS = {
    'hande': dict(x=16384, y=4096, width=3840, height=3520),
    'luca': dict(x=2592, y=6432, width=2528, height=2656),
}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('which', choices=sorted(DEFAULTS))
    ap.add_argument('source')
    ap.add_argument('output')
    ap.add_argument('--x', type=int)
    ap.add_argument('--y', type=int)
    ap.add_argument('--width', type=int)
    ap.add_argument('--height', type=int)
    ap.add_argument('--rank', action='store_true',
                    help='hande: rank the allowed windows by tissue and exit')
    ap.add_argument('--ome', help='luca: the OME-TIFF crop to compare with')
    args = ap.parse_args(argv)
    d = DEFAULTS[args.which]
    x = d['x'] if args.x is None else args.x
    y = d['y'] if args.y is None else args.y
    w = d['width'] if args.width is None else args.width
    h = d['height'] if args.height is None else args.height

    with TiffFile(args.source) as src:
        if not src.is_qpi:
            raise SystemExit('source is not a PerkinElmer QPI TIFF')
        _, dirs = read_directories(src.filehandle)
        lay = Layout(dirs)
        top = len(lay.levels) - 1
        if args.which == 'hande':
            # Tiles copied on levels 0..top-1 (512 px): origin on the
            # coarsest tiled level's grid; size whole pixels at level top.
            tile = dirs[lay.levels[top - 1][0]].value(322) << (top - 1)
            if args.rank:
                rank_windows(src, tile, w, h)
                return 0
            if x % tile or y % tile:
                raise SystemExit(f'origin must be a multiple of {tile}')
        step = 1 << top
        for v in (x, y, w, h):
            if v % step:
                raise SystemExit(f'crop origin and size must be multiples '
                                 f'of {step}')
        if x + w > dirs[0].width or y + h > dirs[0].height:
            raise SystemExit('crop outside level 0')
        ome = args.ome
        if args.which == 'luca' and ome is None:
            guess = os.path.join(os.path.dirname(os.path.abspath(
                args.output)), '..', 'ome-tiff', 'LuCa-7color_crop.ome.tiff')
            ome = guess if os.path.exists(guess) else None
            if ome is None:
                print('OME-TIFF crop not found: comparison skipped')

        report = {}
        bigtiff, src_dirs, lay, plan, quality = build(src, args.output, x, y,
                                                      w, h, report)
        print(f'{args.source}: {"BigTIFF" if bigtiff else "classic TIFF"}, '
              f'{len(src_dirs)} IFDs, {lay.bands} band(s), '
              f'{len(lay.levels)} levels; ScanProfile JPEGQuality {quality}')
        for i, (rect, how) in enumerate(plan):
            where = (f'level {lay.level_of[i]} x={rect[1]} y={rect[0]} '
                     f'{rect[3]}x{rect[2]}' if rect else
                     f'{src_dirs[i].width}x{src_dirs[i].height}')
            print(f'  IFD {i}: {where}: {how}')
        if 'tissue' in report:
            k, f = report['tissue']
            print(f'tissue fraction of the crop on level {k} (darkest '
                  f'channel < {TISSUE_MAX}): {f:.4f}')
        problems = verify(src, args.output, bigtiff, src_dirs, lay, plan,
                          report, ome if args.which == 'luca' else None)

    if problems:
        print('\n'.join(['FAILED:'] + problems), file=sys.stderr)
        return 1
    with open(args.output, 'rb') as f:
        sha = hashlib.file_digest(f, 'sha256').hexdigest()
    print(f'OK {args.output} {os.path.getsize(args.output)} bytes '
          f'sha256 {sha}')
    print(f'tifffile {tifffile.__version__} imagecodecs '
          f'{imagecodecs.__version__} ({imagecodecs.jpeg8_version()}) numpy '
          f'{np.__version__} Python {sys.version.split()[0]}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
