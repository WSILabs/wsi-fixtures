#!/usr/bin/env python3
"""Build fixtures/ome-tiff/retina_large_crop.ome.tiff from retina_large.ome.tiff.

The source is the OME sample-data file `retina_large.ome.tiff`
(downloads.openmicroscopy.org/images/OME-TIFF/2016-06/sub-resolutions/
Z-stack/, CC BY 4.0): a confocal Z-stack (2 channels x 64 focal planes,
8-bit) that Bio-Formats 6.0.0-rc1 converted from an Imaris IMS file. This
script cuts the same rectangle from every plane of every level and keeps the
source's file structure:

- Classic TIFF, little-endian. 192 top-level IFDs: the 128 planes of OME
  Image 0 (DimensionOrder XYZCT: IFD = 64 * channel + z), each with 2 SubIFDs
  (levels 1-2), then the 64 planes of Image 1 (Imaris' second resolution
  level: 2 channels x 32 planes at 1/8 scale), each with an empty SubIFDs tag.
- Every plane: 1 sample, uint8, PhotometricInterpretation 3 (palette) with
  the source's ColorMap (red or green ramp of index x 256), Adobe Deflate
  (8), no predictor, one row per strip.
- Every tag the source has, with the source's tag types and values
  (Software, resolution rationals, PlanarConfiguration, SampleFormat,
  NewSubfileType as SHORT on SubIFDs, StripByteCounts as LONG, the
  ImageJ-style description on every IFD after the first). Only sizes and
  data offsets change.
- The OME-XML is the source's, byte for byte, except: both Images' Pixels
  SizeX/SizeY, the PyramidResolution sizes, and the file UUID/FileName (a new
  UUID derived from the source's UUID and the crop rectangle, so the output
  is reproducible).

The crop's origin and size must be multiples of 8, so level k (= level 0 /
2**k) and Image 1 (= level 0 / 8) crop on whole pixels.

After writing, the script verifies the result against the source: every
plane of every level pixel-identical (the source's strips are decoded
straight from their Deflate bytes with zlib, independently of the tifffile
path used to build the crop), the tag layout of every IFD equal to the
source's, and the OME-XML series read back as the source's, cropped.

Usage:
    python make_retina_crop.py SOURCE.ome.tiff OUTPUT.ome.tiff \
        [--x 392 --y 576 --width 576 --height 384]

Requires numpy and tifffile (built with tifffile 2026.12.12, imagecodecs
2026.11.11, numpy 2.5.5 on Python 3.14).
"""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import sys
import uuid
import zlib

import numpy as np
import tifffile
from tifffile import TiffFile, TiffPage, TiffWriter

NCHANNELS = 2
NZ = (64, 32)  # focal planes of Image 0 and Image 1
NTOP0 = NCHANNELS * NZ[0]  # 128 IFDs of Image 0
NTOP = NTOP0 + NCHANNELS * NZ[1]  # 192
NSUB = 2  # SubIFDs of each Image 0 plane
IMAGE1_SCALE = 8
STEP = 8  # crop must sit on whole pixels at 1/8

DATA_TAGS = {273, 279, 324, 325}
SIZE_TAGS = {256, 257}
SUBIFDS_TAG = 330
DESCRIPTION_TAG = 270
ZLIB_LEVEL = 9


def scale_of(key) -> int:
    i, k = key
    return IMAGE1_SCALE if i >= NTOP0 else 1 << k


def load_pages(tf: TiffFile) -> dict:
    """Return {(top IFD, level): TiffPage}; level 0 is the top-level page."""
    tf.pages.useframes = False
    fh = tf.filehandle
    if len(tf.pages) != NTOP:
        raise SystemExit(f'expected {NTOP} top-level IFDs, found {len(tf.pages)}')
    pages = {}
    for i in range(NTOP):
        fh.seek(tf.pages[i].offset)
        top = TiffPage(tf, index=i)
        pages[(i, 0)] = top
        want = NSUB if i < NTOP0 else 0
        if len(top.subifds or ()) != want:
            raise SystemExit(f'IFD {i}: expected {want} SubIFDs')
        for k, off in enumerate(top.subifds or (), start=1):
            fh.seek(off)
            pages[(i, k)] = TiffPage(tf, index=(i, k - 1))
    return pages


def raw_tag_bytes(tf: TiffFile, page: TiffPage, code: int) -> bytes:
    """Return the tag's stored bytes (ASCII tags without the final NUL)."""
    tag = page.tags[code]
    tf.filehandle.seek(tag.valueoffset)
    data = tf.filehandle.read(tag.count)
    return data[:-1] if data.endswith(b'\x00') else data


def rect(key, x, y, w, h):
    s = scale_of(key)
    return x // s, y // s, w // s, h // s


def read_region_zlib(tf, page, x0, y0, w, h) -> np.ndarray:
    """Independent reader for verification: inflate the source's strips."""
    assert not page.is_tiled and page.compression == 8 and page.predictor == 1
    assert page.samplesperpixel == 1 and page.bitspersample == 8
    assert page.rowsperstrip == 1
    out = np.empty((h, w), dtype=np.uint8)
    fh = tf.filehandle
    for r in range(h):
        idx = y0 + r
        fh.seek(page.dataoffsets[idx])
        row = zlib.decompress(fh.read(page.databytecounts[idx]))
        out[r] = np.frombuffer(row, np.uint8)[x0:x0 + w]
    return out


def crop_uuid(source_uuid: str, x, y, w, h) -> str:
    name = (f'wsi-fixtures:retina_large_crop.ome.tiff:{source_uuid}:'
            f'x={x},y={y},w={w},h={h}')
    return f'urn:uuid:{uuid.uuid5(uuid.NAMESPACE_URL, name)}'


def edit_omexml(xml: bytes, src_sizes, x, y, w, h, filename: str) -> bytes:
    """Change only what the crop changes; keep every other byte."""
    def sub1(pattern, repl, data, count=1):
        new, n = re.subn(pattern, repl, data, flags=re.DOTALL)
        if n != count:
            raise SystemExit(f'OME-XML edit {pattern!r}: {n} matches, '
                             f'expected {count}')
        return new

    # Each Image's Pixels SizeX/SizeY (only in its Pixels start tag).
    for img, scale in ((0, 1), (1, IMAGE1_SCALE)):
        m = re.search(rb'<Pixels [^>]*ID="Pixels:%d"[^>]*>' % img, xml)
        if not m:
            raise SystemExit(f'OME-XML: no Pixels:{img}')
        sw, sh = src_sizes[img]
        tag = m.group(0)
        tag = sub1(rb'SizeX="%d"' % sw, b'SizeX="%d"' % (w // scale), tag)
        tag = sub1(rb'SizeY="%d"' % sh, b'SizeY="%d"' % (h // scale), tag)
        xml = xml[:m.start()] + tag + xml[m.end():]

    # PyramidResolution: sizes of Image 0's levels 1-2 ("width height").
    for k in range(1, NSUB + 1):
        xml = sub1(rb'<M K="%d">\d+ \d+</M>' % k,
                   b'<M K="%d">%d %d</M>' % (k, w >> k, h >> k), xml)

    # File identity: the root UUID and every TiffData UUID/FileName name the
    # source file. Point them at this file instead.
    src = re.search(rb'<OME [^>]*UUID="(urn:uuid:[0-9a-f-]+)"', xml)
    if not src:
        raise SystemExit('OME-XML: no root UUID')
    old_uuid = src.group(1)
    new_uuid = crop_uuid(old_uuid.decode(), x, y, w, h).encode()
    ntiffdata = len(re.findall(rb'<TiffData ', xml))
    if ntiffdata != NTOP:
        raise SystemExit(f'OME-XML: {ntiffdata} TiffData, expected {NTOP}')
    xml = sub1(rb'UUID="' + re.escape(old_uuid) + rb'"',
               b'UUID="' + new_uuid + b'"', xml)
    xml = sub1(rb'<UUID FileName="[^"]*">' + re.escape(old_uuid) + rb'</UUID>',
               b'<UUID FileName="' + filename.encode() + b'">' + new_uuid
               + b'</UUID>', xml, count=ntiffdata)
    if old_uuid in xml:
        raise SystemExit('OME-XML: source UUID still present')
    return xml


def write_kwargs(tf, page, description: bytes) -> dict:
    """tifffile.write options reproducing the source page's tags."""
    if page.compression != 8 or page.predictor != 1 or page.photometric != 3:
        raise SystemExit(f'unexpected compression/predictor/photometric on {page.index}')
    kw = dict(
        compression='zlib',
        compressionargs={'level': ZLIB_LEVEL},
        photometric='palette',
        colormap=page.colormap,
        description=description,
        software=raw_tag_bytes(tf, page, 305),
        resolution=(page.tags[282].value, page.tags[283].value),
        resolutionunit=page.tags[296].value,
        rowsperstrip=page.rowsperstrip,
        metadata=None,
        extratags=[],
    )
    # Tags tifffile does not write the way the source has them: add them
    # verbatim (type and count as stored). tifffile writes no
    # NewSubfileType (we don't pass subfiletype; the source's is a SHORT),
    # no SampleFormat for unsigned data and no PlanarConfiguration for
    # 1-sample pages. Image 1's IFDs carry an empty SubIFDs tag (count 0);
    # Image 0's SubIFDs come from write(subifds=2).
    for code in (254, 284, 330, 339):
        if code not in page.tags:
            continue
        t = page.tags[code]
        if code == 330 and t.count:
            continue
        kw['extratags'].append((code, t.dtype, t.count, t.value, False))
    return kw


class allow_extratags:
    """Let TiffWriter.write accept extratags 284, 330 and 339.

    tifffile drops a fixed set of structural tags from extratags
    (TIFF.TAG_FILTERED, a cached property on the TIFF singleton). It never
    writes SampleFormat for unsigned data, PlanarConfiguration for 1-sample
    pages or an empty SubIFDs tag, but the source has them. This narrows the
    filter for the duration of the write; write() still skips any extratag
    it has already written itself.
    """

    CODES = frozenset({284, 330, 339})

    def __enter__(self):
        self.saved = tifffile.TIFF.TAG_FILTERED
        tifffile.TIFF.__dict__['TAG_FILTERED'] = self.saved - self.CODES
        return self

    def __exit__(self, *exc):
        tifffile.TIFF.__dict__['TAG_FILTERED'] = self.saved


class LongCountWriter(TiffWriter):
    """TiffWriter that stores StripByteCounts as LONG, as the source does.

    tifffile picks the smallest type that fits (SHORT for these strips).
    """

    def _bytecount_format(self, bytecounts, compression, /):
        return self.tiff.offsetformat[1]


def patch_tags(out_path, src_pages):
    """Make every output tag's type (and static value) equal the source's.

    Covers what tifffile cannot be told; all are rewritten in place and none
    changes size.
    """
    with TiffFile(out_path, mode='r+b') as tf:
        out_pages = load_pages(tf)
        for key, sp in src_pages.items():
            op = out_pages[key]
            for code, st in sp.tags.items():
                if code in DATA_TAGS or code == DESCRIPTION_TAG:
                    continue
                ot = op.tags.get(code)
                if ot is None:
                    raise SystemExit(f'{key}: tag {code} missing in output')
                if code in SIZE_TAGS or code == SUBIFDS_TAG:
                    value = ot.value  # keep the output's own size / offsets
                else:
                    value = st.value
                if code == 320:
                    if ot.dtype != st.dtype or not np.array_equal(ot.value, value):
                        raise SystemExit(f'{key}: ColorMap differs')
                    continue
                if ot.dtype == st.dtype and ot.value == value:
                    continue
                if code in (282, 283):
                    value = tuple(value)
                ot.overwrite(value, dtype=st.dtype)


def compare_structure(src_pages, out_pages) -> list[str]:
    problems = []
    for key, sp in src_pages.items():
        op = out_pages[key]
        attrs = ('is_tiled', 'rowsperstrip', 'compression', 'predictor',
                 'planarconfig', 'photometric', 'samplesperpixel',
                 'bitspersample', 'subfiletype', 'dtype')
        for a in attrs:
            if getattr(sp, a) != getattr(op, a):
                problems.append(f'{key} {a}: {getattr(sp, a)!r} != '
                                f'{getattr(op, a)!r}')
        if not np.array_equal(sp.colormap, op.colormap):
            problems.append(f'{key} colormap differs')
        st = {c: (t.dtype, t.count) for c, t in sp.tags.items()}
        ot = {c: (t.dtype, t.count) for c, t in op.tags.items()}
        if set(st) != set(ot):
            problems.append(f'{key} tag set: source {sorted(st)} output '
                            f'{sorted(ot)}')
        for c in set(st) & set(ot):
            if st[c][0] != ot[c][0]:
                problems.append(f'{key} tag {c} type {st[c][0]} != '
                                f'{ot[c][0]}')
            if c not in DATA_TAGS | {DESCRIPTION_TAG} and st[c][1] != ot[c][1]:
                problems.append(f'{key} tag {c} count {st[c][1]} != '
                                f'{ot[c][1]}')
            if c not in DATA_TAGS | SIZE_TAGS | {DESCRIPTION_TAG, SUBIFDS_TAG, 320}:
                if sp.tags[c].value != op.tags[c].value:
                    problems.append(f'{key} tag {c} value '
                                    f'{sp.tags[c].value!r} != '
                                    f'{op.tags[c].value!r}')
        if key != (0, 0):
            if sp.tags[DESCRIPTION_TAG].value != op.tags[DESCRIPTION_TAG].value:
                problems.append(f'{key} ImageDescription differs')
    return problems


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('source')
    ap.add_argument('output')
    ap.add_argument('--x', type=int, default=392)
    ap.add_argument('--y', type=int, default=576)
    ap.add_argument('--width', type=int, default=576)
    ap.add_argument('--height', type=int, default=384)
    a = ap.parse_args()
    x, y, w, h = a.x, a.y, a.width, a.height
    if any(v % STEP for v in (x, y, w, h)) or w <= 0 or h <= 0:
        raise SystemExit(f'origin and size must be positive multiples of {STEP}')

    with TiffFile(a.source) as src:
        src_pages = load_pages(src)
        base0, base1 = src_pages[(0, 0)], src_pages[(NTOP0, 0)]
        sizes = {0: (base0.imagewidth, base0.imagelength),
                 1: (base1.imagewidth, base1.imagelength)}
        for key, p in src_pages.items():
            cx, cy, cw, ch = rect(key, x, y, w, h)
            if cx + cw > p.imagewidth or cy + ch > p.imagelength:
                raise SystemExit(f'crop {x},{y} {w}x{h} falls outside {key} '
                                 f'({p.imagewidth}x{p.imagelength})')
        xml = edit_omexml(raw_tag_bytes(src, base0, DESCRIPTION_TAG), sizes,
                          x, y, w, h, os.path.basename(a.output))

        tmp = a.output + '.tmp'
        with allow_extratags(), LongCountWriter(tmp, bigtiff=False, byteorder='<') as tw:
            for i in range(NTOP):
                keys = [(i, k) for k in range(NSUB + 1 if i < NTOP0 else 1)]
                for k, key in enumerate(keys):
                    p = src_pages[key]
                    cx, cy, cw, ch = rect(key, x, y, w, h)
                    data = p.asarray()[cy:cy + ch, cx:cx + cw]
                    desc = xml if key == (0, 0) else raw_tag_bytes(src, p, DESCRIPTION_TAG)
                    kw = write_kwargs(src, p, desc)
                    if k == 0 and len(keys) > 1:
                        kw['subifds'] = NSUB
                    tw.write(data, **kw)
        patch_tags(tmp, src_pages)

        # Verify against the source, independently of the write path.
        with TiffFile(tmp) as out:
            out_pages = load_pages(out)
            problems = compare_structure(src_pages, out_pages)
            for key, sp in src_pages.items():
                cx, cy, cw, ch = rect(key, x, y, w, h)
                want = read_region_zlib(src, sp, cx, cy, cw, ch)
                got = read_region_zlib(out, out_pages[key], 0, 0, cw, ch)
                if out_pages[key].imagewidth != cw or out_pages[key].imagelength != ch:
                    problems.append(f'{key} size {out_pages[key].shape}')
                elif not np.array_equal(want, got):
                    problems.append(f'{key} pixels differ')
            sseries, oseries = src.series, out.series
            if len(oseries) != len(sseries):
                problems.append(f'{len(oseries)} series, source {len(sseries)}')
            for si, (ss, os_) in enumerate(zip(sseries, oseries)):
                s = IMAGE1_SCALE if si else 1
                if ss.axes != os_.axes or len(ss.levels) != len(os_.levels):
                    problems.append(f'series {si}: {os_.axes} {len(os_.levels)} levels')
                for li, (sl, ol) in enumerate(zip(ss.levels, os_.levels)):
                    f = s << li
                    want = sl.asarray()[..., y // f:y // f + h // f, x // f:x // f + w // f]
                    if not np.array_equal(want, ol.asarray()):
                        problems.append(f'series {si} level {li} differs')
            if problems:
                os.remove(tmp)
                raise SystemExit('verification failed:\n  ' + '\n  '.join(problems[:40]))
    os.replace(tmp, a.output)

    data = open(a.output, 'rb').read()
    print(f'{a.output}: {len(data)} bytes, sha256 {hashlib.sha256(data).hexdigest()}')
    print(f'crop level 0 x={x} y={y} {w}x{h}; verified {len(src_pages)} pages '
          f'pixel-identical, tags and series as the source')


if __name__ == '__main__':
    sys.exit(main())
