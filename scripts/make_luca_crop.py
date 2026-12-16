#!/usr/bin/env python3
"""Build fixtures/ome-tiff/LuCa-7color_crop.ome.tiff from LuCa-7color_Scan1.ome.tiff.

The source is the OME sample-data file `LuCa-7color_Scan1.ome.tiff`
(downloads.openmicroscopy.org/images/OME-TIFF/2016-06/sub-resolutions/
Fluorescence/, CC BY 4.0): a 5-channel fluorescence pyramid that Bio-Formats
6.0.0-rc1 converted from a PerkinElmer Vectra scan. This script cuts the same
rectangle from every pyramid level and keeps the source's file structure:

- BigTIFF, little-endian. One top-level IFD per channel (5), each with 5
  SubIFDs (levels 1-5); then thumbnail, Overview and Label IFDs.
- Channel planes: 1 sample, MINISBLACK, uint8, LZW, no predictor. Levels 0-2
  tiled 512x512; levels 3-5 stripped, one row per strip.
- Associated images: RGB, PlanarConfiguration=2 (separate), LZW, one row per
  strip; pixels copied unchanged.
- Every tag the source has, with the source's tag types and values (Software,
  resolution rationals, SampleFormat, NewSubfileType as SHORT, ImageWidth/
  ImageLength/RowsPerStrip/SubIFDs as LONG8, the ImageJ-style description on
  every IFD after the first). Only sizes and data offsets change.
- The OME-XML is the source's, byte for byte, except: Image 0 SizeX/SizeY,
  the PyramidResolution sizes, and the file UUID/FileName (a new UUID derived
  from the source's UUID and the crop rectangle, so the output is
  reproducible).

The crop's origin and size must be multiples of 32, so level k (= level 0 /
2**k) crops on whole pixels down to level 5.

After writing, the script verifies the result against the source: every
channel and level pixel-identical (the source's tiles are decoded straight
from their LZW bytes with imagecodecs, independently of the tifffile path used
to build the crop), the associated images identical, the tag layout of every
IFD equal to the source's, and the OME-XML series read back as the source's.

Usage:
    python make_luca_crop.py SOURCE.ome.tiff OUTPUT.ome.tiff \
        [--x 2592 --y 6432 --width 2528 --height 2656]

Requires numpy, tifffile and imagecodecs (built with tifffile 2026.12.12,
imagecodecs 2026.11.11, numpy 2.5.5 on Python 3.14). Reads only the source
tiles the crop needs; never loads a whole level 0 plane.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import os
import re
import sys
import uuid
import warnings
import xml.etree.ElementTree as ET

import imagecodecs
import numpy as np
import tifffile
from tifffile import TiffFile, TiffPage, TiffWriter

NCHANNELS = 5
NLEVELS = 6  # level 0 + 5 SubIFDs
ASSOCIATED = (5, 6, 7)  # thumbnail, Overview, Label
STEP = 1 << (NLEVELS - 1)  # 32: crop must sit on whole pixels at level 5

# Tags that hold image data locations or sizes; everything else is copied.
DATA_TAGS = {273, 279, 324, 325}
SIZE_TAGS = {256, 257}
SUBIFDS_TAG = 330
DESCRIPTION_TAG = 270


def load_pages(tf: TiffFile) -> dict:
    """Return {(channel, level): TiffPage} plus {('assoc', ifd): TiffPage}."""
    tf.pages.useframes = False
    fh = tf.filehandle
    pages = {}
    tops = []
    for i in range(len(tf.pages)):
        fh.seek(tf.pages[i].offset)
        tops.append(TiffPage(tf, index=i))
    for c in range(NCHANNELS):
        top = tops[c]
        pages[(c, 0)] = top
        if len(top.subifds or ()) != NLEVELS - 1:
            raise SystemExit(f'IFD {c}: expected {NLEVELS - 1} SubIFDs')
        for k, off in enumerate(top.subifds, start=1):
            fh.seek(off)
            pages[(c, k)] = TiffPage(tf, index=(c, k - 1))
    for i in ASSOCIATED:
        pages[('assoc', i)] = tops[i]
    if len(tops) != NCHANNELS + len(ASSOCIATED):
        raise SystemExit(f'expected {NCHANNELS + len(ASSOCIATED)} top IFDs')
    return pages


def raw_tag_bytes(tf: TiffFile, page: TiffPage, code: int) -> bytes:
    """Return the tag's stored bytes (ASCII tags without the final NUL)."""
    tag = page.tags[code]
    tf.filehandle.seek(tag.valueoffset)
    data = tf.filehandle.read(tag.count)
    return data[:-1] if data.endswith(b'\x00') else data


def read_region_tifffile(tf, page, y0, x0, h, w) -> np.ndarray:
    """Read [y0:y0+h, x0:x0+w] of a 1-sample page, decoding only needed tiles."""
    if not page.is_tiled:
        return page.asarray()[y0:y0 + h, x0:x0 + w].copy()
    tl, tw = page.tilelength, page.tilewidth
    ntx = math.ceil(page.imagewidth / tw)
    out = np.empty((h, w), dtype=page.dtype)
    fh = tf.filehandle
    for ty in range(y0 // tl, (y0 + h - 1) // tl + 1):
        for tx in range(x0 // tw, (x0 + w - 1) // tw + 1):
            idx = ty * ntx + tx
            fh.seek(page.dataoffsets[idx])
            data = fh.read(page.databytecounts[idx])
            tile, _, shape = page.decode(data, idx)
            tile = tile.reshape(shape)[0, :, :, 0]
            copy_tile(out, tile, ty * tl, tx * tw, y0, x0)
    return out


def read_region_raw_lzw(tf, page, y0, x0, h, w) -> np.ndarray:
    """Independent reader for verification: LZW-decode tile bytes directly."""
    assert page.is_tiled and page.compression == 5 and page.predictor == 1
    assert page.samplesperpixel == 1 and page.bitspersample == 8
    tl, tw = page.tilelength, page.tilewidth
    ntx = math.ceil(page.imagewidth / tw)
    out = np.empty((h, w), dtype=np.uint8)
    fh = tf.filehandle
    for ty in range(y0 // tl, (y0 + h - 1) // tl + 1):
        for tx in range(x0 // tw, (x0 + w - 1) // tw + 1):
            idx = ty * ntx + tx
            fh.seek(page.dataoffsets[idx])
            raw = imagecodecs.lzw_decode(fh.read(page.databytecounts[idx]))
            tile = np.frombuffer(raw, np.uint8)[:tl * tw].reshape(tl, tw)
            copy_tile(out, tile, ty * tl, tx * tw, y0, x0)
    return out


def copy_tile(out, tile, ty0, tx0, y0, x0):
    h, w = out.shape
    sy0, sx0 = max(y0, ty0), max(x0, tx0)
    sy1 = min(y0 + h, ty0 + tile.shape[0])
    sx1 = min(x0 + w, tx0 + tile.shape[1])
    out[sy0 - y0:sy1 - y0, sx0 - x0:sx1 - x0] = tile[sy0 - ty0:sy1 - ty0,
                                                      sx0 - tx0:sx1 - tx0]


def crop_uuid(source_uuid: str, x, y, w, h) -> str:
    name = (f'wsi-fixtures:LuCa-7color_crop.ome.tiff:{source_uuid}:'
            f'x={x},y={y},w={w},h={h}')
    return f'urn:uuid:{uuid.uuid5(uuid.NAMESPACE_URL, name)}'


def edit_omexml(xml: bytes, x, y, w, h, filename: str) -> bytes:
    """Change only what the crop changes; keep every other byte."""
    def sub1(pattern, repl, data, count=1):
        new, n = re.subn(pattern, repl, data, flags=re.DOTALL)
        if n != count:
            raise SystemExit(f'OME-XML edit {pattern!r}: {n} matches, '
                             f'expected {count}')
        return new

    # Image 0 Pixels SizeX/SizeY (only the Pixels:0 start tag).
    m = re.search(rb'<Pixels [^>]*ID="Pixels:0"[^>]*>', xml)
    if not m:
        raise SystemExit('OME-XML: no Pixels:0')
    tag = m.group(0)
    tag = sub1(rb'SizeX="24960"', b'SizeX="%d"' % w, tag)
    tag = sub1(rb'SizeY="34560"', b'SizeY="%d"' % h, tag)
    xml = xml[:m.start()] + tag + xml[m.end():]

    # PyramidResolution: sizes of levels 1-5 ("width height").
    for k in range(1, NLEVELS):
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
    if page.compression != 5 or page.predictor != 1:
        raise SystemExit(f'unexpected compression/predictor on {page.index}')
    kw = dict(
        compression='lzw',
        photometric=page.photometric,
        description=description,
        software=raw_tag_bytes(tf, page, 305),
        resolution=(page.tags[282].value, page.tags[283].value),
        resolutionunit=page.tags[296].value,
        metadata=None,
        extratags=[],
    )
    if page.samplesperpixel > 1:
        kw['planarconfig'] = page.planarconfig
    if page.is_tiled:
        kw['tile'] = (page.tilelength, page.tilewidth)
    else:
        kw['rowsperstrip'] = page.rowsperstrip
    # Tags tifffile does not write the way the source has them: add them
    # verbatim (type and count as stored). tifffile writes no
    # NewSubfileType (we don't pass subfiletype; the source's is a SHORT),
    # no SampleFormat for unsigned data, and no PlanarConfiguration for
    # 1-sample pages (for 3-sample pages it writes 284 itself). The source's
    # associated-image IFDs also carry an empty SubIFDs tag (count 0); the
    # channel IFDs' SubIFDs come from write(subifds=5).
    for code in (254, 284, 330, 339):
        if code not in page.tags:
            continue
        t = page.tags[code]
        if code == 284 and page.samplesperpixel > 1:
            continue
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
    """TiffWriter that stores StripByteCounts/TileByteCounts as LONG8.

    tifffile picks the smallest type that fits (SHORT or LONG); the source
    stores every byte count as LONG8, like its offsets.
    """

    def _bytecount_format(self, bytecounts, compression, /):
        return self.tiff.offsetformat[1]


def patch_tags(out_path, src_pages):
    """Make every output tag's type (and static value) equal the source's.

    Covers what tifffile cannot be told: ImageWidth/ImageLength/RowsPerStrip
    and SubIFDs as LONG8 (tifffile writes LONG and IFD8), and resolution
    rationals as stored (tifffile reduces 156878/1000 to 78439/500). All are
    rewritten in place; none changes size.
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
                if ot.dtype == st.dtype and ot.value == value:
                    continue
                if code in (282, 283):
                    value = tuple(value)
                ot.overwrite(value, dtype=st.dtype)


def compare_structure(src_pages, out_pages) -> list[str]:
    problems = []
    for key, sp in src_pages.items():
        op = out_pages[key]
        attrs = ('is_tiled', 'tilewidth', 'tilelength', 'rowsperstrip',
                 'compression', 'predictor', 'planarconfig', 'photometric',
                 'samplesperpixel', 'bitspersample', 'subfiletype', 'dtype')
        for a in attrs:
            if getattr(sp, a) != getattr(op, a):
                problems.append(f'{key} {a}: {getattr(sp, a)!r} != '
                                f'{getattr(op, a)!r}')
        st = {c: (t.dtype, t.count) for c, t in sp.tags.items()}
        ot = {c: (t.dtype, t.count) for c, t in op.tags.items()}
        if set(st) != set(ot):
            problems.append(f'{key} tag set: source {sorted(st)} output '
                            f'{sorted(ot)}')
        for c in set(st) & set(ot):
            if st[c][0] != ot[c][0]:
                problems.append(f'{key} tag {c} type {st[c][0]} != '
                                f'{ot[c][0]}')
            if (c not in DATA_TAGS | {DESCRIPTION_TAG} and st[c][1] != ot[c][1]):
                problems.append(f'{key} tag {c} count {st[c][1]} != '
                                f'{ot[c][1]}')
            if c not in DATA_TAGS | SIZE_TAGS | {DESCRIPTION_TAG, SUBIFDS_TAG}:
                if sp.tags[c].value != op.tags[c].value:
                    problems.append(f'{key} tag {c} value '
                                    f'{sp.tags[c].value!r} != '
                                    f'{op.tags[c].value!r}')
        if key[0] != 0 or key[1] != 0:
            if sp.tags[DESCRIPTION_TAG].value != op.tags[DESCRIPTION_TAG].value:
                problems.append(f'{key} ImageDescription differs')
    return problems


def check_omexml(xml: bytes, out_pages, w, h, src_xml: bytes,
                 filename: str) -> list[str]:
    problems = []
    ns = {'ome': 'http://www.openmicroscopy.org/Schemas/OME/2016-06'}
    root = ET.fromstring(xml)
    src_root = ET.fromstring(src_xml)
    file_uuid = root.get('UUID')
    top_ifds = [out_pages[(c, 0)] for c in range(NCHANNELS)] + [
        out_pages[('assoc', i)] for i in ASSOCIATED]
    images = root.findall('ome:Image', ns)
    if len(images) != len(src_root.findall('ome:Image', ns)):
        problems.append('Image count differs')
    for img in images:
        px = img.find('ome:Pixels', ns)
        sx, sy = int(px.get('SizeX')), int(px.get('SizeY'))
        planes = {}
        for td in px.findall('ome:TiffData', ns):
            u = td.find('ome:UUID', ns)
            if u is not None and (u.text != file_uuid or u.get('FileName')
                                  != filename):
                problems.append(f'{img.get("ID")}: TiffData UUID/FileName')
            ifd = int(td.get('IFD'))
            planes[int(td.get('FirstC', 0))] = ifd
            page = top_ifds[ifd]
            if page.shape[-2:] != (sy, sx):
                problems.append(f'{img.get("ID")}: TiffData IFD {ifd} is '
                                f'{page.shape}, Pixels {sx}x{sy}')
        sizec = int(px.get('SizeC'))
        spp = top_ifds[min(planes.values())].samplesperpixel
        if sorted(planes) != list(range(sizec // spp)):
            problems.append(f'{img.get("ID")}: TiffData FirstC {sorted(planes)}')
    px0 = images[0].find('ome:Pixels', ns)
    if (int(px0.get('SizeX')), int(px0.get('SizeY'))) != (w, h):
        problems.append('Image 0 SizeX/SizeY')
    return problems


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('source')
    ap.add_argument('output')
    ap.add_argument('--x', type=int, default=2592)
    ap.add_argument('--y', type=int, default=6432)
    ap.add_argument('--width', type=int, default=2528)
    ap.add_argument('--height', type=int, default=2656)
    args = ap.parse_args(argv)
    x, y, w, h = args.x, args.y, args.width, args.height
    for v in (x, y, w, h):
        if v % STEP:
            raise SystemExit(f'crop origin and size must be multiples of {STEP}')
    filename = os.path.basename(args.output)

    with TiffFile(args.source) as src:
        if not (src.is_bigtiff and src.byteorder == '<' and src.is_ome):
            raise SystemExit('source is not a little-endian BigTIFF OME-TIFF')
        sp = load_pages(src)
        l0 = sp[(0, 0)]
        if x + w > l0.imagewidth or y + h > l0.imagelength:
            raise SystemExit('crop outside level 0')
        for c in range(NCHANNELS):
            for k in range(NLEVELS):
                p = sp[(c, k)]
                if (p.imagewidth, p.imagelength) != (l0.imagewidth >> k,
                                                     l0.imagelength >> k):
                    raise SystemExit(f'level {k} is not level 0 / 2**{k}')
        src_xml = raw_tag_bytes(src, l0, DESCRIPTION_TAG)
        xml = edit_omexml(src_xml, x, y, w, h, filename)

        with allow_extratags(), warnings.catch_warnings(), LongCountWriter(
                args.output, bigtiff=True, byteorder='<', ome=False) as tw:
            # A dropped extratag would silently change the tag layout.
            warnings.simplefilter('error', UserWarning)
            for c in range(NCHANNELS):
                for k in range(NLEVELS):
                    p = sp[(c, k)]
                    desc = xml if (c, k) == (0, 0) else raw_tag_bytes(
                        src, p, DESCRIPTION_TAG)
                    data = read_region_tifffile(src, p, y >> k, x >> k,
                                                h >> k, w >> k)
                    kw = write_kwargs(src, p, desc)
                    if k == 0:
                        kw['subifds'] = NLEVELS - 1
                    tw.write(data, **kw)
            for i in ASSOCIATED:
                p = sp[('assoc', i)]
                tw.write(p.asarray(), **write_kwargs(
                    src, p, raw_tag_bytes(src, p, DESCRIPTION_TAG)))

        patch_tags(args.output, sp)

        # ---- verification ----
        problems = []
        with TiffFile(args.output) as out:
            op = load_pages(out)
            problems += compare_structure(sp, op)
            out_xml = raw_tag_bytes(out, op[(0, 0)], DESCRIPTION_TAG)
            if out_xml != xml:
                problems.append('OME-XML in output differs from edited XML')
            problems += check_omexml(out_xml, op, w, h, src_xml, filename)

            ss, os_ = src.series, out.series
            if len(os_) != len(ss):
                problems.append(f'series count {len(os_)} != {len(ss)}')
            s0 = os_[0]
            if s0.axes != ss[0].axes or s0.axes != 'CYX':
                problems.append(f'series 0 axes {s0.axes}')
            if len(s0.levels) != NLEVELS:
                problems.append(f'series 0 levels {len(s0.levels)}')
            for k, lev in enumerate(s0.levels):
                if lev.shape != (NCHANNELS, h >> k, w >> k):
                    problems.append(f'level {k} shape {lev.shape}')
                got = lev.asarray()
                for c in range(NCHANNELS):
                    p = sp[(c, k)]
                    if p.is_tiled:
                        want = read_region_raw_lzw(src, p, y >> k, x >> k,
                                                   h >> k, w >> k)
                    else:
                        want = p.asarray()[y >> k:(y + h) >> k,
                                           x >> k:(x + w) >> k]
                    same = np.array_equal(got[c], want)
                    print(f'level {k} channel {c} {got[c].shape} '
                          f'{"identical" if same else "DIFFERENT"}')
                    if not same:
                        problems.append(f'pixels differ: level {k} ch {c}')
            for i in range(1, len(ss)):
                if (os_[i].name, os_[i].axes, os_[i].shape) != (
                        ss[i].name, ss[i].axes, ss[i].shape):
                    problems.append(f'series {i}: {os_[i].name} {os_[i].axes}'
                                    f' {os_[i].shape}')
                same = np.array_equal(os_[i].asarray(), ss[i].asarray())
                print(f'series {i} {os_[i].name!r} {os_[i].shape} '
                      f'{"identical" if same else "DIFFERENT"}')
                if not same:
                    problems.append(f'associated {ss[i].name} differs')

    if problems:
        print('\n'.join(['FAILED:'] + problems), file=sys.stderr)
        return 1
    sha = hashlib.sha256(open(args.output, 'rb').read()).hexdigest()
    print(f'OK {args.output} {os.path.getsize(args.output)} bytes sha256 {sha}')
    print(f'tifffile {tifffile.__version__} imagecodecs '
          f'{imagecodecs.__version__} numpy {np.__version__}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
