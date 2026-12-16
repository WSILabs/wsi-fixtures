#!/usr/bin/env python3
"""Build fixtures/ome-tiff/XT375_crop.ome.tif from XT375.ome.tif.

The source is `XT375.ome.tif` from Zenodo record 19355873
(https://doi.org/10.5281/zenodo.19355873, CC BY 4.0): a 22-channel, 16-bit
multiplex immunofluorescence pyramid of a porcine kidney xenograft biopsy
(RareCyte Orion), written by palom 2025.7.1. This script cuts the same
rectangle from every pyramid level and keeps the source's file structure:

- BigTIFF, little-endian. One top-level IFD per channel (22), each with 3
  SubIFDs (levels 1-3). No associated images.
- Channel planes: 1 sample, MINISBLACK, uint16, Deflate (8), no predictor,
  1024x1024 tiles at every level. The crop's sizes are not multiples of 1024,
  so every level has partial edge tiles.
- IFD order as in the source: the 22 level-0 IFDs first, then the 22 level-1
  SubIFDs, and so on (one multi-page tifffile write per level, as palom
  writes them).
- Every tag the source has, with the source's tag types and values: Software
  only on channel 0 of each level, the OME-XML only on IFD 0,
  NewSubfileType only on the SubIFDs, resolution rationals as stored, and
  TileByteCounts as LONG on levels 0-2 and LONG8 on level 3 (tifffile would
  pick LONG8 for the crop's single-tile levels 1 and 2). Only sizes and data
  offsets change.
- The OME-XML is the source's, byte for byte, except: Image 0 SizeX/SizeY and
  the root UUID (a new UUID derived from the source's UUID and the crop
  rectangle, so the output is reproducible). It has no TiffData UUID/FileName
  and no per-level size annotation; the single <TiffData IFD="0"
  PlaneCount="22"/> is kept.
- Tiles are re-encoded with Deflate level 6 (imagecodecs/libdeflate,
  tifffile's default), which reproduces the source's own tile bytes when it
  re-encodes a source tile.

The crop's origin and size must be multiples of 8, so level k (= level 0 /
2**k) crops on whole pixels down to level 3.

After writing, the script verifies the result against the source: every
channel and level pixel-identical, read two ways (tifffile's series levels,
and the crop's tiles inflated with Python's zlib) and compared with the
source's tiles inflated with Python's zlib, independently of the tifffile/
imagecodecs path used to build the crop; the tag layout of every IFD equal to
the source's; the IFD order the source's; and the OME-XML series read back as
the source's (one series, CYX, 4 levels).

Usage:
    python make_xt375_crop.py SOURCE.ome.tif OUTPUT.ome.tif \
        [--x 2200 --y 3120 --width 1200 --height 1304]

Requires numpy, tifffile and imagecodecs (built with tifffile 2026.12.12,
imagecodecs 2026.11.11, numpy 2.5.5 on Python 3.14). Reads only the source
tiles the crop needs and holds one channel's crop at a time; never loads a
whole level-0 plane.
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
import zlib

import imagecodecs
import numpy as np
import tifffile
from tifffile import TiffFile, TiffPage, TiffWriter

NCHANNELS = 22
NLEVELS = 4  # level 0 + 3 SubIFDs
STEP = 1 << (NLEVELS - 1)  # 8: crop must sit on whole pixels at level 3
TILE = 1024
DEFLATE_LEVEL = 6

# Tags that hold image data locations or sizes; everything else is copied.
DATA_TAGS = {324, 325}
SIZE_TAGS = {256, 257}
SUBIFDS_TAG = 330
DESCRIPTION_TAG = 270
SOFTWARE_TAG = 305
# TIFF data type of TileByteCounts -> tifffile struct format.
BYTECOUNT_FORMAT = {3: 'H', 4: 'I', 16: 'Q'}


def load_pages(tf: TiffFile) -> dict:
    """Return {(channel, level): TiffPage}."""
    tf.pages.useframes = False
    fh = tf.filehandle
    pages = {}
    if len(tf.pages) != NCHANNELS:
        raise SystemExit(f'expected {NCHANNELS} top IFDs, got {len(tf.pages)}')
    for c in range(NCHANNELS):
        fh.seek(tf.pages[c].offset)
        top = TiffPage(tf, index=c)
        pages[(c, 0)] = top
        if len(top.subifds or ()) != NLEVELS - 1:
            raise SystemExit(f'IFD {c}: expected {NLEVELS - 1} SubIFDs')
        for k, off in enumerate(top.subifds, start=1):
            fh.seek(off)
            pages[(c, k)] = TiffPage(tf, index=(c, k - 1))
    return pages


def raw_tag_bytes(tf: TiffFile, page: TiffPage, code: int) -> bytes:
    """Return the tag's stored bytes (ASCII tags without the final NUL)."""
    tag = page.tags[code]
    tf.filehandle.seek(tag.valueoffset)
    data = tf.filehandle.read(tag.count)
    return data[:-1] if data.endswith(b'\x00') else data


def decode_tifffile(page, data, idx):
    tile, _, shape = page.decode(data, idx)
    return tile.reshape(shape)[0, :, :, 0]


def decode_zlib(page, data, idx):
    """Independent decoder for verification: Python's zlib, no tifffile."""
    assert page.compression == 8 and page.predictor == 1
    assert page.samplesperpixel == 1 and page.bitspersample == 16
    raw = zlib.decompress(data)
    tl, tw = page.tilelength, page.tilewidth
    return np.frombuffer(raw, '<u2')[:tl * tw].reshape(tl, tw)


def read_region(tf, page, y0, x0, h, w, decode) -> np.ndarray:
    """Read [y0:y0+h, x0:x0+w] of a tiled page, decoding only needed tiles."""
    tl, tw = page.tilelength, page.tilewidth
    ntx = math.ceil(page.imagewidth / tw)
    out = np.empty((h, w), dtype=np.uint16)
    fh = tf.filehandle
    for ty in range(y0 // tl, (y0 + h - 1) // tl + 1):
        for tx in range(x0 // tw, (x0 + w - 1) // tw + 1):
            idx = ty * ntx + tx
            fh.seek(page.dataoffsets[idx])
            tile = decode(page, fh.read(page.databytecounts[idx]), idx)
            copy_tile(out, tile, ty * tl, tx * tw, y0, x0)
    return out


def copy_tile(out, tile, ty0, tx0, y0, x0):
    h, w = out.shape
    sy0, sx0 = max(y0, ty0), max(x0, tx0)
    sy1 = min(y0 + h, ty0 + tile.shape[0])
    sx1 = min(x0 + w, tx0 + tile.shape[1])
    out[sy0 - y0:sy1 - y0, sx0 - x0:sx1 - x0] = tile[sy0 - ty0:sy1 - ty0,
                                                      sx0 - tx0:sx1 - tx0]


def level_tiles(src, sp, k, x, y, w, h):
    """Yield the crop's tiles at level k, channel by channel, row-major.

    Edge tiles are zero-padded to the full tile, as tifffile pads them when
    it tiles an array (and as palom's tifffile padded the source's).
    """
    for c in range(NCHANNELS):
        region = read_region(src, sp[(c, k)], y >> k, x >> k, h >> k, w >> k,
                             decode_tifffile)
        for ty in range(0, region.shape[0], TILE):
            for tx in range(0, region.shape[1], TILE):
                piece = region[ty:ty + TILE, tx:tx + TILE]
                tile = np.zeros((TILE, TILE), np.uint16)
                tile[:piece.shape[0], :piece.shape[1]] = piece
                yield tile
        del region


def crop_uuid(source_uuid: str, x, y, w, h) -> str:
    name = (f'wsi-fixtures:XT375_crop.ome.tif:{source_uuid}:'
            f'x={x},y={y},w={w},h={h}')
    return f'urn:uuid:{uuid.uuid5(uuid.NAMESPACE_URL, name)}'


def sub1(pattern, repl, data, count=1):
    new, n = re.subn(pattern, repl, data, flags=re.DOTALL)
    if n != count:
        raise SystemExit(f'OME-XML edit {pattern!r}: {n} matches, '
                         f'expected {count}')
    return new


def edit_omexml(xml: bytes, x, y, w, h, src_w, src_h) -> bytes:
    """Change only what the crop changes; keep every other byte."""
    # Image 0 Pixels SizeX/SizeY (only the Pixels:0 start tag).
    m = re.search(rb'<Pixels [^>]*ID="Pixels:0"[^>]*>', xml)
    if not m:
        raise SystemExit('OME-XML: no Pixels:0')
    tag = m.group(0)
    tag = sub1(rb'SizeX="%d"' % src_w, b'SizeX="%d"' % w, tag)
    tag = sub1(rb'SizeY="%d"' % src_h, b'SizeY="%d"' % h, tag)
    xml = xml[:m.start()] + tag + xml[m.end():]

    # The source has no per-level size annotation and no TiffData
    # UUID/FileName; refuse rather than leave a stale one.
    for stale in (rb'PyramidResolution', rb'<UUID', rb'FileName='):
        if re.search(stale, xml):
            raise SystemExit(f'OME-XML: unexpected {stale!r}; extend the edit')

    # File identity: the root UUID names the source file.
    src = re.search(rb'<OME [^>]*UUID="(urn:uuid:[0-9a-f-]+)"', xml)
    if not src:
        raise SystemExit('OME-XML: no root UUID')
    old_uuid = src.group(1)
    new_uuid = crop_uuid(old_uuid.decode(), x, y, w, h).encode()
    xml = sub1(rb'UUID="' + re.escape(old_uuid) + rb'"',
               b'UUID="' + new_uuid + b'"', xml)
    return xml


def write_kwargs(tf, sp, k, description) -> dict:
    """tifffile.write options reproducing level k's tags (all channels)."""
    p = sp[(0, k)]
    if p.compression != 8 or p.predictor != 1 or not p.is_tiled:
        raise SystemExit(f'unexpected compression/predictor/layout at {k}')
    if (p.tilelength, p.tilewidth) != (TILE, TILE):
        raise SystemExit(f'level {k}: tile {p.tilelength}x{p.tilewidth}')
    # Every channel at a level has channel 0's tags, less the write-once
    # Software and ImageDescription (tifffile writes those on the first page
    # of a multi-page write only, as the source has them).
    sig0 = tag_signature(p, skip={DESCRIPTION_TAG, SOFTWARE_TAG})
    for c in range(1, NCHANNELS):
        pc = sp[(c, k)]
        if DESCRIPTION_TAG in pc.tags or SOFTWARE_TAG in pc.tags:
            raise SystemExit(f'channel {c} level {k}: write-once tag')
        if tag_signature(pc, skip=set()) != sig0:
            raise SystemExit(f'channel {c} level {k}: tags differ from ch 0')
    kw = dict(
        compression=8,
        compressionargs={'level': DEFLATE_LEVEL},
        photometric=p.photometric,
        tile=(TILE, TILE),
        resolution=(p.tags[282].value, p.tags[283].value),
        resolutionunit=p.tags[296].value,
        software=(raw_tag_bytes(tf, p, SOFTWARE_TAG)
                  if SOFTWARE_TAG in p.tags else False),
        description=description,
        metadata=None,
    )
    if k == 0:
        kw['subifds'] = NLEVELS - 1
    if 254 in p.tags:
        kw['subfiletype'] = p.tags[254].value
    return kw


def tag_signature(page, skip):
    return {c: (t.dtype, t.count if c not in DATA_TAGS else None,
                t.value if c not in DATA_TAGS | SIZE_TAGS | {SUBIFDS_TAG}
                else None)
            for c, t in page.tags.items() if c not in skip}


class SourceCountWriter(TiffWriter):
    """TiffWriter that stores TileByteCounts with the source level's type.

    tifffile picks the type from the uncompressed tile size and the tile
    count (LONG8 for a single tile); the source's levels 0-2 have several
    tiles and store LONG, level 3 one tile and LONG8. The crop's levels 1
    and 2 are a single tile each, so tifffile alone would store LONG8 there.
    """

    bytecountformat = None

    def _bytecount_format(self, bytecounts, compression, /):
        if self.bytecountformat is None:
            raise SystemExit('bytecount format not set')
        return self.bytecountformat


def patch_tags(out_path, src_pages):
    """Make every output tag's type (and static value) equal the source's.

    Covers what tifffile cannot be told: resolution rationals as stored
    (tifffile reduces fractions; level 3's 4294967295/2233383 has a common
    factor 3). All are rewritten in place; none changes size.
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
        attrs = ('is_tiled', 'tilewidth', 'tilelength', 'compression',
                 'predictor', 'planarconfig', 'photometric',
                 'samplesperpixel', 'bitspersample', 'sampleformat',
                 'subfiletype', 'dtype')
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
            if c not in DATA_TAGS | {DESCRIPTION_TAG} and st[c][1] != ot[c][1]:
                problems.append(f'{key} tag {c} count {st[c][1]} != '
                                f'{ot[c][1]}')
            if c not in DATA_TAGS | SIZE_TAGS | {DESCRIPTION_TAG, SUBIFDS_TAG}:
                if sp.tags[c].value != op.tags[c].value:
                    problems.append(f'{key} tag {c} value '
                                    f'{sp.tags[c].value!r} != '
                                    f'{op.tags[c].value!r}')
    return problems


def ifd_order(pages) -> list:
    """Page keys sorted by IFD offset (the order the IFDs sit in the file)."""
    return [key for key, _ in sorted(pages.items(), key=lambda kv: kv[1].offset)]


def check_omexml(xml: bytes, src_xml: bytes, w, h, src_w, src_h) -> list[str]:
    problems = []
    ns = {'ome': 'http://www.openmicroscopy.org/Schemas/OME/2016-06'}
    root = ET.fromstring(xml)
    images = root.findall('ome:Image', ns)
    if len(images) != 1:
        problems.append(f'{len(images)} Images')
    px = images[0].find('ome:Pixels', ns)
    if (int(px.get('SizeX')), int(px.get('SizeY'))) != (w, h):
        problems.append('Image 0 SizeX/SizeY')
    if (px.get('SizeC'), px.get('SizeZ'), px.get('SizeT'), px.get('Type'),
            px.get('DimensionOrder')) != (str(NCHANNELS), '1', '1', 'uint16',
                                          'XYCZT'):
        problems.append('Pixels SizeC/SizeZ/SizeT/Type/DimensionOrder')
    tds = px.findall('ome:TiffData', ns)
    if [(td.get('IFD'), td.get('PlaneCount'), len(td)) for td in tds] != [
            ('0', str(NCHANNELS), 0)]:
        problems.append('TiffData mapping changed')
    # Undo the three edits: the rest must be the source's bytes.
    m = re.search(rb'<OME [^>]*UUID="(urn:uuid:[0-9a-f-]+)"', src_xml)
    restored = xml.replace(
        b'UUID="' + root.get('UUID').encode() + b'"',
        b'UUID="' + m.group(1) + b'"', 1)
    restored = restored.replace(b'SizeX="%d"' % w, b'SizeX="%d"' % src_w, 1)
    restored = restored.replace(b'SizeY="%d"' % h, b'SizeY="%d"' % src_h, 1)
    if restored != src_xml:
        problems.append('OME-XML differs from the source beyond the edits')
    return problems


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('source')
    ap.add_argument('output')
    ap.add_argument('--x', type=int, default=2200)
    ap.add_argument('--y', type=int, default=3120)
    ap.add_argument('--width', type=int, default=1200)
    ap.add_argument('--height', type=int, default=1304)
    args = ap.parse_args(argv)
    x, y, w, h = args.x, args.y, args.width, args.height
    for v in (x, y, w, h):
        if v % STEP:
            raise SystemExit(f'crop origin and size must be multiples of {STEP}')

    with TiffFile(args.source) as src:
        if not (src.is_bigtiff and src.byteorder == '<' and src.is_ome):
            raise SystemExit('source is not a little-endian BigTIFF OME-TIFF')
        sp = load_pages(src)
        l0 = sp[(0, 0)]
        src_w, src_h = l0.imagewidth, l0.imagelength
        if x + w > src_w or y + h > src_h:
            raise SystemExit('crop outside level 0')
        for c in range(NCHANNELS):
            for k in range(NLEVELS):
                p = sp[(c, k)]
                # palom halves with ceil: 4779 -> 2390 -> 1195 -> 598.
                want = (-(-src_w // (1 << k)), -(-src_h // (1 << k)))
                if (p.imagewidth, p.imagelength) != want:
                    raise SystemExit(f'level {k} is not level 0 / 2**{k}')
                if p.dtype != np.uint16:
                    raise SystemExit(f'channel {c} level {k}: {p.dtype}')
        src_xml = raw_tag_bytes(src, l0, DESCRIPTION_TAG)
        xml = edit_omexml(src_xml, x, y, w, h, src_w, src_h)

        with warnings.catch_warnings(), SourceCountWriter(
                args.output, bigtiff=True, byteorder='<', ome=False) as tw:
            # Any tifffile warning (a dropped tag, a guessed option) fails.
            warnings.simplefilter('error', UserWarning)
            for k in range(NLEVELS):
                tw.bytecountformat = BYTECOUNT_FORMAT[sp[(0, k)].tags[325].dtype]
                tw.write(level_tiles(src, sp, k, x, y, w, h),
                         shape=(NCHANNELS, h >> k, w >> k), dtype=np.uint16,
                         **write_kwargs(src, sp, k, xml if k == 0 else None))

        patch_tags(args.output, sp)

        # ---- verification ----
        problems = []
        with TiffFile(args.output) as out:
            if not (out.is_bigtiff and out.byteorder == '<' and out.is_ome):
                problems.append('output is not a little-endian BigTIFF OME')
            op = load_pages(out)
            problems += compare_structure(sp, op)
            if ifd_order(op) != ifd_order(sp):
                problems.append('IFD order differs from the source')
            for key, page in op.items():
                has = DESCRIPTION_TAG in page.tags
                if has != (key == (0, 0)):
                    problems.append(f'{key}: ImageDescription presence')
            out_xml = raw_tag_bytes(out, op[(0, 0)], DESCRIPTION_TAG)
            if out_xml != xml:
                problems.append('OME-XML in output differs from edited XML')
            problems += check_omexml(out_xml, src_xml, w, h, src_w, src_h)

            ss, os_ = src.series, out.series
            if len(os_) != len(ss) or len(os_) != 1:
                problems.append(f'series count {len(os_)} != {len(ss)}')
            s0 = os_[0]
            if s0.axes != ss[0].axes or s0.axes != 'CYX':
                problems.append(f'series 0 axes {s0.axes}')
            if len(s0.levels) != NLEVELS:
                problems.append(f'series 0 levels {len(s0.levels)}')
            for k, lev in enumerate(s0.levels):
                lh, lw = h >> k, w >> k
                if lev.shape != (NCHANNELS, lh, lw):
                    problems.append(f'level {k} shape {lev.shape}')
                for c in range(NCHANNELS):
                    want = read_region(src, sp[(c, k)], y >> k, x >> k, lh,
                                       lw, decode_zlib)
                    got = lev.pages[c].asarray()
                    raw = read_region(out, op[(c, k)], 0, 0, lh, lw,
                                      decode_zlib)
                    same = (np.array_equal(got, want)
                            and np.array_equal(raw, want))
                    print(f'level {k} channel {c:2d} {got.shape} '
                          f'{"identical" if same else "DIFFERENT"}')
                    if not same:
                        problems.append(f'pixels differ: level {k} ch {c}')

    if problems:
        print('\n'.join(['FAILED:'] + problems), file=sys.stderr)
        return 1
    with open(args.output, 'rb') as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    print(f'OK {args.output} {os.path.getsize(args.output)} bytes sha256 {sha}')
    print(f'tifffile {tifffile.__version__} imagecodecs '
          f'{imagecodecs.__version__} numpy {np.__version__}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
