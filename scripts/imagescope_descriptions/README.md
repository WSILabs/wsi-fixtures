# SVS description fixtures (WSILabs/wsireader#172)

Small Aperio ImageScope exports whose Description box was filled in, and
wsitools crops and downsamples that write the same form, in `fixtures/svs/`. Aperio
ImageScope's Extract Image Region writes the description as a `;` segment in
level 0's ImageDescription, after the crop geometry. Each export puts the
source's description, up to its first `|`, after its own description, so a
crop of a crop carries a chain. These files pin that format, and what
ImageScope does with `;`, `|` and characters outside ASCII. wsireader's
reader for it is described in its `docs/formats/svs.md`.

ImageScope has no command line for Extract Image Region, so the ImageScope
files were made by hand, with Aperio ImageScope 12.4.7 (Aperio Image Library
v12.4.7) on 2026-12-27. `check.go` checks them.

## Sources

- **`CMU-1.svs`** (openslide-testdata, CC0) for the chain and the character
  tests. Its description is what most ImageScope exports start from: an
  Aperio scanner's software line, then its geometry line with the
  `|key = value` pairs on it:

  ```
  Aperio Image Library v10.0.51\r\n46920x33014 [0,100 46000x32914] (256x256) JPEG/RGB Q=30|AppMag = 20|...
  ```

  `CMU-1-Small-Region.svs`, already in the corpus, is an ImageScope 11.2.1
  export of the same slide with no description. Exports of a CC0 slide can
  be CC0 too, and its label and overview are public already.
- **`scan_616_.svs`** (a Grundium Ocus scan) for one export. Its description
  has no geometry line, and its line break comes just before the first `|`:

  ```
  Aperio Image, Grundium Ocus\r\n|MPP =0.250552|AppMag=40
  ```

  Its label reads "C05 人骨髓横切 Human Bone marrow, c.s.", from a commercial
  teaching slide.

The other common form, an older Aperio library writing a bare `\n`
(`Aperio Image Library v8.0.19\n...`), is in the corpus already: the four
`590_crop_*_imagescope` files.

## The files

| File | Source | Level 0 | Description typed |
|---|---|---|---|
| `cmu1_description_1_imagescope.svs` | `CMU-1.svs` | 2000 × 2000 | `first export` |
| `cmu1_description_2_imagescope.svs` | file 1 | 1610 × 1490 | `second export; with a semicolon` |
| `cmu1_description_3_imagescope.svs` | file 2 | 1270 × 1142 | `third export` |
| `cmu1_description_empty_imagescope.svs` | `CMU-1.svs` | 1000 × 1000 | (none) |
| `cmu1_description_chars_imagescope.svs` | `CMU-1.svs` | 1000 × 1000 | `  café µm 5°C 日本  ` |
| `cmu1_description_pipe_imagescope.svs` | `CMU-1.svs` | 1000 × 1000 | `before the pipe` + `\|` + `Injected = yes` |
| `616_description_imagescope.svs` | `scan_616_.svs` | 100 × 1000 | `from a Grundium scan` |
| `cmu1_description_wsitools.svs` | `CMU-1.svs` | 2000 × 2000 | `wsitools export; with a semicolon` (wsitools) |
| `cmu1_description_1_then_wsitools.svs` | file 1 | 1610 × 1490 | `wsitools second export` (wsitools) |
| `cmu1_description_wsitools220.svs` | `CMU-1.svs` | 2000 × 2000 | `wsitools export; with a semicolon` (wsitools 0.49.0) |
| `cmu1_description_1_then_wsitools220.svs` | file 1 | 1610 × 1490 | `wsitools second export` (wsitools 0.49.0) |
| `cmu1_crop_wsitools220.svs` | `CMU-1.svs` | 2000 × 2000 | (none: no `--description`; wsitools 0.49.0) |
| `cmu1_crop_downsample_wsitools220.svs` | the crop above | 1000 × 1000 | (none; a 2× downsample, wsitools 0.49.0) |
| `cmu1_crop_downsample_description_wsitools220.svs` | the crop above | 1000 × 1000 | `downsampled 2x` (a 2× downsample, wsitools 0.49.0) |

The two `*_wsitools.svs` files were made by wsitools 0.48.0 on 2026-12-27:

```sh
wsitools crop --rect 42673,5576,2000,2000 --description "wsitools export; with a semicolon" CMU-1.svs ...
wsitools crop --rect 300,300,1610,1490 --description "wsitools second export" cmu1_description_1_imagescope.svs ...
```

They use the same regions as files 1 and 2, write their own version on the
software line (`Aperio Image Library v0.48.0`), JPEG quality 85, and rewrite
the copied source's line breaks as a bare `\n`.

The five `*_wsitools220.svs` files were made by the released wsitools 0.49.0
(its windows-amd64 binary, checked against the release's SHA256SUMS) on
2026-12-28. They are in the form WSILabs/wsitools#220 writes: the software line
is `Aperio Image, wsitools/0.49.0`, and a downsample records its geometry with
`-> 1000x1000` and chains the crop it was made from:

```sh
wsitools crop --rect 42673,5576,2000,2000 -o cmu1_crop_wsitools220.svs CMU-1.svs
wsitools crop --rect 42673,5576,2000,2000 --description "wsitools export; with a semicolon" -o cmu1_description_wsitools220.svs CMU-1.svs
wsitools crop --rect 300,300,1610,1490 --description "wsitools second export" -o cmu1_description_1_then_wsitools220.svs cmu1_description_1_imagescope.svs
wsitools downsample -o cmu1_crop_downsample_wsitools220.svs cmu1_crop_wsitools220.svs
wsitools downsample --description "downsampled 2x" -o cmu1_crop_downsample_description_wsitools220.svs cmu1_crop_wsitools220.svs
```

Their tiles are byte-identical to the same commands run with a wsitools build
of the day before, which differed only in its version string.

## Licenses

- **`616_description_imagescope.svs`:** CC BY 4.0, original work of Toby C.
  Cornish / WSILabs, as the other contributed slides (see its `.LICENSE`).
- **The other eight:** CC0, as CMU-1.svs, which openslide-testdata publishes
  under CC0.

## What they show

- **Chain (files 1–3).** File 3's level 0 reads, newest export first:

  ```
  Aperio Image Library v12.4.7 \r\n
  1610x1490 [100,100 1270x1142] (256x256) JPEG/RGB Q=70;third export;
  Aperio Image Library v12.4.7 \r\n2000x2000 [300,300 1610x1490] (256x256) JPEG/RGB Q=70;second export; with a semicolon;
  Aperio Image Library v12.4.7 \r\n46000x32914 [42673,5576 2000x2000] (256x256) JPEG/RGB Q=70;first export;
  Aperio Image Library v10.0.51\r\n46920x33014 [0,100 46000x32914] (256x256) JPEG/RGB Q=30|AppMag = 20|...
  ```

  (Line breaks added here at each export; the file has them only where
  `\r\n` is shown.) A description ends at the first segment that holds a
  line break, which starts the source's description.
- **`;` in a description (file 2)** is written as is. The description becomes
  two segments, and joining them with `;` gives the text typed.
- **Empty box (file 4):** no segment.
- **Characters outside ASCII (file 5)** are written in Windows-1252, not
  UTF-8: `é` is `E9`, `µ` is `B5`, `°` is `B0`. The description came out as
  `" café µm 5°C ?? "`: one space at each end of the two typed, so ImageScope
  doesn't trim. Copying the text may have dropped the other space.
- **`日本` was lost in the dialog, not the file.** Pasted into the
  Description box, it already showed as `??` (screenshot, 2026-12-27). The
  box holds text in the Windows code page, which on this English-language
  Windows is Windows-1252, so anything outside it is gone before the export.
  On Windows set to another code page (Japanese uses 932), ImageScope would
  presumably write that code page's bytes instead. There's no sample of that.
- **`|` (file 6):** ImageScope treats the box as `description|properties`.
  `before the pipe` is the description. `Injected = yes` joins the property
  list after the source's own properties, before the keys ImageScope adds
  (`OriginalWidth`, `OriginalHeight`) and `ICC Profile`, which stays last.
  SVS readers report it as a property: wsireader gives
  `aperio.Injected = yes`.
- **Line breaks can't be typed.** In the Description box, Enter presses
  Export and Ctrl+Enter does nothing, so no ImageScope description holds a
  line break.
- **A Grundium source (file 7):** the description is followed by
  `Aperio Image, Grundium Ocus\r\n`, then the properties.

## Checking

From the repository root, with the fixtures in place:

```sh
go run scripts/imagescope_descriptions/check.go -list scripts/imagescope_descriptions/exports.tsv \
  -roots path/to/CMU-1/folder,path/to/scan_616/folder -sums - fixtures/svs
```

It reads `exports.tsv`, prints each file's directories and the parts of
level 0's ImageDescription, and checks:

- the geometry crops the parent's level 0 to this file's level 0;
- the description is the text typed (every file but the characters one,
  which is only reported, with each byte outside printable ASCII in hex);
- the rest of the line is the parent's description up to its first `|`
  (ignoring `\r` for the files flagged `lf`, the wsitools ones);
- each file is at most 3 MB.

The source scans aren't in the corpus: without `-roots`, the first exports'
source parts are skipped. `-sums path` writes each file's SHA-256 (they are
also in `manifest.json`); `-sums -` writes nothing. It uses only Go's
standard library.

## Making them again

In ImageScope, open the source and choose **Extract Image Region**. The
dialog takes the region as typed numbers, so the files can be made again
exactly. Every file used the same settings:

- SVS, JPEG, Quality 70, Tile Size 256;
- size 100 % (output size = region size);
- ICC Profile: Embed;
- Thumbnail, Label and Macro checked.

| File | Source | Left | Top | Width | Height |
|---|---|---|---|---|---|
| `cmu1_description_1_imagescope.svs` | `CMU-1.svs` | 42673 | 5576 | 2000 | 2000 |
| `cmu1_description_2_imagescope.svs` | file 1 | 300 | 300 | 1610 | 1490 |
| `cmu1_description_3_imagescope.svs` | file 2 | 100 | 100 | 1270 | 1142 |
| `cmu1_description_empty_imagescope.svs` | `CMU-1.svs` | 42492 | 4979 | 1000 | 1000 |
| `cmu1_description_chars_imagescope.svs` | `CMU-1.svs` | 43001 | 5036 | 1000 | 1000 |
| `cmu1_description_pipe_imagescope.svs` | `CMU-1.svs` | 42945 | 5262 | 1000 | 1000 |
| `616_description_imagescope.svs` | `scan_616_.svs` | 30229 | 16384 | 100 | 1000 |

Type the description from the table under "The files", set **Output
File...** to the file's name, and press **Extract**. For files 2 and 3, open
the previous export first. Unchecking Label and Macro would make each file
about 0.5 MB smaller (0.9 MB for the scan_616 one), but these files keep
ImageScope's defaults.

## Size

The fourteen files total 21.0 MB. Most of an ImageScope export isn't the region:

- **CMU-1 exports, 0.8–2.2 MB each:** the label (0.37 MB), the overview
  (0.09 MB), and the thumbnail (up to 0.3 MB), which ImageScope 12.4.7
  writes twice.
- **The scan_616 export, 1.1 MB:** its label alone is 0.93 MB.
