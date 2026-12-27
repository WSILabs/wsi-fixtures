//go:build ignore

// check.go checks the ImageScope Extract Image Region exports made for
// wsireader#172 and writes SHA256SUMS. README.md says how to make them.
//
//	go run check.go [-list exports.tsv] [-roots dir,dir] [-max 3] [-sums path] [dir]
//
// For each export listed in exports.tsv it reads level 0's ImageDescription
// and checks:
//   - the geometry line crops the parent's level 0 to this file's level 0;
//   - the description, when one is expected, is exactly the text typed;
//   - the rest of the line is the parent's description up to its first "|".
//
// Exports marked "-" are only reported, with every byte outside printable
// ASCII shown in hex: they record what ImageScope writes for characters
// whose handling isn't known yet.
//
// It uses only the standard library, so it can live with the fixtures.
package main

import (
	"bufio"
	"crypto/sha256"
	"encoding/binary"
	"errors"
	"flag"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"regexp"
	"strconv"
	"strings"
)

func main() {
	list := flag.String("list", "exports.tsv", "the exports to check")
	roots := flag.String("roots", "", "comma-separated folders holding the source scans (CMU-1.svs, scan_616_.svs)")
	maxMB := flag.Float64("max", 3, "largest file size to accept, in MB")
	sumsPath := flag.String("sums", "", `where to write SHA256SUMS (default: in dir; "-": nowhere)`)
	flag.Parse()
	dir := "."
	if flag.NArg() > 0 {
		dir = flag.Arg(0)
	}
	exports, err := readList(*list)
	if err != nil {
		fatal(err)
	}
	failed := false
	fail := func(format string, a ...any) {
		failed = true
		fmt.Printf("  FAIL: "+format+"\n", a...)
	}
	var sums []string
	for _, e := range exports {
		path := filepath.Join(dir, e.name)
		fmt.Printf("== %s\n", e.name)
		st, err := os.Stat(path)
		if errors.Is(err, os.ErrNotExist) && e.optional {
			fmt.Println("  not made (optional)")
			continue
		}
		if err != nil {
			fail("%v", err)
			continue
		}
		mb := float64(st.Size()) / 1e6
		fmt.Printf("  %.2f MB\n", mb)
		if mb > *maxMB {
			fail("larger than %.1f MB", *maxMB)
		}
		dirs, err := readTIFF(path)
		if err != nil {
			fail("%v", err)
			continue
		}
		for i, d := range dirs {
			fmt.Printf("  dir %d: %dx%d, %.2f MB of image data, %q\n", i, d.w, d.h, float64(d.dataBytes)/1e6, afterSoftware(d.desc))
		}
		l0 := dirs[0]
		p := parse(l0.desc)
		fmt.Printf("  software:    %q\n", p.software)
		fmt.Printf("  geometry:    %q\n", p.geometry)
		fmt.Printf("  description: %q (%d segments)\n", p.description, p.segments)
		fmt.Printf("  source:      %q\n", p.tail)
		fmt.Printf("  properties:  %q\n", p.properties)
		if hex := nonASCII(l0.desc); hex != "" {
			fmt.Printf("  bytes outside printable ASCII: %s\n", hex)
		}

		g, err := parseGeometry(p.geometry)
		if err != nil {
			fail("%v", err)
		} else if g.ow != l0.w || g.oh != l0.h {
			fail("geometry makes %dx%d, but level 0 is %dx%d", g.ow, g.oh, l0.w, l0.h)
		}

		if e.expected != nil {
			if p.description != *e.expected {
				fail("description %q, want %q", p.description, *e.expected)
			}
			if *e.expected == "" && p.segments != 0 {
				fail("an empty description wrote %d segments", p.segments)
			}
		}

		parent := ""
		for _, d := range append([]string{dir}, strings.Split(*roots, ",")...) {
			if d == "" {
				continue
			}
			if _, err := os.Stat(filepath.Join(d, e.parent)); err == nil {
				parent = filepath.Join(d, e.parent)
				break
			}
		}
		if parent == "" {
			fmt.Printf("  (parent %s not found: give its folder with -roots to check the source part)\n", e.parent)
		} else {
			pd, err := readTIFF(parent)
			if err != nil {
				fail("parent: %v", err)
			} else {
				if g.srcW != pd[0].w || g.srcH != pd[0].h {
					fail("geometry's source is %dx%d, but the parent's level 0 is %dx%d", g.srcW, g.srcH, pd[0].w, pd[0].h)
				}
				want := pd[0].desc
				if i := strings.IndexByte(want, '|'); i >= 0 {
					want = want[:i]
				}
				got := p.tail
				if e.lf {
					// The writer rewrites the source's line breaks as "\n".
					got, want = strings.ReplaceAll(got, "\r", ""), strings.ReplaceAll(want, "\r", "")
				}
				if got != want {
					fail("source part %q, want the parent's description up to its first \"|\": %q", p.tail, want)
				}
			}
		}

		sum, err := sha256File(path)
		if err != nil {
			fail("%v", err)
			continue
		}
		sums = append(sums, sum+"  "+e.name)
	}
	if len(sums) > 0 && *sumsPath != "-" {
		out := *sumsPath
		if out == "" {
			out = filepath.Join(dir, "SHA256SUMS")
		}
		if err := os.WriteFile(out, []byte(strings.Join(sums, "\n")+"\n"), 0o644); err != nil {
			fatal(err)
		}
		fmt.Println("wrote", out)
	}
	if failed {
		os.Exit(1)
	}
}

type export struct {
	name, parent string
	expected     *string // nil: report only
	optional     bool    // the file may be missing
	lf           bool    // the writer rewrites the source's line breaks as "\n"
}

// readList reads exports.tsv: file, parent (a source scan or an earlier
// export), and the expected description as a Go string literal, or "-" to
// report only. An optional fourth column holds comma-separated flags:
// "optional" (the file may be missing) and "lf" (the writer rewrites the
// source's line breaks as "\n", as wsitools does).
func readList(path string) ([]export, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var out []export
	s := bufio.NewScanner(f)
	for n := 1; s.Scan(); n++ {
		line := s.Text()
		if strings.TrimSpace(line) == "" || strings.HasPrefix(line, "#") {
			continue
		}
		col := strings.Split(line, "\t")
		if len(col) < 3 {
			return nil, fmt.Errorf("%s:%d: want file, parent and description separated by tabs", path, n)
		}
		e := export{name: col[0], parent: col[1]}
		if col[2] != "-" {
			v, err := strconv.Unquote(col[2])
			if err != nil {
				return nil, fmt.Errorf("%s:%d: description: %v", path, n, err)
			}
			e.expected = &v
		}
		if len(col) > 3 {
			for _, flag := range strings.Split(col[3], ",") {
				switch flag {
				case "optional":
					e.optional = true
				case "lf":
					e.lf = true
				default:
					return nil, fmt.Errorf("%s:%d: unknown flag %q", path, n, flag)
				}
			}
		}
		out = append(out, e)
	}
	return out, s.Err()
}

// parsed is level 0's ImageDescription split as ImageScope writes it:
//
//	software \r\n geometry ;description ;source's description up to its first "|" |properties
//
// The description is every segment before the first one holding a line break,
// which starts the source's description; segments are joined back with ";".
type parsed struct {
	software, geometry, description, tail, properties string
	segments                                          int
}

func parse(d string) parsed {
	var p parsed
	nl := strings.IndexByte(d, '\n')
	if nl < 0 {
		p.geometry = d
		return p
	}
	p.software = strings.TrimSuffix(d[:nl], "\r")
	rest := d[nl+1:]
	if i := strings.IndexByte(rest, '|'); i >= 0 {
		rest, p.properties = rest[:i], rest[i:]
	}
	seg := strings.Split(rest, ";")
	p.geometry = seg[0]
	seg = seg[1:]
	k := 0
	for k < len(seg) && !strings.ContainsAny(seg[k], "\r\n") {
		k++
	}
	p.segments = k
	p.description = strings.Join(seg[:k], ";")
	p.tail = strings.Join(seg[k:], ";")
	return p
}

// geometry is "WxH [x,y wxh] (TWxTH)", then " -> OWxOH" when the region was
// scaled down; ow, oh are the output size.
type geometry struct{ srcW, srcH, x, y, w, h, ow, oh int }

var geometryRE = regexp.MustCompile(`^(\d+)x(\d+) \[(\d+),(\d+) (\d+)x(\d+)\] \((\d+)x(\d+)\)(?: -> (\d+)x(\d+))?`)

func parseGeometry(s string) (geometry, error) {
	m := geometryRE.FindStringSubmatch(s)
	if m == nil {
		return geometry{}, fmt.Errorf("geometry %q isn't \"WxH [x,y wxh] (TWxTH) ...\"", s)
	}
	v := make([]int, 10)
	for i := range v {
		v[i], _ = strconv.Atoi(m[i+1])
	}
	g := geometry{v[0], v[1], v[2], v[3], v[4], v[5], v[4], v[5]}
	if m[9] != "" {
		g.ow, g.oh = v[8], v[9]
	}
	return g, nil
}

// afterSoftware is s after its first line, cut to 60 bytes.
func afterSoftware(s string) string {
	if i := strings.IndexAny(s, "\r\n"); i >= 0 {
		s = s[i:]
		s = strings.TrimLeft(s, "\r\n")
	}
	if len(s) > 60 {
		s = s[:60] + "..."
	}
	return s
}

func nonASCII(s string) string {
	var b strings.Builder
	for i := 0; i < len(s); i++ {
		c := s[i]
		if c == '\r' || c == '\n' || (c >= 0x20 && c < 0x7f) {
			continue
		}
		fmt.Fprintf(&b, "%d:%02X ", i, c)
	}
	return strings.TrimSpace(b.String())
}

func sha256File(path string) (string, error) {
	f, err := os.Open(path)
	if err != nil {
		return "", err
	}
	defer f.Close()
	h := sha256.New()
	if _, err := io.Copy(h, f); err != nil {
		return "", err
	}
	return fmt.Sprintf("%x", h.Sum(nil)), nil
}

// A minimal TIFF/BigTIFF reader: each directory's size, ImageDescription and
// the bytes its tiles or strips take.

type tiffDir struct {
	w, h      int
	desc      string
	dataBytes uint64
}

func readTIFF(path string) ([]tiffDir, error) {
	b, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	if len(b) < 16 {
		return nil, fmt.Errorf("%s: too short for TIFF", path)
	}
	var bo binary.ByteOrder
	switch string(b[:2]) {
	case "II":
		bo = binary.LittleEndian
	case "MM":
		bo = binary.BigEndian
	default:
		return nil, fmt.Errorf("%s: not TIFF", path)
	}
	big := false
	var off uint64
	switch bo.Uint16(b[2:]) {
	case 42:
		off = uint64(bo.Uint32(b[4:]))
	case 43:
		big = true
		off = bo.Uint64(b[8:])
	default:
		return nil, fmt.Errorf("%s: not TIFF", path)
	}
	at := func(o, n uint64) ([]byte, error) {
		if o > uint64(len(b)) || n > uint64(len(b))-o {
			return nil, fmt.Errorf("%s: offset %d+%d past the end", path, o, n)
		}
		return b[o : o+n], nil
	}
	size := map[uint16]uint64{1: 1, 2: 1, 3: 2, 4: 4, 16: 8}
	var dirs []tiffDir
	for off != 0 && len(dirs) < 64 {
		var n, entry, head uint64 = 0, 12, 2
		if big {
			entry, head = 20, 8
		}
		h, err := at(off, head)
		if err != nil {
			return nil, err
		}
		if big {
			n = bo.Uint64(h)
		} else {
			n = uint64(bo.Uint16(h))
		}
		ents, err := at(off+head, n*entry)
		if err != nil {
			return nil, err
		}
		var d tiffDir
		for i := uint64(0); i < n; i++ {
			e := ents[i*entry:]
			tag, typ := bo.Uint16(e), bo.Uint16(e[2:])
			var count uint64
			var val []byte
			if big {
				count, val = bo.Uint64(e[4:]), e[12:20]
			} else {
				count, val = uint64(bo.Uint32(e[4:])), e[8:12]
			}
			sz, ok := size[typ]
			if !ok {
				continue
			}
			if count*sz > uint64(len(val)) {
				var o uint64
				if big {
					o = bo.Uint64(val)
				} else {
					o = uint64(bo.Uint32(val))
				}
				if val, err = at(o, count*sz); err != nil {
					return nil, err
				}
			}
			ints := func() []uint64 {
				out := make([]uint64, count)
				for j := range out {
					switch sz {
					case 2:
						out[j] = uint64(bo.Uint16(val[j*2:]))
					case 4:
						out[j] = uint64(bo.Uint32(val[j*4:]))
					case 8:
						out[j] = bo.Uint64(val[j*8:])
					default:
						out[j] = uint64(val[j])
					}
				}
				return out
			}
			switch tag {
			case 256:
				d.w = int(ints()[0])
			case 257:
				d.h = int(ints()[0])
			case 270:
				d.desc = strings.TrimRight(string(val[:count]), "\x00")
			case 279, 325:
				for _, v := range ints() {
					d.dataBytes += v
				}
			}
		}
		dirs = append(dirs, d)
		width := uint64(4) // the next directory's offset
		if big {
			width = 8
		}
		nb, err := at(off+head+n*entry, width)
		if err != nil {
			return nil, err
		}
		if big {
			off = bo.Uint64(nb)
		} else {
			off = uint64(bo.Uint32(nb))
		}
	}
	if len(dirs) == 0 {
		return nil, fmt.Errorf("%s: no directories", path)
	}
	return dirs, nil
}

func fatal(err error) {
	fmt.Fprintln(os.Stderr, err)
	os.Exit(1)
}
