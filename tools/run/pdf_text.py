# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Extract visible text from a PDF, so a scanner can read it.

WHY THIS EXISTS. `tools/partner_disclosure_scan.py` selects files by suffix and
has no `.pdf` branch, so every PDF in a shareable package went unscanned; the
HTML source of each render was scanned instead. That is close, but it is not
the artifact that leaves the building. A recipient opens the PDF.

Chrome (Skia) writes text as hex-encoded *glyph ids* against subset fonts:
`<F9> Tj` is one glyph, not the byte 0xF9. Recovering characters means reading
each font's `/ToUnicode` CMap and decoding per font, tracking `/Fn Tf`. Skia
emits many tiny subsets -- a single heading routinely spans twenty fonts of two
or three glyphs each -- so partial font resolution loses scattered letters
rather than whole runs, which is exactly the kind of damage that looks like
noise instead of a bug.

Three failure modes worth naming, because all three were observed here and all
three are silent:

* **Stream truncation.** Delimiting streams by searching for `endstream`
  breaks on binary content, and a stream that fails to decompress yields
  garbage instead of an error. Streams are sliced by `/Length`.
* **Font-name collision.** Skia reuses `/F5` on different pages for different
  subsets, so resolving font names globally makes one page decode with
  another's table. Fonts are resolved per page from that page's `/Resources`.
* **Absent space glyphs.** Skia positions glyphs individually, so word spacing
  is not reliably present in the content stream. Match with `normalized()`,
  which removes whitespace from both sides of the comparison.

Not a general PDF parser: no layout, no reading order, no encryption, no
cross-reference or object streams. A disclosure scanner needs the words.
"""

from __future__ import annotations
# Restructure Phase 6: `tools.pdf_text` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.pdf_text"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "pdf_text", _sys.modules[__name__])

import re
import zlib
from pathlib import Path

_OBJ_START = re.compile(rb"(\d+)\s+0\s+obj\b")
_STREAM_START = re.compile(rb"stream\r?\n")
_LENGTH = re.compile(rb"/Length\s+(\d+)(?!\s+0\s+R)")
_LENGTH_REF = re.compile(rb"/Length\s+(\d+)\s+0\s+R")
_PAGE = re.compile(rb"/Type\s*/Page[^s]")
_CONTENTS = re.compile(rb"/Contents\s+(?:(\d+)\s+0\s+R|\[(.*?)\])", re.S)
_REFS = re.compile(rb"(\d+)\s+0\s+R")
_RESOURCES = re.compile(rb"/Resources\s+(?:(\d+)\s+0\s+R|<<)")
_FONT_BLOCK = re.compile(rb"/Font\s*<<(.*?)>>", re.S)
_FONT_ENTRY = re.compile(rb"/([A-Za-z0-9]+)\s+(\d+)\s+0\s+R")
_TOUNICODE = re.compile(rb"/ToUnicode\s+(\d+)\s+0\s+R")
_CODESPACE = re.compile(rb"begincodespacerange(.*?)endcodespacerange", re.S)
_BFCHAR = re.compile(rb"beginbfchar(.*?)endbfchar", re.S)
_BFRANGE = re.compile(rb"beginbfrange(.*?)endbfrange", re.S)
_HEX = re.compile(rb"<([0-9A-Fa-f]*)>")
_ARRAY = re.compile(rb"\[(.*?)\]", re.S)
_TOKENS = re.compile(
    rb"/([A-Za-z0-9]+)\s+[\d.+-]+\s+Tf"      # 1: font select
    rb"|<([0-9A-Fa-f]*)>"                     # 2: hex string
    rb"|\b(ET)\b"                             # 3: end of a text object
)

_MISSING = "�"


class _Font:
    """A ToUnicode table plus the code width it is addressed with."""

    __slots__ = ("table", "width")

    def __init__(self, table: dict[int, str], width: int) -> None:
        self.table = table
        self.width = width

    def decode(self, hexstr: bytes) -> str:
        step = self.width * 2
        return "".join(
            self.table.get(int(hexstr[i : i + step], 16), _MISSING)
            for i in range(0, len(hexstr) - step + 1, step)
        )


class _Doc:
    """Indirect objects of a PDF, sliced by offset and `/Length`."""

    def __init__(self, data: bytes) -> None:
        self.data = data
        self.body: dict[int, bytes] = {}
        self._raw_stream: dict[int, bytes] = {}

        starts = [(m.start(), int(m.group(1))) for m in _OBJ_START.finditer(data)]
        for idx, (pos, num) in enumerate(starts):
            end = starts[idx + 1][0] if idx + 1 < len(starts) else len(data)
            chunk = data[pos:end]
            sm = _STREAM_START.search(chunk)
            self.body[num] = chunk[: sm.start()] if sm else chunk
            if sm:
                self._raw_stream[num] = chunk[sm.end() :]

    def _length(self, num: int) -> int | None:
        head = self.body.get(num, b"")
        direct = _LENGTH.search(head)
        if direct:
            return int(direct.group(1))
        ref = _LENGTH_REF.search(head)
        if ref:
            target = self.body.get(int(ref.group(1)), b"")
            digits = re.search(rb"\bobj\b\s*(\d+)", target)
            if digits:
                return int(digits.group(1))
        return None

    def stream(self, num: int) -> bytes:
        raw = self._raw_stream.get(num)
        if raw is None:
            return b""
        n = self._length(num)
        blob = raw[:n] if n is not None and n <= len(raw) else raw
        for candidate in (blob, blob.rstrip(b"\r\n"), raw):
            try:
                return zlib.decompress(candidate)
            except zlib.error:
                continue
        try:                                   # tolerate a truncated tail
            return zlib.decompressobj().decompress(raw)
        except zlib.error:
            return blob


def _utf16_be(blob: bytes) -> str:
    try:
        return bytes.fromhex(blob.decode("ascii")).decode("utf-16-be", errors="ignore")
    except ValueError:
        return ""


def _code_width(cmap: bytes) -> int:
    """Bytes per glyph code, from the CMap's codespace range.

    Skia mixes single-byte simple fonts with two-byte Identity-H CID fonts in
    one document. Assuming one byte splits every CID in half, which decodes as
    alternating real characters and replacements -- legible enough to look like
    mere noise while losing half the text.
    """
    block = _CODESPACE.search(cmap)
    if block:
        for lo in _HEX.findall(block.group(1)):
            if lo:
                return max(1, len(lo) // 2)
    for blk in _BFCHAR.findall(cmap):
        hexes = _HEX.findall(blk)
        if hexes and hexes[0]:
            return max(1, len(hexes[0]) // 2)
    return 1


def _parse_cmap(cmap: bytes) -> dict[int, str]:
    """Read a ToUnicode CMap into {glyph_code: text}, both bfchar and bfrange."""
    out: dict[int, str] = {}
    for blk in _BFCHAR.findall(cmap):
        hexes = _HEX.findall(blk)
        for src, dst in zip(hexes[0::2], hexes[1::2]):
            out[int(src, 16)] = _utf16_be(dst)
    for blk in _BFRANGE.findall(cmap):
        # Array form `<lo> <hi> [<a> <b> ...]` enumerates destinations, so it
        # cannot be read as flat triples without corrupting every later entry.
        for arr in _ARRAY.finditer(blk):
            pre = _HEX.findall(blk[: arr.start()])
            if len(pre) < 2:
                continue
            lo = int(pre[-2], 16)
            for i, dst in enumerate(_HEX.findall(arr.group(1))):
                out[lo + i] = _utf16_be(dst)
        flat = _HEX.findall(_ARRAY.sub(b"", blk))
        for lo, hi, dst in zip(flat[0::3], flat[1::3], flat[2::3]):
            start, end, base = int(lo, 16), int(hi, 16), int(dst, 16)
            for i in range(min(end - start, 0xFFFF) + 1):
                out[start + i] = chr(base + i)
    return out


def _cmap_for(ref: int, doc: _Doc, cache: dict[int, _Font]) -> _Font:
    if ref not in cache:
        tu = _TOUNICODE.search(doc.body.get(ref, b""))
        if tu:
            cmap = doc.stream(int(tu.group(1)))
            cache[ref] = _Font(_parse_cmap(cmap), _code_width(cmap))
        else:
            cache[ref] = _Font({}, 1)
    return cache[ref]


def _page_fonts(page: bytes, doc: _Doc, cache: dict[int, _Font]) -> dict[str, _Font]:
    res = _RESOURCES.search(page)
    if not res:
        return {}
    scope = doc.body.get(int(res.group(1)), b"") if res.group(1) else page[res.end() - 2 :]
    blk = _FONT_BLOCK.search(scope)
    if not blk:
        return {}
    return {
        name.decode(): _cmap_for(int(ref), doc, cache)
        for name, ref in _FONT_ENTRY.findall(blk.group(1))
    }


def _decode(content: bytes, fonts: dict[str, _Font]) -> str:
    parts: list[str] = []
    current = _Font({}, 1)
    for m in _TOKENS.finditer(content):
        font, hexstr, end = m.group(1), m.group(2), m.group(3)
        if font is not None:
            current = fonts.get(font.decode(), _Font({}, 1))
        elif end is not None:
            parts.append(" ")
        elif hexstr:
            parts.append(current.decode(hexstr))
    return "".join(parts)


def extract(path: str | Path) -> str:
    """Return the visible text of `path` as one whitespace-normalized string.

    Glyph codes with no ToUnicode entry become U+FFFD rather than vanishing, so
    a caller can distinguish "decoded cleanly" from "characters were lost".
    """
    doc = _Doc(Path(path).read_bytes())
    cache: dict[int, _Font] = {}
    out: list[str] = []
    for num, body in doc.body.items():
        if not _PAGE.search(body):
            continue
        fonts = _page_fonts(body, doc, cache)
        cm = _CONTENTS.search(body)
        if not cm:
            continue
        refs = [cm.group(1)] if cm.group(1) else _REFS.findall(cm.group(2) or b"")
        for ref in refs:
            out.append(_decode(doc.stream(int(ref)), fonts))
        out.append(" ")
    return re.sub(r"[ \t]+", " ", "".join(out)).strip()


def normalized(path: str | Path) -> str:
    """Extracted text with all whitespace removed, for phrase matching.

    Skia positions glyphs individually and does not reliably emit space glyphs,
    so a phrase that is visibly present can be absent from the spaced text.
    Matching a whitespace-stripped needle against this makes spacing irrelevant.
    """
    return re.sub(r"\s+", "", extract(path))


def undecoded_fraction(path: str | Path) -> float:
    """Share of extracted characters that had no ToUnicode mapping."""
    text = extract(path)
    return text.count(_MISSING) / len(text) if text else 1.0


def looks_extractable(path: str | Path) -> bool:
    """Whether extraction yielded text a scanner can be trusted on.

    A PDF whose text is outlined or image-only yields nothing, and a scanner
    reporting CLEAN on nothing is worse than one saying it could not read the
    file. Heavy undecoded content is treated the same way: callers should read
    False as "cannot vouch for this artifact".
    """
    return len(extract(path)) > 200 and undecoded_fraction(path) < 0.01


__all__ = ["extract", "normalized", "undecoded_fraction", "looks_extractable"]
