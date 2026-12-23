#!/usr/bin/env python3
"""S3.6, row R7 (b): an INDEPENDENT parser of the COLLECTION section (kind 16) of a SESA container and of what the section promises about the text.

Written from the layout registered in PROGRESS-S3.md (S3.6 pre-registered rows, design item (2) and (3)) and from ADR-003 section 3 (the header page and the section table) and ADR-005 section 7.2 (the DOCMAP payload) and nothing
else: it shares no line, no name and no data structure with the C# reader (SuffixTree.Esa.External), uses no table of the product (the CRC-32C is the table of the definition, built here) and reads the packed TEXT itself.
Python 3 standard library only.

  collection_section.py CONTAINER        prints one JSON object and exits 0 (the verdict is in the object); exit 2 when the file cannot be read as a SESA container at all

The layout. Header page (4096 bytes): magic 89 'S' 'E' 'S' 'A' 0D 0A 1A, u16 major (8), u16 minor (10), i64 TEXT_LEN (16), i64 SECTION_TABLE_OFFSET (40) = 128, i32 SECTION_COUNT (48), i32 SECTION_ENTRY_SIZE (52) = 64,
i32 POS_WIDTH (72), i32 SIGMA (76), u32 HEADER_CRC32C (124) over bytes [0, 124) and the table. A table entry (64 bytes): i32 kind, i32 flags (bit 0 REQUIRED, bit 1 HAS_CRC), i64 offset, i64 length, i64 count,
i32 elem_width, i32 codec, i64 param0, i64 param1, u32 crc, u32 reserved. COLLECTION (kind 16): optional, HAS_CRC, entry COUNT = documents, ELEM_WIDTH 0, codec 1, PARAM0 = the separator letter, PARAM1 0, LENGTH 16;
payload (little endian): u16 version (1), u16 flags (0), u32 separator letter, u64 documents. Format 1.2 (minor 2) is what the WRITER says exactly when the section is present; the READER asks a container that has the section for minor >= 2 and opens a later minor without it as the major version says. DOCMAP (kind 14): COUNT = r, ELEM_WIDTH = w
(the position width), PARAM0 = P bytes of names, payload = r starts, r + 1 offsets of the names, the names, every number in w bytes little endian (and 3 bytes of zero padding at w = 5). TEXT (kind 1): PARAM0 = bits per symbol, the
symbols packed most significant bit first; ALPHABET (kind 2): u16 per symbol, the code unit of the symbol.
What the section promises: the separator letter stands at start - 1 of every document but the first, nowhere else (its count in the text is r - 1), the starts are strictly increasing from 0, the letter is in the alphabet exactly
when r >= 2, DOCMAP lists r documents.
"""
import json
import struct
import sys

MAGIC = bytes([0x89, 0x53, 0x45, 0x53, 0x41, 0x0D, 0x0A, 0x1A])
KIND_TEXT, KIND_ALPHABET, KIND_DOCMAP, KIND_COLLECTION = 1, 2, 14, 16


def make_table():
    table = []
    for n in range(256):
        c = n
        for _ in range(8):
            c = (c >> 1) ^ 0x82F63B78 if c & 1 else c >> 1
        table.append(c)
    return table


TABLE = make_table()


def crc32c(data, crc=0):
    c = crc ^ 0xFFFFFFFF
    for b in data:
        c = TABLE[(c ^ b) & 0xFF] ^ (c >> 8)
    return c ^ 0xFFFFFFFF


def unpack_text(data, entry, alphabet, n):
    """The n letters of the packed TEXT: symbols of `bits` bits, most significant bit first, mapped through the alphabet."""
    bits = entry["param0"]
    payload = data[entry["offset"]:entry["offset"] + entry["length"]]
    letters = []
    for i in range(n):
        v = 0
        for j in range(bits):
            bit = i * bits + j
            v = (v << 1) | ((payload[bit >> 3] >> (7 - (bit & 7))) & 1)
        letters.append(alphabet[v])
    return letters


def parse(path):
    with open(path, "rb") as f:
        data = f.read()
    out = {"valid": False, "errors": []}
    err = out["errors"].append
    if len(data) < 4096 or data[:8] != MAGIC:
        raise ValueError("not a SESA container")
    major, minor = struct.unpack_from("<HH", data, 8)
    n, = struct.unpack_from("<q", data, 16)
    count, entry_size = struct.unpack_from("<ii", data, 48)
    pos_width, sigma = struct.unpack_from("<ii", data, 72)
    stored_crc, = struct.unpack_from("<I", data, 124)
    out.update({"major": major, "minor": minor, "text_length": n, "sections": count, "pos_width": pos_width, "sigma": sigma})
    if entry_size != 64 or not 1 <= count <= 62:
        raise ValueError("bad section table")
    if crc32c(data[128:128 + 64 * count], crc32c(data[0:124])) != stored_crc:
        err("header CRC-32C differs")
    entries = []
    for i in range(count):
        kind, flags, offset, length, cnt, elem, codec, p0, p1, crc, reserved = struct.unpack_from("<iiqqqiiqqII", data, 128 + 64 * i)
        entries.append({"kind": kind, "flags": flags, "offset": offset, "length": length, "count": cnt, "elem_width": elem, "codec": codec, "param0": p0, "param1": p1, "crc": crc})
    by_kind = {}
    for e in entries:
        by_kind.setdefault(e["kind"], []).append(e)
    collection = by_kind.get(KIND_COLLECTION, [])
    out["has_collection"] = bool(collection)
    out["version_rule_holds"] = (minor >= 2) or not collection  # a container that has the section says 1.2 or later; a later minor without it is opened as the major version says (the S2.7 test pins it)
    if not out["version_rule_holds"]:
        err("the version word and the section of kind 16 disagree")
    if not collection:
        out["valid"] = not out["errors"]
        return out
    if len(collection) > 1:
        err("two sections of kind 16")
        return out
    c = collection[0]
    if c["offset"] < 4096 or c["offset"] + c["length"] > len(data):
        err("the section lies outside the file")
        return out
    payload = data[c["offset"]:c["offset"] + c["length"]]
    out["offset"], out["length"], out["crc"] = c["offset"], c["length"], c["crc"]
    if (c["flags"] & 2) == 0 or c["flags"] & 1:
        err("flags: HAS_CRC must be set and REQUIRED clear")
    if c["length"] != 16:
        err("the payload is 16 bytes")
        return out
    if crc32c(payload) != c["crc"]:
        err("CRC-32C of the payload differs")
    version, flags, sep, docs = struct.unpack("<HHIQ", payload)
    out.update({"version": version, "payload_flags": flags, "separator": sep, "documents": docs})
    if version != 1:
        err("payload version is not 1")
    if flags != 0:
        err("payload flags are not 0")
    if (c["count"], c["elem_width"], c["codec"], c["param0"], c["param1"]) != (docs, 0, 1, sep, 0):
        err("the entry and the payload disagree or are not (COUNT = documents, ELEM_WIDTH 0, codec 1, PARAM0 = separator, PARAM1 0)")
    if not 0x21 <= sep <= 0x7E:
        err("the separator letter is not a printable ASCII letter")
    if docs < 1:
        err("a collection has at least one document")
    # the record table
    doc = by_kind.get(KIND_DOCMAP, [])
    if len(doc) != 1:
        err("no (or two) DOCMAP sections")
        return out
    d = doc[0]
    w, r = d["elem_width"], d["count"]
    if r != docs:
        err("DOCMAP lists %d documents, COLLECTION %d" % (r, docs))
    dp = data[d["offset"]:d["offset"] + d["length"]]
    starts = [int.from_bytes(dp[w * i:w * i + w], "little") for i in range(r)]
    offsets = [int.from_bytes(dp[w * (r + i):w * (r + i) + w], "little") for i in range(r + 1)]
    names_at = w * (2 * r + 1)
    if offsets[0] != 0 or offsets[-1] != d["param0"] or any(offsets[i] > offsets[i + 1] for i in range(r)):
        err("the offsets of the names of DOCMAP are not 0 .. P and non-decreasing")
        return out
    out["starts"] = starts
    out["names"] = [dp[names_at + offsets[i]:names_at + offsets[i + 1]].decode("utf-8") for i in range(r)]
    sepsize = 1
    lengths = [starts[i + 1] - starts[i] - sepsize if i + 1 < r else n - starts[i] for i in range(r)]
    out["lengths"] = lengths
    if starts and starts[0] != 0:
        err("the first start is not 0")
    for i in range(1, r):
        if starts[i] <= starts[i - 1]:
            err("starts are not strictly increasing at %d" % i)
    if r and starts[-1] > n:
        err("the last start is past the end of the text")
    # the text
    text_entries, alpha_entries = by_kind.get(KIND_TEXT, []), by_kind.get(KIND_ALPHABET, [])
    if len(text_entries) != 1 or len(alpha_entries) != 1:
        err("TEXT or ALPHABET missing")
        return out
    a = alpha_entries[0]
    alphabet = list(struct.unpack_from("<%dH" % (a["length"] // 2), data, a["offset"]))
    text = unpack_text(data, text_entries[0], alphabet, n)
    separators = sum(1 for x in text if x == sep)
    out["separators_in_text"] = separators
    if separators != r - 1:
        err("the text holds %d separator letters, r - 1 = %d" % (separators, r - 1))
    if (sep in alphabet) != (r >= 2):
        err("the separator letter is in the alphabet exactly when there are two documents or more")
    for i in range(1, r):
        p = starts[i] - 1
        if not 0 <= p < n or text[p] != sep:
            err("the separator letter is not at start - 1 of document %d" % i)
    out["valid"] = not out["errors"]
    return out


def main(argv):
    if len(argv) != 1:
        print(__doc__)
        return 2
    try:
        result = parse(argv[0])
    except (OSError, ValueError, struct.error) as e:
        print(json.dumps({"valid": False, "unreadable": str(e)}))
        return 2
    print(json.dumps(result))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
