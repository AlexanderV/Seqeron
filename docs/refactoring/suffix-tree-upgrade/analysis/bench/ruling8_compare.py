#!/usr/bin/env python3
"""The identity gate of work package S2.11 (ruling 8) on two containers of any size, written from ADR-003 section 3 and ADR-005 section 7.2.2 and nothing else (it reads the header page and the section table with `struct`, and hashes the payloads of the sections through a read-only mapping; Python 3
standard library only).

  ruling8_compare.py <container from the text file> <container from the FASTA> [--no-table]

--no-table: the two files must be byte for byte the same (SHA-256 of the whole files, then a block-wise compare if the hashes differ, which names the first block that does).
Without it (the default of FastaOptions.RecordTable): the container of the FASTA has one more section, DOCMAP (kind 14), behind COUNTS (kind 13) and before SA (kind 3); every other section has the payload and the section-table fields (the offset aside) of the section of the
other container; the header differs only in the minor version (0 and 1), the section count (one more), FILE_SIZE and the header CRC-32C; the bytes between the sections are zero. Prints one line per check and "RESULT: PASS" or "RESULT: FAIL" (exit code 0 / 1)."""
import hashlib
import mmap
import struct
import sys

HEADER_FIELDS = [("magic", 0, 8), ("major", 8, 2), ("endian", 12, 4), ("text_len", 16, 8), ("node_count", 24, 8), ("table_offset", 40, 8), ("entry_size", 52, 4),
                 ("lrs_depth", 56, 8), ("lrs_rank", 64, 8), ("pos_width", 72, 4), ("sigma", 76, 4), ("text_sha256", 80, 32), ("build_flags", 112, 8), ("reserved", 120, 4)]
CHUNK = 1 << 24
failures = []


def check(ok, what):
    print(("ok    " if ok else "FAIL  ") + what)
    if not ok:
        failures.append(what)


def sha(view, start, length):
    h = hashlib.sha256()
    for at in range(start, start + length, CHUNK):
        h.update(view[at:min(start + length, at + CHUNK)])
    return h.hexdigest()


def sections(view):
    count = struct.unpack_from("<i", view, 48)[0]
    out = []
    for i in range(count):
        e = struct.unpack_from("<iiqqqiiqqI", view, 128 + 64 * i)
        out.append(dict(kind=e[0], flags=e[1], offset=e[2], length=e[3], count=e[4], elem=e[5], codec=e[6], p0=e[7], p1=e[8], crc=e[9]))
    return out


def main():
    paths = [a for a in sys.argv[1:] if not a.startswith("--")]
    no_table = "--no-table" in sys.argv
    with open(paths[0], "rb") as fa, open(paths[1], "rb") as fb:
        a = mmap.mmap(fa.fileno(), 0, access=mmap.ACCESS_READ)
        b = mmap.mmap(fb.fileno(), 0, access=mmap.ACCESS_READ)
        if no_table:
            same_size = len(a) == len(b)
            check(same_size, "the two files have %d and %d bytes" % (len(a), len(b)))
            if same_size:
                ha, hb = sha(a, 0, len(a)), sha(b, 0, len(b))
                check(ha == hb, "SHA-256 of the whole files: %s and %s" % (ha, hb))
                if ha != hb:
                    for at in range(0, len(a), CHUNK):
                        if a[at:at + CHUNK] != b[at:at + CHUNK]:
                            check(False, "the first block that differs starts at byte %d" % at)
                            break
        else:
            minor_a, minor_b = struct.unpack_from("<H", a, 10)[0], struct.unpack_from("<H", b, 10)[0]
            check((minor_a, minor_b) == (0, 1), "version minor %d (text) and %d (FASTA): 0 and 1" % (minor_a, minor_b))
            for name, off, size in HEADER_FIELDS:
                check(a[off:off + size] == b[off:off + size], "header field %s equal" % name)
            sa, sb = sections(a), sections(b)
            check(len(sb) == len(sa) + 1, "section count %d and %d: one more" % (len(sa), len(sb)))
            kinds_a, kinds_b = [s["kind"] for s in sa], [s["kind"] for s in sb]
            check([k for k in kinds_b if k != 14] == kinds_a, "the other sections, in the same order: %s" % kinds_a)
            at = kinds_b.index(14) if 14 in kinds_b else -1
            check(at > 0 and kinds_b[at - 1] == 13 and kinds_b[at + 1] == 3, "DOCMAP between COUNTS and SA")
            doc = sb[at]
            check((doc["flags"], doc["elem"], doc["codec"], doc["p1"]) == (2, 4, 1, 0), "DOCMAP entry: HAS_CRC, width 4, codec 1, PARAM1 0")
            check(doc["length"] == 4 * (2 * doc["count"] + 1) + doc["p0"], "DOCMAP LENGTH = 4 (2 r + 1) + P: r = %d, P = %d, LENGTH = %d" % (doc["count"], doc["p0"], doc["length"]))
            for s in sa:
                t = next(x for x in sb if x["kind"] == s["kind"])
                same_entry = all(s[k] == t[k] for k in ("flags", "length", "count", "elem", "codec", "p0", "p1", "crc"))
                check(same_entry, "section %d: the entry, offset aside" % s["kind"])
                check(sha(a, s["offset"], s["length"]) == sha(b, t["offset"], t["length"]), "section %d: the payload (SHA-256 of %d bytes)" % (s["kind"], s["length"]))
            check(struct.unpack_from("<q", b, 32)[0] == len(b), "FILE_SIZE of the FASTA container is its length")
            covered = sorted((s["offset"], s["offset"] + s["length"]) for s in sb)
            end = 4096
            clean = True
            for lo, hi in covered:
                if lo > end and any(b[end:lo]):
                    clean = False
                end = max(end, hi)
            check(clean and end == len(b), "every byte between the sections is zero and the last section ends the file")
    print("RESULT: " + ("FAIL" if failures else "PASS"))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
