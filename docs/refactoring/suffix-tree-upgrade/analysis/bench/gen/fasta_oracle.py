#!/usr/bin/env python3
"""An independent FASTA parser: the oracle of work package S2.11 (ADR-005 section 7.2).

Written from the grammar of the package and from nothing else (it shares no line, no name and no data structure with the C# reader
SuffixTree.Esa.External.FastaReader or with the line-based reference parser of the tests). Python 3 standard library only.

  fasta_oracle.py INPUT --text OUT.txt --table OUT.tsv [--no-case-fold] [--n-policy keep|reject] [--records concatenate|first] [--separator CHAR]

The grammar (the rulings of the package):
  1. A line ends with LF or with CR LF (the two may be mixed). A CR that is not the byte before a LF is an error. A UTF-8 byte order mark
     (EF BB BF) at offset 0 is skipped; anywhere else its bytes are ordinary bytes. The last line may lack its terminator.
  2. An empty line (nothing but its terminator) is skipped. A line whose first byte is '>' is a header: the rest of the line is the name of a
     record (it may be empty; any bytes but CR and LF; valid UTF-8; at most 2**20 bytes). A line whose first byte is ';' is an error.
  3. A sequence line (any other line) before the first header is an error.
  4. Every byte of a sequence line is a letter of the text, after the fold of the ASCII letters a-z to A-Z (unless --no-case-fold). A byte below
     0x21 or 0x7F is an error. With --n-policy reject a letter (after the fold) that is not A, C, G or T is an error.
  5. concatenate: the text is the letters of all records, one after the other; every record has a start (the position in the text where its first
     letter is or would be) and a length. first: only the first record is read (the rest of the input is not looked at).
  6. (work package S3.6, ADR-006 6.1) With --separator CHAR (one printable ASCII letter, 0x21 .. 0x7E) the text holds exactly one CHAR between two consecutive records (none before the first, none
     after the last; --records first has one record and so none), the start of a record is the position of its first letter (after the separator), a record that holds CHAR after the fold is an error
     ("separator-in-record", at the byte, judged from the left with the other errors of the line). Without --separator every output is what it was.
  Errors: the first one wins; a line is judged by its first byte (a CR that is not followed by LF at the start of a line is a lone CR); the bytes of a
  sequence line are judged from the left; of a header the CRs come first, then the length of the name, then its UTF-8.

Output: on success the cleaned text and a TSV (index, name as hex, start, length) are written and "OK <letters> <records>" is printed; on an error
nothing is written, "ERROR <kind> <line> <offset>" is printed and the exit code is 2. Lines are counted from 1 by their LF; offsets from 0.
"""
import argparse
import re
import sys

MAX_NAME = 1 << 20
BOM = b"\xef\xbb\xbf"

# the first byte of a sequence line that the grammar does not accept, from the left: controls, space, DEL (and CR is one of them)
KEEP_BAD = re.compile(rb"[\x00-\x20\x7f]")
# under the N policy everything that is not A, C, G, T is bad (CR, controls and space included: the byte decides the kind)
REJECT_BAD = re.compile(rb"[^ACGT]")


class Refused(Exception):
    def __init__(self, kind, line, offset):
        super().__init__(kind)
        self.kind, self.line, self.offset = kind, line, offset


def classify(byte):
    if byte == 0x0D:
        return "lone-cr"
    if byte < 0x21 or byte == 0x7F:
        return "control-byte"
    return "not-nucleotide"


def parse(data, fold=True, reject=False, only_first=False, separator=None):
    sep = None if separator is None else separator.encode("ascii")
    letters = []
    total = 0
    records = []  # (name, start)
    position = len(BOM) if data.startswith(BOM) else 0
    line = 0
    size = len(data)
    bad = REJECT_BAD if reject else KEEP_BAD
    while position < size:
        line += 1
        lf = data.find(b"\n", position)
        terminated = lf >= 0
        stop = lf if terminated else size
        first = position
        raw = data[position:stop]
        position = lf + 1 if terminated else size
        if not raw:
            continue
        if terminated and raw == b"\r":
            continue
        body = raw[:-1] if (terminated and raw[-1] == 0x0D) else raw
        lead = body[0]
        if lead == 0x3E:  # '>'
            if only_first and records:
                break
            name = body[1:]
            cr = name.find(b"\r")
            if cr >= 0:
                raise Refused("lone-cr", line, first + 1 + cr)
            if len(name) > MAX_NAME:
                raise Refused("name-too-long", line, first)
            try:
                name.decode("utf-8", errors="strict")
            except UnicodeDecodeError as e:
                raise Refused("name-not-utf8", line, first + 1 + e.start)
            if sep is not None and records:
                letters.append(sep)
                total += 1
            records.append((bytes(name), total))
            continue
        if lead == 0x3B:  # ';'
            raise Refused("comment", line, first)
        if lead == 0x0D:
            raise Refused("lone-cr", line, first)
        if not records:
            raise Refused("sequence-before-header", line, first)
        cleaned = body.upper() if fold else body  # bytes.upper() folds the ASCII letters only
        m = bad.search(cleaned)
        at = cleaned.find(sep) if sep is not None else -1
        if at >= 0 and (m is None or at < m.start()):
            raise Refused("separator-in-record", line, first + at)
        if m is not None:
            raise Refused(classify(body[m.start()]), line, first + m.start())
        letters.append(cleaned)
        total += len(cleaned)
    return b"".join(letters), records, total


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("input")
    ap.add_argument("--text", required=True, help="where the cleaned text is written")
    ap.add_argument("--table", required=True, help="where the record table (TSV) is written")
    ap.add_argument("--no-case-fold", action="store_true")
    ap.add_argument("--n-policy", choices=["keep", "reject"], default="keep")
    ap.add_argument("--records", choices=["concatenate", "first"], default="concatenate")
    ap.add_argument("--separator", default=None, help="one printable ASCII letter put between consecutive records (work package S3.6)")
    args = ap.parse_args(argv)
    if args.separator is not None and not (len(args.separator) == 1 and 0x21 <= ord(args.separator) <= 0x7E):
        ap.error("--separator must be one printable ASCII letter (0x21 .. 0x7E)")
    with open(args.input, "rb") as f:
        data = f.read()
    try:
        text, records, total = parse(data, fold=not args.no_case_fold, reject=args.n_policy == "reject", only_first=args.records == "first", separator=args.separator)
    except Refused as e:
        print("ERROR\t%s\t%d\t%d" % (e.kind, e.line, e.offset))
        return 2
    with open(args.text, "wb") as f:
        f.write(text)
    with open(args.table, "w", encoding="ascii", newline="\n") as f:
        for i, (name, start) in enumerate(records):
            end = records[i + 1][1] - (1 if args.separator is not None else 0) if i + 1 < len(records) else total  # the length counts letters of the record: the separator before the next start is not one
            f.write("%d\t%s\t%d\t%d\n" % (i, name.hex(), start, end - start))
    print("OK\t%d\t%d" % (total, len(records)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
