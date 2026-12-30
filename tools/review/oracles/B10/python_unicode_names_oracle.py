#!/usr/bin/env python3
"""Oracle of PythonUnicodeNames: CPython 3.12 unicodedata (UCD 15.0.0) and re.

Usage: /usr/bin/python3.12 python_unicode_names_oracle.py OUT.jsonl.gz
Writes: {"digest": sha256 of the sorted "NAME;HEX" lines of every name lookup() resolves to one character (unicodedata.name of every code point except Hangul
syllables and CJK unified ideographs, plus every NameAliases.txt alias), "count": ...}, {"algorithmic": sha256 of "NAME;HEX" of all Hangul syllables and CJK unified
ideographs, "count": ...}, then {"lookup": name, "code": n | -1} probes and {"pattern": p, "ok": bool, "matches": [...]} rows of re.compile.
"""
import gzip, hashlib, json, random, re, sys, unicodedata as u

assert u.unidata_version == "15.0.0"
algorithmic, listed = [], {}
for cp in range(0x110000):
    n = u.name(chr(cp), None)
    if n is None:
        continue
    assert ord(u.lookup(n)) == cp
    if n.startswith(("HANGUL SYLLABLE ", "CJK UNIFIED IDEOGRAPH-")):
        algorithmic.append(f"{n};{cp:X}")
    else:
        listed[n] = cp
with open("/usr/share/unicode/NameAliases.txt", encoding="utf-8") as f:
    for line in f:
        line = line.split("#")[0].strip()
        if line:
            cp, alias = line.split(";")[:2]
            try:
                r = u.lookup(alias)
            except KeyError:
                continue
            assert ord(r) == int(cp, 16)
            listed[alias] = int(cp, 16)

def digest(lines):
    return hashlib.sha256(("\n".join(sorted(lines)) + "\n").encode()).hexdigest()

def look(n):
    try:
        r = u.lookup(n)
    except KeyError:
        return -1
    return ord(r) if len(r) == 1 else -1  # a named sequence: re refuses it

rows = [{"digest": digest(f"{n};{c:X}" for n, c in listed.items()), "count": len(listed)},
        {"algorithmic": digest(algorithmic), "count": len(algorithmic)}]
rng = random.Random(10)
names = sorted(listed)
probes = ["", " ", "null", "NULL", "Null", "BELL", "ALERT", "LF", "nbsp", "KEYCAP NUMBER SIGN", "LATIN SMALL LETTER  A", " LATIN SMALL LETTER A",
          "LATIN SMALL LETTER A ", "PRIVATE USE-E000", "latin small letter a", "LATIN SMALL LETTER \u00c5", "LATIN SMALL LETTER \u017f",
          "TANGUT IDEOGRAPH-17000", "HANGUL SYLLABLE ", "HANGUL SYLLABLE A", "HANGUL SYLLABLE ga", "hangul syllable GA", "Hangul Syllable GA",
          "cjk unified ideograph-4E00", "CJK UNIFIED IDEOGRAPH-4e00", "CJK UNIFIED IDEOGRAPH-04E00", "CJK UNIFIED IDEOGRAPH-004E00",
          "CJK UNIFIED IDEOGRAPH-E00", "CJK UNIFIED IDEOGRAPH-"]
for first, last in [(0x3400, 0x4DBF), (0x4E00, 0x9FFF), (0x20000, 0x2A6DF), (0x2A700, 0x2B739), (0x2B740, 0x2B81D), (0x2B820, 0x2CEA1),
                    (0x2CEB0, 0x2EBE0), (0x2EBF0, 0x2EE5D), (0x30000, 0x3134A), (0x31350, 0x323AF)]:
    probes += [f"CJK UNIFIED IDEOGRAPH-{c:X}" for c in (first - 1, first, last, last + 1)]
for _ in range(400):
    n = rng.choice(names) if rng.random() < 0.7 else u.name(chr(rng.randrange(0xAC00, 0xD7A4)))
    r = rng.random()
    if r < 0.2: n = n.lower()
    elif r < 0.35: i = rng.randrange(len(n)); n = n[:i] + n[i + 1:]
    elif r < 0.5: n = n + rng.choice("AGHNS ")
    elif r < 0.6: i = rng.randrange(len(n)); n = n[:i] + n[i].lower() + n[i + 1:]
    probes.append(n)
rows += [{"lookup": n, "code": look(n)} for n in probes]
alphabet = "019aAbB{}N -#"
for p in [r"\N{DIGIT ONE}", r"[\N{DIGIT ZERO}-\N{DIGIT NINE}]", r"[^\N{DIGIT ONE}]", r"[\N{DIGIT ONE}a]", r"\N", r"\N{", r"\N{}", r"[\N]", r"\Na",
          r"\N{KEYCAP NUMBER SIGN}", r"\N{nope}", r"(?x:\N{DIGIT ONE})", r"(?x:\N{LATIN SMALL LETTER A})", r"\N {DIGIT ONE}", r"(?x:\N {DIGIT ONE})",
          r"a{\N{DIGIT ONE}}", r"\N{latin capital letter b}+", r"\N{HYPHEN-MINUS}{2}", r"\N{NUMBER SIGN}", r"(?x:\N{NUMBER SIGN})",
          r"[\N{DIGIT NINE}-\N{DIGIT ZERO}]", r"\N{LEFT CURLY BRACKET}\N{RIGHT CURLY BRACKET}", r"\N{SPACE}", r"(?x:\N{SPACE})", r"(?<=\N{DIGIT ZERO})1"]:
    try:
        c = re.compile(p)
        rows.append({"pattern": p, "ok": True, "matches": [s for s in [a + b for a in alphabet for b in [""] + list(alphabet)] if c.search(s)]})
    except re.error:
        rows.append({"pattern": p, "ok": False})
with open(sys.argv[1], "wb") as out:
    out.write(gzip.compress("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in rows).encode(), 9, mtime=0))
print(len(rows), "rows;", len(listed), "listed,", len(algorithmic), "algorithmic")
