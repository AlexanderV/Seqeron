#!/usr/bin/env python3
"""Generates the character-name table of PythonRegexTranslator's \\N{name} from the Ubuntu package unicode-data (/usr/share/unicode).

Usage: generate_unicode_names.py OUT.txt.gz
Content: the named (not <...>) entries of UnicodeData.txt and all of NameAliases.txt whose code point is assigned by Unicode 15.0 (DerivedAge.txt), the version of
CPython 3.12's unicodedata. One "NAME;HEX" line each. Hangul syllable and CJK unified ideograph names are algorithmic and not listed. Named sequences are not listed:
re refuses them (ord() of a two-character string).
"""
import gzip, sys

U = "/usr/share/unicode/"
HEADER = """Unicode 15.0.0 character names and name aliases, extracted from the Unicode Character Database files UnicodeData.txt and NameAliases.txt
(Ubuntu package unicode-data 15.1.0, restricted to code points of age <= 15.0). MODIFIED DATA: only the name and code point fields are kept.
Notice of the package (/usr/share/doc/unicode-data/copyright), verbatim:

"""

def header():
    with open("/usr/share/doc/unicode-data/copyright", encoding="utf-8") as f:
        text = f.read()
    notice = text[text.index("COPYRIGHT AND PERMISSION NOTICE"):text.index("Unicode and the Unicode logo are trademarks")].strip()
    return "".join(("# " + l.rstrip()).rstrip() + "\n" for l in (HEADER + notice).split("\n")).encode("utf-8")

def fields(name):
    with open(U + name, encoding="utf-8") as f:
        for line in f:
            line = line.split("#")[0].strip()
            if line:
                yield [x.strip() for x in line.split(";")]

new = set()
for cps, age in fields("DerivedAge.txt"):
    if tuple(map(int, age.split("."))) > (15, 0):
        a, _, b = cps.partition("..")
        new.update(range(int(a, 16), int(b or a, 16) + 1))

lines = []
for f in fields("UnicodeData.txt"):
    if not f[1].startswith("<") and int(f[0], 16) not in new:
        lines.append(f"{f[1]};{f[0]}")
for f in fields("NameAliases.txt"):
    if int(f[0], 16) not in new:
        lines.append(f"{f[1]};{f[0]}")
assert len({l.split(";")[0] for l in lines}) == len(lines), "duplicate names"
with open(sys.argv[1], "wb") as out:
    out.write(gzip.compress(header() + ("\n".join(lines) + "\n").encode("ascii"), 9, mtime=0))
print(len(lines), "names")
