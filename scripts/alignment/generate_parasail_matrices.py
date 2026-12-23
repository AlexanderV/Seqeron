#!/usr/bin/env python3
"""Write ParasailMatrices.txt (the built-in matrices of parasail) from the matrix headers of the parasail 2.6.2 source.

Usage: generate_parasail_matrices.py <parasail source dir>/parasail/matrices > ParasailMatrices.txt
The headers are read as text; nothing of parasail is compiled or executed. Each matrix's mapper is checked to be the
standard one (unknown letters -> last row, letters in both cases) and its declared min / max to be those of its values.
"""
import pathlib
import re
import sys


def ints(body):
    body = re.sub(r'/\*.*?\*/', ' ', body, flags=re.S)
    return [int(x) for x in re.findall(r'-?\d+', body)]


def main(src):
    names = re.findall(r'&parasail_(\w+),', (src.parent / 'matrix_lookup.h').read_text())
    text = '\n'.join(p.read_text() for p in sorted(src.glob('*.h')))
    maps = {m.group(1): ints(m.group(2))
            for m in re.finditer(r'static const int (parasail_\w*map\w*)\[256\] = \{(.*?)\};', text, re.S)}
    print('# The %d built-in matrices of parasail 2.6 (BSD-style licence, THIRD-PARTY-NOTICES.md): '
          'name, alphabet, min, max, size*size values row by row.' % len(names))
    print('# Written by scripts/alignment/generate_parasail_matrices.py.')
    for n in names:
        s = re.search(r'static const parasail_matrix_t parasail_%s = \{(.*?)\};' % n, text, re.S).group(1)
        f = [x.strip() for x in re.sub(r'/\*.*?\*/', '', s, flags=re.S).split(',')]
        name, array, mapper, size, mx, mn = f[0].strip('"'), f[1], f[2], int(f[3]), int(f[4]), int(f[5])
        alphabet = re.search(r'"([^"]*)",\s*NULL\s*$', s.strip()).group(1)
        values = ints(re.search(r'static const int %s\[\] = \{(.*?)\};' % array, text, re.S).group(1))
        if len(values) != size * size or len(alphabet) != size or (mn, mx) != (min(values), max(values)):
            raise SystemExit('unexpected shape of %s' % n)
        derived = [size - 1] * 256
        for i, c in enumerate(alphabet):
            derived[ord(c.upper())] = i
            derived[ord(c.lower())] = i
        if derived != maps[mapper]:
            raise SystemExit('unexpected mapper of %s' % n)
        print(name, alphabet, mn, mx, ' '.join(map(str, values)))


if __name__ == '__main__':
    main(pathlib.Path(sys.argv[1]))
