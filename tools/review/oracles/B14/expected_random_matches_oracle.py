#!/usr/bin/env python3
"""Oracle for PROTMOTIF-PATTERN-001: ProteinMotifFinder.ExpectedRandomMatches.

Exact expectation by exhaustive enumeration of all sequences of length N over the residue classes a pattern
distinguishes (each class carries the summed Swiss-Prot frequency of HMMER p7_AminoFrequencies), counting every
(start, end) span the pattern matches. Then the three values printed by ScanProsite itself (50 000 000 residues):
  S-[DSRHP]-C-A-W                               13    kodomo.fbb.msu.ru/~maslovake/term4/pr10/ScanProsite.html (opened)
  C-x(4)-C-x(9,15)-[FL]-x(2)-[FL]-P-x(8,9)-W   1.9   web-genobioinfo.toulouse.inrae.fr/~mathe/L3/TP5 (search snippet)
  C-S-x-H-F-x(10,27)-[VI]-P                    5.1   idem
"""
import itertools
import math
import re

F = dict(zip("ACDEFGHIKLMNPQRSTVWY", [
    0.0787945, 0.0151600, 0.0535222, 0.0668298, 0.0397062, 0.0695071, 0.0229198, 0.0590092, 0.0594422, 0.0963728,
    0.0237718, 0.0414386, 0.0482904, 0.0395639, 0.0540978, 0.0683364, 0.0540687, 0.0673417, 0.0114135, 0.0304133]))
TOTAL = 1.0


def enumerate_expectation(regex, classes, n):
    """classes: symbol -> residues; symbol '.' members = everything else, written 'o' in the text."""
    prob = {s: sum(F[r] for r in members) for s, members in classes.items()}
    prob['o'] = TOTAL - sum(prob.values())
    pattern = re.compile(regex)
    expected = 0.0
    for letters in itertools.product(prob, repeat=n):
        text = ''.join(letters)
        count = 0
        for i in range(n):
            for j in range(i + 1, n + 1):
                left = '<' if i == 0 else ''
                right = '>' if j == n else ''
                if any(pattern.fullmatch(l + text[i:j] + r) for l in {left, ''} for r in {right, ''}):
                    count += 1
        if count:
            expected += count * math.prod(prob[c] for c in letters)
    return expected


for name, regex, classes, n in [
    ('R-G-D', 'RGD', dict(R='R', G='G', D='D'), 9 - 2),
    ('<M-x-K', '<M.K', dict(M='M', K='K'), 9),
    ('A-x(1,3)-C', 'A.{1,3}C', dict(A='A', C='C'), 7),
    ('<{C}*>', '<[^C]*>', dict(C='C'), 10),
    ('A-x*-C', 'A.*C', dict(A='A', C='C'), 5),
    ('S-[GA>]', 'S(?:[G]|>)', dict(S='S', G='GA'), 4),
    ('L-A(1,2)>', 'LA{1,2}>', dict(L='L', A='A'), 6),
    ('B-x-{Z}', 'B[^>][^Z>]', dict(B='DN', Z='EQ'), 5),
]:
    print(f'{name}\tN={n}\t{enumerate_expectation(regex, classes, n):.15g}')

p = lambda residues: sum(F[r] for r in residues)
N = 50_000_000
print('ScanProsite 13 ', N * p('S') * p('DSRHP') * p('C') * p('A') * p('W'))
print('ScanProsite 1.9', N * p('C') ** 2 * 7 * p('FL') ** 2 * p('P') * 2 * p('W'))
print('ScanProsite 5.1', N * p('C') * p('S') * p('H') * p('F') * 18 * p('VI') * p('P'))


def combination_sum(elements, n):
    """Sum over every combination of gap lengths: elements = (probability, min, max) of consecutive elements."""
    by_length = {0: 1.0}
    for probability, low, high in elements:
        extended = {}
        for length, weight in by_length.items():
            for r in range(low, min(high, n - length) + 1):
                extended[length + r] = extended.get(length + r, 0.0) + weight * probability ** r
        by_length = extended
    return sum((n - length + 1) * weight for length, weight in by_length.items() if length)


for name, elements, n in [
    ('A-x(0,1000)-C', [(F['A'], 1, 1), (1.0, 0, 1000), (F['C'], 1, 1)], 5000),
    ('L(3,500)-A', [(F['L'], 3, 500), (F['A'], 1, 1)], 2000),
]:
    print(f'{name}\tN={n}\t{combination_sum(elements, n)!r}')
