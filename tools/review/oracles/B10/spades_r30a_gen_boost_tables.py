#!/usr/bin/env python3
"""Print the C# coefficient tables of SequenceAssembler.SpadesSpecialFunctions.cs from the installed Boost headers (BSL-1.0): the 53-bit rational
approximations of erf_imp / zeta_imp_prec, each literal rounded to the 64-bit significand of an x87 `long double` (the type Boost evaluates them in
with the default promote_double policy) and split into two doubles. Usage: python3 -I spades_r30a_gen_boost_tables.py > tables.cs"""
import re
from fractions import Fraction

DIR = '/usr/include/boost/math/special_functions/'


def round64(q):
    if q == 0:
        return Fraction(0)
    s, q = (-1, -q) if q < 0 else (1, q)
    e = q.numerator.bit_length() - q.denominator.bit_length()
    while Fraction(2) ** e > q:
        e -= 1
    while Fraction(2) ** (e + 1) <= q:
        e += 1
    ulp = Fraction(2) ** (e - 63)
    return s * round(q / ulp) * ulp  # round() of a Fraction is half-to-even


def pair(literal):
    v = round64(Fraction(literal.rstrip('LlFf')))
    hi = float(v)
    lo = float(v - Fraction(hi))
    return f'new({hi!r}, {lo!r})' if lo else f'new({hi!r}, 0)'


def emit(name, values):
    print(f'        private static readonly X87[] {name} =\n        {{')
    for i in range(0, len(values), 3):
        print('            ' + ' '.join(pair(v) + ',' for v in values[i:i + 3]))
    print('        };')


def body(text, start, end):
    i = text.index(start)
    return text[i:text.index(end, i)]


def tables(text, literal):
    """[(array letter, [literals])] in source order."""
    out = []
    for m in re.finditer(r'static const T ([PQ])(?:\[\d*\])? = \{(.*?)\};', text, re.S):
        out.append((m.group(1), re.findall(literal, m.group(2))))
    return out


erf = body(open(DIR + 'erf.hpp').read(), 'T erf_imp(T z, bool invert, const Policy& pol, const std::integral_constant<int, 53>& t)',
           'T erf_imp(T z, bool invert, const Policy& pol, const std::integral_constant<int, 64>& t)')
tiny = re.search(r'static const T c = BOOST_MATH_BIG_CONSTANT\(T, 53, ([0-9.]+)\)', erf).group(1)
print(f'        private static readonly X87 ErfTiny = {pair(tiny)};')
erf_tables = tables(erf, r'BOOST_MATH_BIG_CONSTANT\(T, 53, (-?[0-9.e+-]+)\)')
for segment, index in zip(('Small', 'Mid', 'Upper', 'Far', 'Tail'), range(0, 10, 2)):
    emit(f'Erf{segment}P', erf_tables[index][1])
    emit(f'Erf{segment}Q', erf_tables[index + 1][1])

zeta = body(open(DIR + 'zeta.hpp').read(), 'inline T zeta_imp_prec(T s, T sc, const Policy&, const std::integral_constant<int, 53>&)',
            'T zeta_imp_prec(T s, T sc, const Policy&, const std::integral_constant<int, 64>&)')
zeta_tables = tables(zeta, r'(?:static_cast<T>\()?(-?[0-9][0-9.e+-]*[Lf]?)\)?,')
for segment, index in zip(('To2', 'To4', 'To7', 'To15', 'To36'), range(2, 12, 2)):
    emit(f'Zeta{segment}P', zeta_tables[index][1])
    emit(f'Zeta{segment}Q', zeta_tables[index + 1][1])
