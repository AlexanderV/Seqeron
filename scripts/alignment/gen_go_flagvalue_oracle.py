#!/usr/bin/env python3
"""B09 WP91 (F382): oracle of the value parsers of Go's flag package (strconv.ParseInt(s, 0, 64), strconv.ParseFloat(s, 64), strconv.ParseBool) for the flags of dash_client, produced by the Go toolchain of the machine (go_flagvalues/main.go, own code)
for ~600 deterministic strings (literals, prefixes, underscores, signs, exponents, hexadecimal floats, inf / nan, range limits, random mixtures of the alphabet of numbers).
Output: tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/go_flagvalue_oracle.tsv.gz   Usage: python3 -I scripts/alignment/gen_go_flagvalue_oracle.py"""
import gzip, json, os, random, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Alignment', 'go_flagvalue_oracle.tsv.gz')


def inputs():
    fixed = ['', '0', '-0', '+0', '1', '-1', '+7', '12', '007', '08', '09', '0x', '0X', '0x1F', '0XfF', '0b101', '0B11', '0b2', '0o17', '0O7', '0o8', '017', '-017', '1_000', '_1', '1_', '1__0', '0_7', '0x_1', '0x1_', '0b_1', '0b1_1', '1_0_0',
             '9223372036854775807', '9223372036854775808', '-9223372036854775808', '-9223372036854775809', '18446744073709551615', '18446744073709551616', '0x7fffffffffffffff', '0x8000000000000000', '-0x8000000000000000', '99999999999999999999999',
             '1e3', '1E3', '1e+3', '1e-3', '1e', '1e+', 'e3', '.5', '5.', '.', '-.5', '+.5e1', '0.1', '22.5', '1.0', '1.', '-1.5e-7', '1.5.2', '1e3e3', ' 5', '5 ', '\t5', '1,5',
             'inf', 'Inf', 'INF', '+inf', '-inf', 'infinity', 'Infinity', '-INFINITY', 'infinit', 'infx', 'nan', 'NaN', 'NAN', '+nan', '-nan', 'nanx', 'in', 'na',
             '0x1p-2', '0x1P3', '0x1.8p1', '0X1.p4', '0x.8p1', '0x1', '0x1.8', '0x1p', '0x1p+', '0x1p+x', '0x_1p0', '0x1_0p0', '0x1p1_0', '0xp1', '0x.p1', '0xg', '-0x1p-1074', '0x1p-1074', '0x1p-1075', '0x1p1023', '0x1p1024', '0x1.fffffffffffffp1023', '0x1.fffffffffffff8p1023',
             '0x1.00000000000008p0', '0x1.00000000000018p0', '0x1.000000000000081p0', '0x123456789abcdef1234p0', '1_0.5', '1_0.5_0e1_0', '1_.5', '1._5', '1e_5', '1e5_', '_1.5',
             '1e999', '-1e999', '1e-400', '2e-324', '4.9e-324', '2.4703282292062327e-324', '2.4703282292062328e-324', '1.7976931348623157e308', '1.7976931348623158e308', '1.797693134862315808e308', '1.8e308',
             '123456789012345678901234567890', '0.000000000000000000000000000001', '3.141592653589793238462643383279502884197',
             '1', 't', 'T', 'true', 'TRUE', 'True', '0', 'f', 'F', 'false', 'FALSE', 'False', 'tRUE', 'yes', 'no', 'y', 'n', 'on', 'off', '2', '-1', 'truee']
    rng = random.Random(4217)
    alphabet = '0123456789abcdefxXpPeE+-._ nNiIfF'
    rand = []
    for _ in range(300):
        rand.append(''.join(rng.choice(alphabet) for _ in range(rng.randint(1, 9))))
    # structured random: prefix + digits + dot + digits + exponent
    for _ in range(150):
        pre = rng.choice(['', '+', '-', '0x', '-0x', '0b', '0o', '0X'])
        digits = ''.join(rng.choice('0123456789abcdef_' if pre.endswith(('x', 'X')) else '0123456789_') for _ in range(rng.randint(1, 10)))
        frac = rng.choice(['', '.', '.' + ''.join(rng.choice('0123456789') for _ in range(rng.randint(0, 6)))])
        exp = rng.choice(['', 'e5', 'e-5', 'E+2', 'p3', 'p-2', 'e', 'p'])
        rand.append(pre + digits + frac + exp)
    out, seen = [], set()
    for s in fixed + rand:
        if s not in seen:
            seen.add(s)
            out.append(s)
    return out


def main():
    ins = inputs()
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, 'flagvalues')
        env = dict(os.environ, GOFLAGS='-mod=mod', GO111MODULE='off', CGO_ENABLED='0')
        subprocess.run(['go', 'build', '-o', exe, os.path.join(HERE, 'go_flagvalues', 'main.go')], check=True, env=env)
        p = subprocess.run([exe], input=''.join(json.dumps(s) + '\n' for s in ins).encode(), capture_output=True, check=True)
    lines = p.stdout.decode().splitlines()
    assert len(lines) == len(ins), (len(lines), len(ins))
    with gzip.GzipFile(OUT, 'wb', 9, mtime=0) as gz:
        gz.write(('\n'.join(lines) + '\n').encode())
    print('cases', len(lines), file=sys.stderr)


if __name__ == '__main__':
    main()
