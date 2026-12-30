# Oracle generator for PerlNumberFormat.General ('%.Ng') and PythonNumberFormat.Repr (repr(float)): CPython 3.13 (C-library printf rounding, David Gay repr).
# Usage: python3 number_format_python_simulate.py OUT.tsv.gz   -> rows: hex bits of the double, repr, '%.6g', '%.1g', '%.3g', '%.17g'
import gzip, math, random, struct, sys
rng = random.Random(20261230)
vals = [0.0, -0.0, 0.5, 1.0, 100000.0, 999999.5, 1e6, 1e-4, 1e-5, 0.0001234565, 1234.125, 1234.135, 12.345, 0.125, 0.375, 2.5, 9.9999995, 123456.5, 1e15, 1e16, 1e17, 123456789012345678.0, 5e-324, 1.7976931348623157e308,
        0.1, 0.30000000000000004, 1 / 3, 2 / 3, 1e22, 1e21, 123456789.123456789, 0.00001234, 0.000123, 4.35, 0.285, 1.005, 2.675]
for k in range(0, 40):                      # exact ties at 7 significant digits and at 1 digit
    vals.append((1000000 + 2 * k + 1) / 2 ** 3 / 1000.0 * 1000.0)
    vals.append((2 * k + 1) / 2.0 ** (k % 12 + 1))
for _ in range(1500): vals.append(rng.uniform(0, 1000))
for _ in range(1500): vals.append(rng.random() * 10 ** rng.randint(-30, 30))
for _ in range(1500): vals.append(struct.unpack('<d', struct.pack('<Q', rng.getrandbits(64)))[0])
for _ in range(1000): vals.append(float(struct.unpack('<f', struct.pack('<f', rng.uniform(0, 300)))[0]))   # float32 values widened
vals = [v for v in vals if not (math.isnan(v) or math.isinf(v))]
with gzip.open(sys.argv[1], 'wt', newline='\n') as f:
    f.write('#hexbits\trepr\t%.6g\t%.1g\t%.3g\t%.17g\n')
    for v in vals:
        f.write('\t'.join([format(struct.unpack('<Q', struct.pack('<d', v))[0], '016x'), repr(v), '%.6g' % v, '%.1g' % v, '%.3g' % v, '%.17g' % v]) + '\n')
print(len(vals))
