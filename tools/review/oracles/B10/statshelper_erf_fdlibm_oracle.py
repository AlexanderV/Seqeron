# B10 R4-WP3 (A21-15, F490): reference values of StatisticsHelper.ErfFdlibm = CPython math.erf (the C library erf, Sun fdlibm s_erf.c).
import math
xs = [0.0, 1e-10, 1e-300, 0.1, 0.3, 0.5, 0.84375, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0, 2.5, 2.857, 3.0, 4.0, 5.0, 5.9, 6.0, -0.5, -1.0, -2.0, -3.5, 7.0]
print(", ".join("(%r, %r)" % (x, math.erf(x)) for x in xs))
