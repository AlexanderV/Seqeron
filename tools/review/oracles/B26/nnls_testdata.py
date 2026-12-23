"""ONCO-IMMUNE-001 oracle: writes the two embedded NNLS test-data files of ImmuneAnalyzer_NnlsReference_Tests.

    nnls_scipy_harsh_systems.txt.gz   the 60 harsh near-collinear systems of nnls_harsh_systems.py (amp 1e-6 / 1e-7 / 1e-8, 20 each)
    nnls_scipy_random_systems.txt.gz  the 280 random systems of nnls_systems.py (seven kinds, 40 each, seed 20260923)

Text format (17 significant digits, every double round-trips exactly):
    SYSTEM <id> <kind> <m> <n>   /   m rows of A   /   b   /   x of scipy.optimize.nnls   /   RNORM <||A x - b|| of scipy>
The gzip header carries no time stamp (mtime = 0), so the output is byte-for-byte reproducible. The script prints the sha256 of
both files, the scipy / numpy versions and the iteration statistics used to choose the inner-iteration limit (see
nnls_iteration_limit.py).

usage: python3 nnls_testdata.py OUT_DIR
"""
import gzip
import hashlib
import os
import sys
import tempfile

import numpy as np
import scipy

import nnls_harsh_systems
import nnls_systems


def write_gz(path, text):
    # fixed mtime and file name: deterministic bytes
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=9, mtime=0) as gz:
            gz.write(text.encode("ascii"))


def main(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    print("scipy %s numpy %s" % (scipy.__version__, np.__version__))
    with tempfile.TemporaryDirectory() as tmp:
        harsh = os.path.join(tmp, "harsh.txt")
        random_ = os.path.join(tmp, "random.txt")
        nnls_harsh_systems.main(harsh)
        nnls_systems.write_systems(random_, 280, 20260923)
        for name, src in (("nnls_scipy_harsh_systems.txt.gz", harsh), ("nnls_scipy_random_systems.txt.gz", random_)):
            text = open(src, "r").read()
            dst = os.path.join(out_dir, name)
            write_gz(dst, text)
            digest = hashlib.sha256(open(dst, "rb").read()).hexdigest()
            print("%s  systems=%d  text=%d bytes  gz=%d bytes  sha256=%s" % (
                name, text.count("SYSTEM "), len(text), os.path.getsize(dst), digest))


if __name__ == "__main__":
    main(sys.argv[1])
