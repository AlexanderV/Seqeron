#!/usr/bin/env bash
# Builds the REAL SPAdes v3.15.5 `kmer_coverage_model.cpp` (+ `math/smooth.hpp`) against system Boost.Math and NLopt and runs it on the
# histograms of a spades_covmodel_oracle.jsonl; the output replaces `expected` (the python transcription is kept as `nloptOracle`).
#   sudo apt-get install -y libboost-math-dev libnlopt-cxx-dev libnlopt-dev
#   bash spades_covmodel_real.sh WORKDIR ROWS.jsonl
# Stubs (no behaviour): utils/logger/logger.hpp (INFO/WARN/TRACE), utils/verify.hpp (CHECK_FATAL_ERROR aborts), math/xmath.h (math::round = floor(t + 0.5)).
set -euo pipefail
W=${1:?workdir}; ROWS=${2:?rows.jsonl}
B=https://raw.githubusercontent.com/ablab/spades/v3.15.5/assembler/src/common
mkdir -p "$W/utils/logger" "$W/math" "$W/nlopt"
for f in modules/coverage_model/kmer_coverage_model.cpp modules/coverage_model/kmer_coverage_model.hpp; do
  curl -s -A "Seqeron-review/1.0" -o "$W/$(basename $f)" "$B/$f"; done
curl -s -A "Seqeron-review/1.0" -o "$W/math/smooth.hpp" "$B/math/smooth.hpp"
printf '#pragma once\n#include <iostream>\n#define INFO(x) do {} while(0)\n#define WARN(x) do {} while(0)\n#define TRACE(x) do {} while(0)\n#define VERBOSE_POWER_T2(a,b,c) do {} while(0)\n' > "$W/utils/logger/logger.hpp"
printf '#pragma once\n#include <cstdlib>\n#define CHECK_FATAL_ERROR(c, m) do { if (!(c)) { std::abort(); } } while(0)\n' > "$W/utils/verify.hpp"
printf '#pragma once\n#include <cmath>\nnamespace math { template<typename T> T round(T t) { return std::floor(t + (T) 0.5); } }\n' > "$W/math/xmath.h"
echo '#include <nlopt.hpp>' > "$W/nlopt/nlopt.hpp"
cp "$(dirname "$0")/spades_covmodel_real.cpp" "$W/main.cpp"
g++ -O2 -std=c++17 -I"$W" -include vector -include cstddef "$W/kmer_coverage_model.cpp" "$W/main.cpp" -o "$W/realcm" -lnlopt
python3 - "$W/realcm" "$ROWS" <<'PY'
import json, subprocess, sys
exe, path = sys.argv[1:3]
rows = [json.loads(l) for l in open(path)]
inp = ''.join(f"{len(r['hist'])} " + ' '.join(map(str, r['hist'])) + '\n' for r in rows)
out = subprocess.run([exe], input=inp, capture_output=True, text=True, check=True).stdout.strip().split('\n')
with open(path, 'w') as f:
    for r, o in zip(rows, out):
        r.setdefault('nloptOracle', r['expected'])
        if o == 'NOFIT':
            r['expected'] = None
        else:
            c, et, lo, gs, mean, sd = o.split()
            r['expected'] = dict(fitted=True, converged=bool(int(c)), ecBound=float(et), estimatedMean=float(mean) if int(c) else 0.0,
                                 low=int(lo), genomeSize=int(gs), mean=float(mean), sd=float(sd))
        f.write(json.dumps(r) + '\n')
PY
