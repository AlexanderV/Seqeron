#!/usr/bin/env bash
# Builds the BRNN driver from the public Porter5 source (not vendored: CC BY-NC-SA) and runs it.
# Usage: build_and_run.sh <workdir>   (then call <workdir>/espritz_oracle model dataset)
set -euo pipefail
W=${1:?workdir}; H=$(cd "$(dirname "$0")" && pwd); mkdir -p "$W/src"; cd "$W"
[ -d Porter5 ] || git clone -q --depth 1 https://github.com/mircare/Porter5.git
S=Porter5/scripts/Predict_BRNN
cp $S/{BRNN,Layer,MModel,NN,NNt}.cxx $S/{BRNN,Layer,MModel,NN,NNt}.h $S/Sequence.h src/
cp "$H/espritz_oracle.cxx" src/
g++ -O2 -o espritz_oracle src/{BRNN,Layer,MModel,NN,NNt,espritz_oracle}.cxx 2>&1 | grep -E "error" || true
ls -la espritz_oracle
