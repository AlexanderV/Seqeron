#!/usr/bin/env bash
# Builds the PSIPRED 4.1 programs used by DisoMine from the public source (github.com/psipred/psipred, GPL-3) -- nothing precompiled is run.
# usage: build_psipred.sh <work-dir>      -> <work-dir>/psipred-src (sources), <work-dir>/bin/{seq2mtx,psipred,psipass2}
set -euo pipefail
W=${1:?work dir}
mkdir -p "$W/bin" && cd "$W"
[ -d psipred-src ] || { curl -sSf -A "Seqeron-review/1.0" -o psipred.tgz https://codeload.github.com/psipred/psipred/tar.gz/refs/heads/master && mkdir psipred-src && tar xzf psipred.tgz -C psipred-src --strip-components=1; }
S=psipred-src/src
gcc -O -Wall -I$S $S/seq2mtx.c -lm -o bin/seq2mtx
gcc -O -Wall -I$S $S/sspred_avpred.c -lm -o bin/psipred
gcc -O -Wall -I$S $S/sspred_hmulti.c -lm -o bin/psipass2
