#!/usr/bin/env bash
# Builds the DISOPRED 3.1 programs from the public source (github.com/psipred/disopred, restricted licence: own research use, no redistribution)
# -- nothing precompiled is run (the repository's bin/ directory is ignored).
# usage: build_disopred.sh <work-dir>   -> <work-dir>/disopred-src, <work-dir>/bin/{disopred2,diso_neu_net,diso_neighb,combine,svm-predict}
set -euo pipefail
W=${1:?work dir}
mkdir -p "$W/bin" && cd "$W"
[ -d disopred-src ] || { curl -sSf -A "Seqeron-review/1.0" -o disopred.tgz https://codeload.github.com/psipred/disopred/tar.gz/refs/heads/master && mkdir disopred-src && tar xzf disopred.tgz -C disopred-src --strip-components=1; }
S=disopred-src/src
g++ -O -Wall $S/pred_dis.cpp $S/weights.cpp -lm -o bin/disopred2 2>/dev/null
gcc -O -Wall $S/disord_pred.c -lm -o bin/diso_neu_net 2>/dev/null
gcc -O -Wall $S/diso_neighb.c -o bin/diso_neighb 2>/dev/null
gcc -O -Wall $S/disordcomb_pred.c -lm -o bin/combine 2>/dev/null
g++ -O -Wall $S/svm-predict.c $S/svm.cpp -lm -o bin/svm-predict 2>/dev/null
