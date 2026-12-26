#!/usr/bin/env bash
# Inside the container: /repo is the Seqeron checkout. Runs the AIMER 0.1.1 CLI on its own example and on a synthetic grid and
# writes the outputs to /repo/tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics/aimer_binary/ (commit that directory).
set -euo pipefail
O=/repo/tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics/aimer_binary; mkdir -p "$O"
cd /work
git clone -q --depth 1 https://github.com/ZhaoLab-TMU/AIMER.git
pip install --no-cache-dir ./AIMER/AIMER-0.1.1.tar.gz
cd AIMER/examples
# the three published steps on the published example (test.sh)
AIMER get_bin -i test_sorted.bam -g test_genome.fa -o "$O/bin.bed"
AIMER bin_extension -i "$O/bin.bed" -r 0.4 -d 0.9 -g 700 -c 10 -o "$O/extended.bed"
AIMER get_amr -i "$O/extended.bed" -o "$O/amr"
# other get_bin parameters, to see the window sliding and the read-to-bin rule
for b in 150 300 600; do AIMER get_bin -i test_sorted.bam -g test_genome.fa -b $b -c 5 -o "$O/bin_b${b}_c5.bed"; done
# other bin_extension parameters (boundary-bin rule)
for g in 300 700 1500; do AIMER bin_extension -i "$O/bin.bed" -r 0.4 -d 0.9 -g $g -c 10 -o "$O/extended_g$g.bed"; done
cd /work && python /usr/local/bin/fit_amr.py "$O"
cp AIMER/examples/test.AIMER.*.bed "$O/"   # the published outputs, for comparison with the fresh run
echo "done: $O"
