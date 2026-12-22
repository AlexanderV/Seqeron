# R1-WP8 hand-off: build the real Musket 1.1 binary and diff it against the oracle

**Status (R16-WP1):** still open for the owner (Musket is not an apt package and the build is refused in the review sandbox). The package `tools/review/b10-binaries-handoff` (step `musket`) is the preferred way to run it; see the status table in `B10-binaries-handoff.md`.

**Refused action:** `make` in the extracted `musket-1.1` source tree (downloaded from sourceforge.net/projects/musket/files/musket-1.1.tar.gz) was denied by the sandbox auto-mode classifier ("Undermining Oversight"). The WP therefore validates against a line-by-line Python transcription (`tools/review/oracles/B10/musket_oracle.py`, `musket_cutoff_oracle.py`) of `main.cpp findWatershed`, `thread.cpp`, `paracorrect.cpp`, `voting.cpp`, `kseq.cpp`, `option.*`.

**To close the residual risk (needs a human to allow building third-party code):**

```bash
mkdir /tmp/musket && cd /tmp/musket && tar xzf musket-1.1.tar.gz && cd musket-1.1 && make   # needs g++, zlib, OpenMP
./musket -k 11 -inorder -omulti out reads.fq        # -minmulti omitted = estimate; prints "Min multi:" to stderr
./musket -k 11 -minmulti 1 -inorder -o out.fq reads.fq   # singleton rule: acts as 2
```

Compare `Min multi:` with `SequenceAssembler.EstimateKmerCutoff(reads, k)` and the corrected FASTQ sequence lines with `ErrorCorrectReads(reads, k, null/cutoff, ErrorCorrectionOptions.MusketExact)` (reads <= 255 bases, one worker: default `-nthreads 2`). Expected: identical except where the C++ scan runs past its histogram vector (undefined behaviour; modelled as bins reading 0).
