# B10 binaries hand-off: one container that builds and runs the real reference tools

**Status: written, NOT built and NOT run.** The review sandbox refuses to build downloaded third-party code (classifier,
recorded in R1-WP8 / R1-WP13 hand-offs). Per the campaign rule (README, "hand-off package"), the package is prepared and the
run is the owner's. Nothing here is sent anywhere; the container runs with `--network none` and writes one archive.

Convention followed: the `s1b-handoff` precedent (Dockerfile + host wrapper + return archive) and the R1-WP8 / R1-WP13 documents,
which this package supersedes as a single run.

## What to run (on any machine with Docker; Linux x86-64 or arm64)

```bash
tools/review/b10-binaries-handoff/run-docker.sh /path/to/b10-return
```

(`run-docker.sh` = `docker build -f tools/review/b10-binaries-handoff/Dockerfile -t seqeron-b10-binaries .` from the repo root, then
`docker run --rm --network none -v <folder>:/out seqeron-b10-binaries`.) The **build** needs the network (sourceforge, github, apt
mirrors) and downloads: Musket 1.1 tarball, TRF `v4.10.0`, MUMmer `4.0.1` release tarball, miniprot `v0.13`, Ubuntu packages
`bowtie2`, `samtools`, and `cutadapt==5.2` from PyPI. Source identity (sha256 / git commit / versions) is appended to `VERSIONS.txt` inside the return archive.
If a pinned ref does not exist, change the `ARG` at the top of the Dockerfile and record what you used.

## What comes back

`b10-return/b10-return.tar.gz` (the folder also holds it unpacked) containing `STATUS.tsv` (one line per step: OK/FAIL),
`VERSIONS.txt`, `ENV.txt`, `log_<step>.txt`, and per step:

| Step | Tool | Produces | Compared with (done by the next B10 session) |
|---|---|---|---|
| `mgaps` | MUMmer4 `mgaps` | `mgaps_<seed>/` (6 seeds x 200 cases) and the verdict line `mgaps cases identical N different M` in `log_mgaps.txt` | `compare_oracle.mgaps` (literal port the C# `MgapsClusterer` matches 600/600) — verdict is final in the container |
| `trf` | TRF 4.10 | `trf_parity/` (`trf_cases.json`, `trf_<i>.fa`, `.dat` files) | C# `FindTandemRepeats` per case (`binaries_handoff_compare.py trf-cmp`, see R1-WP13 §2); criterion ≥ 99 % rows reproduced |
| `musket` | Musket 1.1 | `musket_in/*.fq`, `musket_out/*.{auto,min1,maxtrim4}*` (corrected reads + `Min multi:` log) for 6 seeds x k in {11,15,21} | `SequenceAssembler.EstimateKmerCutoff`, `ErrorCorrectReads(…, MusketExact)`, `MaxTrim`; expected identical except the documented out-of-range histogram scan |
| `bowtie2` | Bowtie 2 + samtools | `bt2_in/{e2e,local,e2e_noquals}.sam` (MAPQ, `AS:i`, `XS:i`) for 600 reads (exact, substitutions, 1–3 bp indels, junk ends, repeat copies) | C# `AlignRead` / `BowtieMapq2` (end-to-end and the **local MAPQ table**, which is a hand transcription today) |
| `cutadapt` | cutadapt 5.2 (pip, in the image) | `cutadapt_in/reads{3,5}.fq` + `cutadapt_out/{3p,5p,3pend,5panch}_<adapter>.fq` for 3 adapters, `-e 0.1 -O 3` (300 reads each with substitutions and partial adapters) | C# `TrimAdapters` (F420; oracle is a transcription of `_align.pyx`, the installed package was never executed by the review) |
| `miniprot` | miniprot | `mp_in/out.paf`, `out.gff`, `truth.json` | C# `AlignProteinToWindow` / `FindSplicedProteinHits` (exons, phases, splice signals, score) |

Scope note (R4-WP1, A21-24): the statement that the installed cutadapt package "was never executed by the review" stays true (its parity run belongs to this container). In contrast the real BLAST+ binaries `windowmasker`, `tblastn` and `dustmasker` ARE installed in the review environment and are run as oracles directly by the review (R4-WP4), so they need no hand-off step and are not part of this package.

Send back `b10-return.tar.gz` (a few MB). The next session unpacks it into `docs/Validation/review-2026-09/binary-return/` (not
committed if large), runs the C# side on the returned inputs, and records counts as a dated "binary parity" addendum in
`ASSEMBLY-CORRECT-001`, `ASSEMBLY-COVER-001`, `ASSEMBLY-REPEAT-001`, `ASSEMBLY-COMPARE-001`, `ASSEMBLY-COMPLETE-001` Evidence. A mismatch
becomes a finding with the reproducing case before any code changes.

## Known unverified points of this package (written without running the tools)

- Musket command line follows its README (`-k <k> <max-kmers> -p <threads> -inorder -o <output file>` (single input file)); `-minmulti` and `-maxtrim`
  are taken from `option.cpp`. `-multik` is **not** run (syntax unconfirmed): `musket -h` output is saved as `musket_out/usage.txt`.
- miniprot `--aln` / `--gff` flags and the `v0.13` tag are from memory of the project README; adjust if the binary rejects them.
- TRF 4.10's build system and binary location (`build/src/trf`) follow the R1-WP13 hand-off; if `configure` is absent, build the
  plain Makefile and copy the binary to `/usr/local/bin/trf` before the `ENTRYPOINT` step.
- `step` failures never abort the run: partial returns are useful; send `STATUS.tsv` and the `log_*.txt` files with it.
- The input generators (`gen_inputs.py`) were executed by the review (standard library only) and produce the files above; only the
  third-party tools were never built.

Files: `tools/review/b10-binaries-handoff/{Dockerfile,Dockerfile.dockerignore,container-run.sh,gen_inputs.py,run-docker.sh}`,
helper `tools/review/oracles/B10/binaries_handoff_compare.py` (copied into the image).
