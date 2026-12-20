# B10 binaries hand-off: one container that builds and runs the real reference tools

**Status (R16-WP1, supersedes the R4-WP5 line "written, NOT built and NOT run with the real binaries"):** most of the tools listed below
are now Debian/Ubuntu packages that run directly in the review environment and were used as oracles; only the tools in the last table
("Still container-only") remain for the owner. The package itself (Dockerfile, wrapper, comparators) is unchanged and still the way to
obtain the container-only tools. The review sandbox continues to refuse building downloaded third-party source (R1-WP8 / R1-WP13), so
Musket, Quake, miniprot, TRF 4.10, BESST and quast need a machine where the build is allowed. Nothing here is sent anywhere; the
container runs with `--network none` and writes one archive.

### Status per step (R16-WP1)

| Step | Tool | Status | Where recorded |
|---|---|---|---|
| `mgaps`, `nucmer` | MUMmer `mgaps`, `nucmer`, `delta-filter`, `dnadiff` (apt `mummer` 3.23) | run as real oracles; option matrix beyond defaults is open (A23-3) | B10.md F903, F984, "A23-3" |
| `bowtie2` | Bowtie 2 2.5.2 + samtools 1.19 (apt) | run (F860-F869); FASTQ qualities / pairs / presets open (A23-5) | B10.md F860 range, "A23-5" |
| `hmmer` | HMMER 3.4 (apt) | run (F901, F982, F1090-F1092); non-`--max` pipeline re-measure open (B15) | B10.md F901, F982 |
| `velvet` | velveth / velvetg 1.2.10 (apt) | run (F880-F889, F950-F959) | B10.md F880 range |
| `idba` | idba_ud 1.1.3 (apt) | run as oracle | B10.md Evidence `ASSEMBLY-DBG-001` |
| `spades` | spades.py 3.15.5 (apt) | run (F870-F879, F920-F929, later rounds) | B10.md F870 range |
| `jellyfish`, `kmc`, `seqtk`, `samtools` | apt | installed; k-mer / trimmer frozen oracles open (A23-9) | "A23-9" |
| `cutadapt` | cutadapt (apt 4.4, pip 5.2) | run (F911); 4.4 vs 5.2 parity open (A23-7) | B10.md F911, "A23-7" |
| `trf` | TRF 4.09.1 (apt) | run (F900: 432/432 `.dat` rows) | B10.md F900 |
| `windowmasker`, `dustmasker`, `tblastn` | BLAST+ (apt) | run directly (R4-WP4); CBS modes 1-3 landed (F470-F477) | B10.md F470 range |

### Still container-only (owner action)

| Tool | Why still open | What the container run gives |
|---|---|---|
| miniprot (`v0.13`) | build of downloaded source refused | `mp_in/out.paf`, `out.gff` for `miniprot-cmp` |
| Musket 1.1 | build refused (R1-WP8) | `musket_out/*` for `musket-cmp` (the Python transcription `musket_oracle.py` stays the oracle until then) |
| Quake | no package, build refused | correction output to compare with `ErrorCorrectReads` Quake route |
| TRF 4.10 | apt provides 4.09.1 only; 4.10 needs the git build | `trf_parity/` rows for the 4.10 delta over 4.09.1 |
| BESST | pip/source, not installed | scaffolds for the BESST estimator oracles (`besst_*_oracle.py` stay literal ports) |
| quast | pip install not run in the review | `aux_out/quast/` misassembly report |

Convention followed: the `s1b-handoff` precedent (Dockerfile + host wrapper + return archive) and the R1-WP8 / R1-WP13 documents,
which this package supersedes as a single run.

## What to run (on any machine with Docker; Linux x86-64 or arm64)

```bash
tools/review/b10-binaries-handoff/run-docker.sh /path/to/b10-return
```

(`run-docker.sh` = `docker build -f tools/review/b10-binaries-handoff/Dockerfile -t seqeron-b10-binaries .` from the repo root, then
`docker run --rm --network none -v <folder>:/out seqeron-b10-binaries`.) The **build** needs the network and downloads: Musket 1.1 tarball
(SourceForge, fetched with a browser-like User-Agent, redirects, 3 retries, and a `file` check that it is a gzip tarball), TRF `v4.10.0`
(git; `autoreconf -fi` runs when `configure` is missing), MUMmer `4.0.1` release tarball (`nucmer`, `delta-filter`, `dnadiff`, `mgaps`),
miniprot `v0.13`, Ubuntu packages `bowtie2`, `samtools`, `hmmer`, `velvet`, `idba`, `spades`, `jellyfish`, and `cutadapt==5.2` and `quast`
from PyPI. The optional tools (hmmer ... quast) are installed one by one and a failure only records `INSTALL FAILED` in `VERSIONS.txt`.
If a pinned ref does not exist, change the `ARG` at the top of the Dockerfile and record what you used.

## What comes back

`b10-return/b10-return.tar.gz` (the folder also holds it unpacked) containing `STATUS.tsv` (one line per step: OK/FAIL), `VERSIONS.txt`
(source sha256 / git commit of every build, `file` output of the downloads, run-time `--version` of every tool), `ENV.txt` (uname, date,
OS, cores, memory, locale), `log_<step>.txt`, and per step:

| Step | Tool | Produces | Compared with (by the next B10 session) |
|---|---|---|---|
| `mgaps` | MUMmer4 `mgaps` | `mgaps_<seed>/` (6 seeds x 200 cases); verdict line `mgaps cases identical N different M` in `log_mgaps.txt` | `compare_oracle.mgaps` (literal port the C# `MgapsClusterer` matches 600/600); verdict is final in the container |
| `trf` | TRF 4.10 | `trf_parity/` (`trf_cases.json`, `trf_<i>.fa`, `.dat`) | C# `FindTandemRepeats` per case: `binaries_handoff_compare.py trf-cmp` (R1-WP13 §2); criterion >= 99 % rows reproduced |
| `musket` | Musket 1.1 | `musket_in/*.fq`, `musket_out/<case>.{auto,min1,maxtrim4}.{fq,log}` for 6 seeds x k in {11,15,21} | `musket-cmp`: `ErrorCorrectReads(..., MusketExact)` (auto cut-off, explicit cut-off 1, `MaxTrim = 4`), the default `Musket` preset (informational) and `EstimateKmerCutoff` vs the cut-off in the Musket log |
| `bowtie2` | Bowtie 2 + samtools | `bt2_in/{e2e,local,e2e_noquals}.sam` (MAPQ, `AS:i`, `XS:i`) for 600 reads (exact, substitutions, 1-3 bp indels, junk ends, repeat copies) | `bowtie2-cmp`: `AlignRead` (`ReadPlacementOptions.EndToEnd` / `Local`, with and without qualities) + `BowtieMapq2`: POS, strand, CIGAR, AS, XS, MAPQ per read (the local MAPQ table is a hand transcription today) |
| `cutadapt` | cutadapt 5.2 | `cutadapt_in/` (12 read files, `adapters.fa`, `cutadapt_cases.json`), `cutadapt_out/<case>.{fq,log}`, `cutadapt_out/commands.txt` (the exact command line of every case) for 59 cases (below) | `cutadapt-cmp`: `TrimAdapters` / `QualityTrimIndex` / `NextSeqTrimIndex` / `PolyATrimIndex` with the parameters stored in the same case record |
| `nucmer` | MUMmer 4 `nucmer`, `delta-filter`, `dnadiff` | `nucmer_in/nuc{1,2,3}_{ref,qry}.fa`, `nucmer_out/nuc<i>.delta`, `nuc<i>.<filter>.delta` for `-1 -m -q -r -g "-i 95 -l 500" "-u 50"`, `nuc<i>_dd.report` (= `dnadiff -d nuc<i>.delta`, same alignments), `nuc<i>_ddfull.report` (dnadiff's own nucmer run), `commands.txt` | `nucmer-cmp`: `NucmerAlign` vs `.delta`; `delta-filter-cmp`: `DeltaFilter` applied to the binary's own `.delta` vs each filtered file; `dnadiff-cmp`: `Dnadiff` on the binary alignments vs `_dd.report` (and `Dnadiff(ref, qry)` vs `_ddfull.report`, informational: dnadiff's own nucmer run may differ by `--maxmatch`, an open B10 item) |
| `miniprot` | miniprot | `mp_in/out.paf`, `out.gff`, `truth.json` | `miniprot-cmp`: `FindSplicedProteinHits` (strand + `[tstart, tend)` of every alignment, exons vs GFF CDS with/without the terminal stop codon, score vs `AS:i`) |
| `hmmer`, `velvet`, `idba`, `spades`, `jellyfish`, `quast` | apt / pip | `aux_in/` (`genome.fa` 40 kb, paired reads `r1.fq`/`r2.fq` 100 bp insert 300 at 40x with 0.4 % errors, `interleaved.fa`, `assembly.fa` with a relocation, an inversion and SNPs, `family.sto`, `proteins.fa`), `aux_out/{fam1.hmm,hmmsearch.*,velvet/,idba/,spades/,mer_counts.jf,kmer.histo,kmers.tsv,quast/}` | **future work packages** (no C# comparator is written yet): HMMER profile search / completeness, Velvet, IDBA-UD, SPAdes, k-mer histogram (GenomeScope), QUAST misassembly report |
| `parse` | Python only | `<tool>_cmp.json` for musket, bowtie2, miniprot, cutadapt, nucmer (inputs + returned outputs in one JSON) | the C# `compare-driver` reads only these files |

### cutadapt corpus (59 cases; A21-23)

Every case record in `cutadapt_cases.json` holds both the cutadapt arguments (`args`, run by `binaries_handoff_compare.py cutadapt-run`) and the
equivalent C# parameters (`adapters` as `[option, spec]` pairs fed to `ParseAdapters`, `e`, `O`, `times`, `indels`, `aw` = adapter wildcards,
`rw` = read wildcards, `action`, `revcomp`, `q`, `nextseq`, `polya`), so the two sides cannot drift apart. Coverage: the legacy `-a/-g/$/^`
runs of three adapters (12); indels inside the adapter with `-e 0.1/0.2`, `--no-indels`, two adapters (5); N/IUPAC symbols in reads and adapters
with `-N` and `--match-read-wildcards` (6); `-q 0,10 / 5,10 / 0,20 / 15,15` (4); `--nextseq-trim 20/10` (2); `--poly-a` (1); `-b` with `-O 3/5` (2);
linked `A...B` with `-a`, `-g` and `^A...B$` (3); `--revcomp` on and off (2); `--action` trim / retain / mask / lowercase / crop / none and mask on a
5' run, lowercase on linked (8); `--times 2` (3); `--no-indels` (2); non-internal `ADAPTERX` / `XADAPTER` and `$` / `^` anchoring against a regular adapter on one
read set (5); `file:` / `file$:` / `^file:` FASTA adapter lists (4). The `--revcomp` runs compare the ` rc` header suffix with `ReverseComplemented`.

## Comparison procedure (next session; needs .NET 10, no third-party binaries)

```bash
mkdir -p docs/Validation/review-2026-09/binary-return && tar xzf b10-return.tar.gz -C docs/Validation/review-2026-09/binary-return   # not committed if large
R=docs/Validation/review-2026-09/binary-return
export DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1
dotnet build -c Release tools/review/b10-binaries-handoff/compare-driver          # one project, not part of Seqeron.sln
python3 -I tools/review/oracles/B10/binaries_handoff_compare.py parse-all $R          # no-op if the container already wrote the *_cmp.json
python3 -I tools/review/oracles/B10/binaries_handoff_compare.py musket-cmp $R         # also: bowtie2-cmp miniprot-cmp cutadapt-cmp nucmer-cmp delta-filter-cmp dnadiff-cmp, or all-cmp
python3 -I tools/review/oracles/B10/binaries_handoff_compare.py mgaps-cmp $R/mgaps_5  # (per seed 5..10) and trf-cmp $R/trf_parity got.json as in R1-WP13
```

(`<tool>-cmp` = `parse-<tool>` then `dotnet run -c Release --project .../compare-driver -- <musket|bowtie2|miniprot|cutadapt|nucmer|delta-filter|dnadiff> <dir>`;
override with `DRIVER="dotnet .../CompareDriver.dll"`.) Output lines: `<tool>[<case or mode>] reads|alignments|fields identical N different M`, `<tool> cases identical N different M`
and `DIFF ...` lines with the input, the binary's answer and Seqeron's (first 3-5 per case). Record the counts as a dated "binary parity" addendum in
`ASSEMBLY-CORRECT-001`, `ASSEMBLY-COVER-001`, `ASSEMBLY-REPEAT-001`, `ASSEMBLY-COMPARE-001`, `ASSEMBLY-COMPLETE-001`, `ASSEMBLY-TRIM-001`,
`ASSEMBLY-NUCMER`/`DNADIFF`/miniprot Evidence. A mismatch becomes a finding with the reproducing case before any code changes.
Informational (not parity) lines: `musket[auto-preset]` (the default preset deviates from musket-1.1 by design), `miniprot[score]` (miniprot's `AS:i` scale), `dnadiff[full]`, `INFO miniprot ... Seqeron locus without a miniprot alignment`.

## Self-test (works without the third-party binaries)

```bash
OUT=/some/dir tools/review/b10-binaries-handoff/container-run.sh --selftest      # needs python3 + dotnet; ~2 min incl. the driver build
```

Runs the Python parser asserts (SAM, PAF, GFF3, delta, dnadiff report, FASTQ/FASTA, Musket log), all six input generators (59 cutadapt cases and 3 nucmer
cases are checked for completeness), writes tiny synthetic binary outputs in the real formats (`selftest-make`) and runs `parse-all` + the C# driver on them.
Expected (checked automatically, `SELFTEST PASSED`): cutadapt `identical 5 different 1`, bowtie2 `identical 1 different 1` (a deliberately wrong MAPQ),
miniprot span/exons identical and score `different 1`, Musket reads identical and cut-off `different 1` (invented log line), nucmer / delta-filter / dnadiff identical.
In addition the C# side was run over the full generated cutadapt corpus (all 59 cases, every adapter spec incl. linked, `file:`, `X`, `$`, `^` parses) and the
nucmer references (3 cases, 0.4 s) to prove that the driver does not throw before the real outputs exist. The fixtures prove the plumbing, not parity.

## Known unverified points of this package (written without running the tools)

- Musket command line follows its README (`-k <k> <max-kmers> -p <threads> -inorder -o <output file>`); `-minmulti` and `-maxtrim` are taken from `option.cpp`.
  The output file format (FASTA vs FASTQ) and the cut-off line of the log are read tolerantly (`Min multi: N` and similar); if no cut-off is found the cut-off
  comparison reports `0+0`. `-multik` is **not** run (syntax unconfirmed): `musket -h` is saved as `musket_out/usage.txt`.
- miniprot `--aln` / `--gff` flags and the `v0.13` tag are from memory of the project README; the PAF `tend` and GFF mRNA span may or may not include the stop codon
  (both are accepted by `miniprot-cmp` when Seqeron reports a terminal stop).
- cutadapt 5.2 `--action=crop` and `--poly-a` option spelling are from the cutadapt guide; a rejected option leaves that case without output (reported as "no cutadapt output").
- `dnadiff` section names of the `.report` ([Sequences], [Bases], [Alignments], [Feature Estimates], SNP/indel totals) follow the MUMmer 4 manual; the parser keys values by
  section and by the `1-to-1` / `M-to-M` sub-block and the driver looks up by key name, so extra or renamed sections show as `INFO ... not in the report`.
- TRF 4.10 build system: `configure` is generated by `autoreconf -fi` when absent; the binary is expected at `build/src/trf`.
- `step` failures never abort the run: partial returns are useful; send `STATUS.tsv` and the `log_*.txt` files with it.

Scope note (R4-WP1, A21-24): the statement that the installed cutadapt package "was never executed by the review" stays true (its parity run belongs to this
container). The real BLAST+ binaries `windowmasker`, `tblastn` and `dustmasker` ARE installed in the review environment and run as oracles directly (R4-WP4), so they
need no hand-off step.

Files: `tools/review/b10-binaries-handoff/{Dockerfile,Dockerfile.dockerignore,container-run.sh,gen_inputs.py,run-docker.sh,compare-driver/{CompareDriver.csproj,Program.cs}}`,
helper `tools/review/oracles/B10/binaries_handoff_compare.py` (copied into the image).
