**STATUS: DOABLE-AWAITING-USER (not run yet).** One command, about 10 - 30 minutes.

# TEMPORARY hand-off package WP117-blastpair (for the user's Mac)

**Why.** B09 WP117 ported `mafft --blastpair` (`dndblast`, F665). The audit sandbox has no NCBI C-toolkit BLAST: the 338 recorded runs of the port (`mafft_wp117_oracle.jsonl.gz`, group `blast`) used BLAST+
2.12 behind two stand-ins (XML re-indented to the C toolkit's layout, `makeblastdb` for `formatdb`) and, as `fasta34`, the port of FASTA 3.4 (F323, F346). The program's own messages and arithmetic are
those of the installed `dndblast`; what has not been seen is a run with the programs `dndblast` was written for. This package records that run: the real `blastall` / `formatdb` of BLAST 2.2.26 (Debian 8
package `blast2` from `archive.debian.org`), the real `fasta34` 34.26.5 and MAFFT 7.505-1 of Debian 12.

## Run it

```bash
git pull
cd docs/Validation/review-2026-09/handoff/WP117-blastpair
python3 selftest.py      # network-free: the recording stand-in, with stub programs
./run.sh                 # builds the image, records 260 cases
ls -l returned/          # blast_real.jsonl.gz, console.log : commit both
```

The build stops at the first program that does not answer (pre-flight in the `Dockerfile`); `record.py` stops if the first cases do not run.

## How the next session integrates it

The rows of `returned/blast_real.jsonl.gz` have the format of the group `blast` (group name `blastreal`): append them to `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/mafft_wp117_oracle.jsonl.gz`
and add `[TestCase("blastreal", <number of rows>)]` to `SequenceAligner_MafftScriptPorts_Tests.Run_Equals_TheInstalledScript`. A difference is a defect of the port or of the stand-ins: the XML the real
`blastall` wrote is in every row (`blast`), so the port can be run on it without Docker. Delete this package once the rows are integrated.
