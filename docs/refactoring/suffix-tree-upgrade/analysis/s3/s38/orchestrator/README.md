# Orchestrator verification of S3.8: the independent toolkit

These are the programs of the orchestrator's verification of S3.8 (derived document sections `DOCARRAY`, `DOCCOUNT`, `DOCBITS`). They are written from the pre-registered rows and the definitions of S3.1, not from the package's code or tests, and they use only the public API of `SuffixTree.Esa` (the product DLL is referenced by path, `-p:PROD=<directory of SuffixTree.Esa.dll>`).
The record is the section "Orchestrator verification of S3.8" of `PROGRESS-S3.md`. Large data, containers and logs of the runs are not committed; `results/` holds the small summaries.

Environment: `S38O` is the work area (corpora, containers, baselines; default the current directory), `S38WT` the directory of the worktrees (`m0`, `m1` for the mutant lanes, `o68` the head under test; default the parent of `S38O`). The .NET SDK is expected in `~/.dotnet`.

| file | what it does |
|---|---|
| `gen.py` | the case generator: separators rotate through `R Y K M S W N # $ \| * ~ ! @`, r in {1..9, 15, 16, 17, 31..33, 63..65, 100}, families random / equal / tandem / empty documents / texts at the edges of the 512-position blocks (n = 510..514, 1022..1026, 62..66) |
| `cmp.py` | the model by definition (suffixes sorted, `DocumentOf`, the queries of the three strand modes with the reverse complement and the rule "a reverse complement that holds the separator has no hits", the payloads of `DOCARRAY` and `DOCBITS` recomputed byte for byte, the counts of `DOCCOUNT` at the queried intervals and the zeros elsewhere, CRC-32C, the entry fields, the alignment) and the comparison with the output of `drv` |
| `neg.py` | the comparer's self-check: damaged payloads are detected |
| `corrupt.py` | about 40 operators of damage applied to the entry or the payload of each section (flags, count, element width, codec, `PARAM0`, `PARAM1`, length, offset, a duplicate kind, `COLLECTION` removed, version 1.0 / 1.1, a truncated file, payload bytes flipped with and without resealing the CRC, a value above r, a spare word, swapped entries, the padding bits of the last word and of the last block, entry 0 and the last entry out of range) |
| `drv/` | the driver over the public API: `build` (the 12 container variants of a case: base, all three sections, each alone, the writers in ascending, descending and mixed order), `query` and `query2` (`LongCount`, `CountDocuments`, `ListDocuments`, `Locate`, MEM, MUM, k-common in the three strand modes), `open` (the three validation levels on damaged files), `limits` and `limits2` (the stated limits at and around their edges), `refuse`, `addtry` (tampered record tables) |
| `hb/` | sha256 of the containers built without the options, 12 option combinations a case, run against the S3.7 head and the S3.8 head |
| `frz/` | opens every container by the frozen S2 reader at the three levels and compares the counts |
| `tm/` | the timing and memory driver: `gen`, `build`, `add` (the writers, timed, with an `RssAnon` peak sampler), `pats`, `list`, `docof`, `count`, `alloc`, `ab` (A/B equality at scale), `readsA` (the peak of the reads alone), `cal` (calibration) |
| `rd/` | the reads-only probe compiled against both heads (R18 clause 2) |
| `genmut.py`, `mutrun*.py`, `ab2.py` | the mutants: operator-based single-site candidates over the new and changed lines, the two-lane runner (differential, limits, refusals, tampered tables, corruption), the phase-2 lanes and the lane that runs the package's own tests (`mutrun3.py`) |
| `bigrun*.sh`, `timed_*.sh`, `rdab.sh` | the batch runs behind the figures of the record |

`results/` holds the raw lines of the timed rows (`timed_r3.log`, `timed_r4a.log`, `timed_r4b.log`, `timed_r6.log`, `rdab.log`), the chunk summaries of the differentials, the baselines of the limit cells, the mutants (`mutants.json`), their final verdicts (`mutation_results.tsv`) and the argument for each equivalent one (`equivalent_s38_orchestrator.tsv`).
