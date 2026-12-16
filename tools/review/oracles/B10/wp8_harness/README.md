R1-WP8 comparison harness (musket_cutoff_oracle.py vs SequenceAssembler): `python3 -I gen_random.py 2026 2000 out` writes
`out.cases.json` / `out.exp.json`; build a console project referencing Seqeron.Genomics.Alignment with `Program.cs.txt` as
Program.cs, run `dotnet bin/x.dll out.cases.json out.got.json`, then `python3 -I compare.py out`. The scripts locate the oracles relative to their own file (`..`), so the checkout can live anywhere.

This directory is the R1-WP8 (Musket) leftover: the real Musket binary is still container-only (see `docs/Validation/review-2026-09/B10-binaries-handoff.md`, step `musket`); the final harness is `tools/review/b10-binaries-handoff`.
