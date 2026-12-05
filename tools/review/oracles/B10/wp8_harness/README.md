R1-WP8 comparison harness (musket_cutoff_oracle.py vs SequenceAssembler): `python3 -I gen_random.py 2026 2000 out` writes
`out.cases.json` / `out.exp.json`; build a console project referencing Seqeron.Genomics.Alignment with `Program.cs.txt` as
Program.cs, run `dotnet bin/x.dll out.cases.json out.got.json`, then `python3 -I compare.py out`. Paths inside the scripts
assume the repo at /home/user/Seqeron.
