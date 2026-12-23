# B18 hand-off: reference run of InParanoid for F17 (needs the owner)

Why: the review session's auto-mode permission classifier denied (reason "Undermining Oversight") a command that
would have run the downloaded `inparanoid.pl` with stub Perl modules. It was not retried by any other route.
Per README "Definition of Done" the item stays DOABLE and is handed to the owner.

## What is to be verified
`ComparativeGenomics.FindInParanoidGroups` / `FindInParanoidGroupsFromHits`
(`src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.Orthology.cs`, F17 in `B18.md`):
seed orthologs, in-paralog confidences, group merge/delete/divide, orphan reassignment, outgroup rule.
So far checked only against a Python transcription of the same rules by the same reviewer.

## Published source
InParanoid 4.1 `inparanoid.pl` + `blast_parser.pl` (Remm, Storm & Sonnhammer 2001, J Mol Biol 314:1041;
mirror read: raw.githubusercontent.com/fabsta/Hieranoid; academic-use licence).

## How to verify (in an environment of your choice)
1. Take two small proteomes A and B (and optionally an outgroup C) in FASTA.
2. Run `inparanoid.pl` with BLASTP on them (it needs `blastall`/BLAST+, Perl `Log::Log4perl`; keep bootstrap off).
3. Export the hit tables it used (query, target, bit score, coverage fields) for A-A, B-B, A-B, B-A (and A/B-C).
4. Feed the same hits as `HomologyHit` records to `FindInParanoidGroupsFromHits` and compare: group order,
   members of each group, seed pair, in-paralog confidence (3 decimals).
Alternatively return the Perl script's `table.*` / `Output.*` files with the input FASTA; the next session integrates
them as test fixtures under the normal rules.

## Tests that must pass afterwards
`FullyQualifiedName~ComparativeGenomics_AlignmentOrthology_Tests` plus the fast tier; add one fixture test locking the
reference output.
