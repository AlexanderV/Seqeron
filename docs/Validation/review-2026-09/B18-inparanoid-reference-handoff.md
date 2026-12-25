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

## Bootstrap values of seed orthologs (B18 WP6, A23) - also needs the owner

State: not implemented, BLOCKED. Remm et al. 2001 does not say whether the two alignments are resampled jointly or
independently, how equal scores count, how a gap unit is scored or how many samples are drawn (numbers in
`docs/Evidence/COMPGEN-ORTHO-001-Evidence.md`). No InParanoid or PGAP code was run by the review; `seqstat.jar` (in
PGAP-1.2.1 on SourceForge, and in InParanoid 4.1) was not opened.

The reading can be settled from the program's output alone (no need to read its code):

1. Write the two files below (`blast_parser.pl -a` layout: one tab-separated line per hit, the line ending in a tab, then
   the aligned query and hit sequences). Keep the tab characters.

`p1.faa`
```
>q	b1	33.5	10	10	10	10	10	10	q:1-10 h:1-10	
WWWWWAAAAA
WWWWWAAAAA
>q	b2	33.5	10	10	10	10	10	10	q:1-10 h:1-10	
WWWWWAAAAA
WWWWWAAAAA
```

`p2.faa`
```
>q	b1	33.5	10	10	10	10	10	10	q:1-10 h:1-10	
WWWWWAAAAA
WWWWWAAAAA
>q	b2	32.0	10	10	10	10	10	10	q:1-10 h:1-10	
WWWWWAAAAA
WWWWWGAAAA
```

2. Run `java -jar seqstat.jar -m BLOSUM62 -n 100000 -i p1.faa > p1.bs`, the same for `p2.faa`, a few times each.
3. Return the `.bs` files. The fifth field of the first line is the value `inparanoid.pl` uses. Compare:

| Reading | P1 | P2 |
|---------|----|----|
| joint, strictly greater | 0.000 | 0.651 |
| joint, ties half | 0.500 | 0.826 |
| joint, ties counted for B1 | 1.000 | 1.000 |
| independent, strictly greater | 0.412 | 0.565 |
| independent, ties half | 0.500 | 0.594 |
| independent, ties counted for B1 | 0.588 | 0.624 |

4. If a row matches both, the next session adds one probe with a gap (to fix the scoring of a gap unit), then implements
   the value from the paper plus these observations, and tests it against the returned numbers. If no row matches, return
   the numbers anyway.
5. Optionally run `inparanoid.pl` with `$use_bootstrap = 1` on the proteomes of the section above and return the output, as
   an end-to-end comparison (groups, alternative ortholog, bootstrap percentages).

