# Structural Variant Detection (Paired-End Mapping Signatures)

| Field | Value |
|-------|-------|
| Algorithm Group | StructuralVar |
| Test Unit ID | SV-DETECT-001 |
| Related Projects | Seqeron.Genomics.Annotation |
| Implementation Status | Implemented (BreakDancerMax port; see 5.4) |
| Last Reviewed | 2026-12-26 |

## 1. Overview

Calls structural variants (SVs) from paired-end mappings with the BreakDancerMax algorithm [2], using the
paired-end mapping signatures of [1]. The same class also merges, filters, annotates and genotypes SV calls
with published rules (bedtools/SURVIVOR [7][8], Ensembl VEP [9], SVTyper [10]).

## 2. Scientific / Formal Basis

### 2.1 Signatures

Mates are first ordered by (chromosome, position), so the listing order of the two mates does not matter. For a
forward-reverse (FR) library with insert size mean mu, s.d. sigma and cutoff c, the first matching rule wins:

| Signature | Type | BreakDancer class |
|-----------|------|-------------------|
| different chromosomes | Translocation | CTX |
| same strand | Inversion | FF / RR (reported INV) |
| leftmost mate on '-' (everted) | Duplication (tandem) [5][6] | RF (reported ITX) |
| abs(insert size) > mu + c*sigma | Deletion | large insert |
| abs(insert size) < mu - c*sigma | Insertion | small insert |
| otherwise | concordant | normal |

A mate-pair (outward-facing) library inverts the strand expected on the leftmost mate [5].

### 2.2 Region graph and score

1. Both mates of every anomalous pair are sorted; a new region starts when the chromosome changes or the gap to
   the previous anomalous read exceeds the window d. A region is kept if its length exceeds -s (7) and its
   sequence coverage is at most 1000x.
2. d = max(mu - 2*readLength, 50), lowered to (covered reference length / number of insert-size-anomalous reads),
   or to 50 when there are none.
3. Regions (or one region with itself) joined by at least r pairs form a candidate. Its type is the majority
   signature, which must itself have r pairs.
4. lambda = (total size of the joined regions) x (reads of that signature in the library / covered reference
   length); logP = ln P(X > k), X ~ Poisson(lambda), k = supporting pairs; Q = min(99, round(-10*logP/ln 10)).
   With several libraries the per-library logP are added, or combined with Fisher's method.
5. Calls with Q > -y (30) are reported.

Size estimate (column 8 of BreakDancer) = mean abs(insert size) of the supporting pairs - library mean.

### 2.3 Read filter, library columns, allele frequency

- Mapping quality (-q 35, per library `map:` / `mapqual:`): a mate is used only when its quality (the `AM` tag, else
  MAPQ) is greater than the threshold. A pair with one usable mate still marks its region but never links two regions;
  only the usable mate counts in the score background.
- -t: only pairs with mates on different chromosomes are read; the window is then 50 (no insert-size-anomalous read).
- Copy number (two-region calls): `2 * n / (D * L)`, where `n` = reads of concordant pairs after the first region up
  to the second (intervening regions included), `D` = (such reads of the library or BAM file) / (covered reference
  length), `L` = distance between the unpadded coordinates; single precision. Keys are BAM files (default) or
  libraries (-a; `D` = 1e-6 for a library without such reads).
- Allele frequency (-h): `1 - (sum of copy numbers) / (2 * number of keys with a copy number)`, not clamped.

## 3. Contract

### 3.1 `DetectSVs` parameters

| Name | Default | Description |
|------|---------|-------------|
| readPairs | required | (ReadId, Chr1, Pos1, Strand1, Chr2, Pos2, Strand2, InsertSize); ALL mapped pairs of the library, concordant ones included (they set the background) |
| expectedInsertSize / insertSizeStdDev | 400 / 50 | mu, sigma |
| cutoffSd | 3 | c (-c) |
| clusterDistance | null | window d; null derives it (2.2) |
| minSupport | 2 | r (-r) |
| minScore | 30 | -y; negative keeps all |
| readLength | 0 | used by d, the coverage filter and coordinate padding; 0 if unknown |
| coveredReferenceLength | null | null derives sum over chromosomes of (last - first read); supply it for subsets |
| minRegionLength | 7 | -s |
| matePairLibrary | false | outward-facing library |
| mappingQualities | null | (mate 1, mate 2) quality per read pair; null = no filter |
| minMappingQuality | 35 | -q; a library may override it (`MinMappingQuality`) |
| transchromosomalOnly | false | -t |

The overload taking `IReadOnlyList<PairedEndLibrary>` analyses several libraries jointly (`useFisher` = -f,
`perLibraryCopyNumber` = -a). `PairedEndLibrary` carries `Name`, `BamFile`, `MappingQualities` and
`MinMappingQuality`. Names must be unique and the quality list as long as the read pairs (`ArgumentException`).
The MCP tool `detect_svs` exposes this overload.

`ClusterDiscordantPairs` runs the same algorithm on discordant pairs only; because the background is then
unknown unless `coveredReferenceLength` is given, its default `minScore` is -1 (no score filter). Its
`clusterDistance` default is null: the window d of 2.2, as in `DetectSVs`.

`FindDiscordantPairs` flags by the signatures of 2.1 (mu +/- c*sigma). The optional `maxInsertSize` (default null)
additionally returns pairs with a larger span. It is a caller policy with no published value: BreakDancer `-m`
(maximum SV size, default 1000000000) does the opposite and discards such reads.

### 3.2 Output

`Start`/`End` are the facing edges of the two regions (the breakpoints lie between/within them), in input
coordinates. `Chromosome2` is set for translocations. `Length` = abs(size estimate) for DEL/INS, End - Start for
DUP/INV, 0 for translocations. `SupportingReads` = pairs of the reported signature; `Quality` = Q;
`SizeEstimate` = column 8.

`Libraries` lists, per BAM file or library, the supporting pairs of the reported signature and the copy number
(null = BreakDancer "NA"); `AlleleFrequency` as in 2.3. Both copy number and allele frequency are null for
translocations, interchromosomal calls, single-region calls and when no concordant read lies between the regions.

### 3.3 Post-processing

| Method | Rule |
|--------|------|
| `MergeOverlappingSVs` | same type and chromosomes; reciprocal overlap >= `overlapFraction` with the group seed on closed intervals [7]; translocations (breakend order ignored) when both breakends are within 1000 bp [8]; `overlapFraction` in (0, 1]; merged `Length` follows the median-start member (SURVIVOR `SVLEN`): coordinate-derived lengths are recomputed over the union, size estimates and inserted lengths are kept [8] |
| `FilterSVs` | quality, support (both off by default: scales differ between callers), length bounds (default minimum 50 bp [Alkan et al. 2011], no maximum: SURVIVOR `filter` likewise lets the user disable the maximum size); translocations are exempt from length bounds [8] |
| `AnnotateSVs` | VEP SV predicates per transcript (strand, exons, CDS): transcript_ablation / amplification, feature_truncation / elongation, frameshift, inframe_deletion, start_lost, stop_lost, coding_sequence, UTR, non_coding_transcript_exon, intron, polypyrimidine tract, upstream / downstream (5 kb), intergenic; no splice donor / acceptor terms (VEP restricts them to sequence variants); VEP's start_retained_variant, printed for every SV over the start codon, is not reported; exon-only gene tuples are non-coding forward-strand transcripts; IMPACT of the most severe term [9]. Pathogenicity and population frequency are not assessed (`false`, 0) |
| `GenotypeSV` | SVTyper `bayes_gt`: alt-read probability (0.001, 0.5, 0.9), duplications (0.01, 0.2, 1/3); GQ = min(200, floor(10*(best - second log10 likelihood))) [10] |

### 3.4 Validation

Null input throws `ArgumentNullException`; negative `readLength` or read counts throw
`ArgumentOutOfRangeException`. Empty input yields an empty result.

## 4. Complexity

`FindDiscordantPairs` O(n); `DetectSVs` O(n log n) sort plus region linking; post-processing O(n log n + n*g).

## 5. Implementation Notes

### 5.1 Location

[StructuralVariantAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs).
No substring search is performed, so the suffix tree is not applicable.

### 5.2 Cross-check

Calls (position, type, size, score, support) were compared with BreakDancerMax built from genome/breakdancer
sources on randomized scenarios (single and two libraries, with and without Fisher): identical with the
deviations of 5.4 applied to the reference build. The columns, the quality filter, `AM`, per-library `mapqual:`, -a,
-h and -t were compared on BAM files (1-3 libraries in 1-3 BAM files, `-b 1000000`): 3,000 randomized scenarios,
11,841 calls; 2,998 scenarios identical (copy number and allele frequency to the printed precision), 2 differ only
by deviation 7. Reads equal in position and strand in different BAM files were removed from that set (deviation 6).

### 5.4 Deviations from BreakDancerMax

| # | Deviation | Effect |
|---|-----------|--------|
| 1 | Coordinate padding uses the given read length (BreakDancer: longest read of the last region, 0 if it has one read) | Start may differ by the read length |
| 2 | Reverse-reverse pairs are counted with forward-forward in the score background (BreakDancer merges them for support only) | inversion scores |
| 3 | Mates at identical positions are read as FR | rare INS/ITX difference |
| 4 | One pass over all regions (BreakDancer flushes every -b 100 regions) | memory only |
| 5 | `-m` (maximum SV size, default 1e9), `-o` (one chromosome), `-d` / `-g` (FASTQ / BED dumps) not offered | not reported |
| 6 | Proper reads are those of pairs without an anomalous signature (BreakDancer: SAM flag 0x2). A proper and an anomalous read equal in position and strand: the anomalous read is taken first (BreakDancer: file order; unspecified between BAM files) | copy number by one read |
| 7 | No copy number or allele frequency for translocations or interchromosomal calls (BreakDancer prints "NA" copy numbers for CTX but a `-h` number, and numbers across two chromosomes for other types) | null |

## 6. Edge Cases and Limitations

| Case | Behaviour |
|------|-----------|
| abs(insert) exactly mu +/- c*sigma | concordant |
| pairs with identical coordinates only | zero-length regions, discarded by -s |
| toy input without concordant background | lambda is high, score low; supply `coveredReferenceLength` |
| single pair, mates farther apart than d | two one-read regions, discarded |

Insertions longer than the fragment give no span signature, no inserted sequence is recovered and
breakpoints are approximate [1].

## 7. Worked Example

```csharp
var pairs = new[]
{
    ("r1","chr1",1000,'+',"chr1",6000,'-',5000),
    ("r2","chr1",1010,'+',"chr1",6010,'-',5000),
    ("r3","chr1",1020,'+',"chr1",6020,'-',5000),
};
var sv = StructuralVariantAnalyzer.DetectSVs(pairs).Single();
// Deletion, Start 1020, End 6000, Length 4600 (5000 - 400), SupportingReads 3
```

### 7.3 Related

- Tests: [StructuralVariantAnalyzer_DetectSVs_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/StructuralVariantAnalyzer_DetectSVs_Tests.cs)
- Evidence: [SV-DETECT-001-Evidence.md](../../../docs/Evidence/SV-DETECT-001-Evidence.md)

## 8. References

1. Medvedev P, Stanciu M, Brudno M. 2009. Computational methods for discovering structural variation with next-generation sequencing. Nature Methods 6(11s):S13–S20. https://doi.org/10.1038/nmeth.1374
2. Chen K, Wallis JW, McLellan MD, et al. 2009. BreakDancer: an algorithm for high-resolution mapping of genomic structural variation. Nature Methods 6:677–681. https://doi.org/10.1038/nmeth.1363 (distribution README: https://raw.githubusercontent.com/genome/breakdancer/master/README)
3. Fan X, Abbott TE, Larson D, Chen K. 2014. BreakDancer: Identification of Genomic Structural Variation from Paired-End Read Mapping. Curr Protoc Bioinformatics 45:15.6.1–15.6.11. https://pmc.ncbi.nlm.nih.gov/articles/PMC3661775/
4. Kennedy A. 2012. Forward and reverse reads in paired-end sequencing (SAM proper-pair FLAG 0x02; BWA FR convention; "RF, FF or RR … that's a problem"). https://www.cureffi.org/2012/12/19/forward-and-reverse-reads-in-paired-end-sequencing/
5. Rausch T, Zichner T, Schlattl A, et al. 2012. DELLY: structural variant discovery by integrated paired-end and split-read analysis. Bioinformatics 28(18):i333–i339. https://doi.org/10.1093/bioinformatics/bts378 (deletion = default orientation, far span; tandem duplication = mates with swapped relative order keeping default strands, i.e. RF/everted)
6. Kumar S, Razzaq SK, Vo AD, et al. 2020. SVXplorer: a three-tier approach to identification of structural variants. PLoS Comput Biol 16(4):e1007737. https://doi.org/10.1371/journal.pcbi.1007737 (FR cluster ⇒ deletion candidate; RF cluster ⇒ tandem-duplication candidate; FF/RR ⇒ inversion)
7. Quinlan AR, Hall IM. 2010. BEDTools. Bioinformatics 26:841-842 (`intersect -f -r`).
8. Jeffares DC et al. 2017. SURVIVOR. Nat Commun 8:14061; sources https://github.com/fritzsedlazeck/SURVIVOR
9. Ensembl ensembl-variation release/112, `Constants.pm`, `VariationEffect.pm`.
10. Chiang C et al. 2015. SpeedSeq / SVTyper. Nat Methods 12:966-968; https://github.com/hall-lab/svtyper

