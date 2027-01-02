# find_spliced_protein_hits

Aligns one protein marker to an assembly with splicing (miniprot model): tblastn-style seed hits (E-value <= seedMaxEValue) define genomic windows on either strand; the window is aligned by a local spliced dynamic programme with BLOSUM62 matches (search = miniprot instead runs miniprot's own mp_align: anchor-gap global DP and X-drop 5'/3' extension of the nasw kernel, ranked by dp_max, with optional --spsc splice scores), affine protein gaps (11 + k), codon deletions, frameshifts (23) and introns in phase 0, 1 and 2 (intron open 29 + donor/acceptor penalties by signal: GT..AG 0, GT weak context 8, GC donor 15, AT..AC 21, other 30). Returns per locus the exon list (0-based inclusive contig coordinates and marker residue ranges), the intron signals (e.g. GT-AG), score, identity and marker coverage, and the miniprot stop accounting: stopCodons (n_stop, in-frame stop codons in match columns, deleted codons and joined codons of split residues; > 0 = frame-disrupted / pseudogene-like), exonStopCodons (per exon), distStop (dist_stop: nucleotides from the alignment end to the nearest in-frame stop downstream within the window, -1 none) and terminalStop (the stop_codon feature: the 3 nt after the last exon, present when the alignment reaches the marker end and the next codon is a stop, else null). compleasm ignores stops, so they do not change the completeness classification.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_spliced_protein_hits` |
| **Method ID** | `GenomeAssemblyAnalyzer.FindSplicedProteinHits` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Aligns one protein marker to an assembly with splicing (miniprot model): tblastn-style seed hits (E-value <= seedMaxEValue) define genomic windows on either strand; the window is aligned by a local spliced dynamic programme with BLOSUM62 matches (search = miniprot instead runs miniprot's own mp_align: anchor-gap global DP and X-drop 5'/3' extension of the nasw kernel, ranked by dp_max, with optional --spsc splice scores), affine protein gaps (11 + k), codon deletions, frameshifts (23) and introns in phase 0, 1 and 2 (intron open 29 + donor/acceptor penalties by signal: GT..AG 0, GT weak context 8, GC donor 15, AT..AC 21, other 30). Returns per locus the exon list (0-based inclusive contig coordinates and marker residue ranges), the intron signals (e.g. GT-AG), score, identity and marker coverage, and the miniprot stop accounting: stopCodons (n_stop, in-frame stop codons in match columns, deleted codons and joined codons of split residues; > 0 = frame-disrupted / pseudogene-like), exonStopCodons (per exon), distStop (dist_stop: nucleotides from the alignment end to the nearest in-frame stop downstream within the window, -1 none) and terminalStop (the stop_codon feature: the 3 nt after the last exon, present when the alignment reaches the marker end and the next codon is a stop, else null). compleasm ignores stops, so they do not change the completeness classification.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs#L500](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs#L500)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `markerSequence` | string | Yes | Marker protein sequence (amino-acid letters, non-empty). |
| `assembly` | array<object> | Yes | Assembled nucleotide sequences (id, sequence). |
| `minIntron` | integer | No | Minimum intron length (default 30; at least 4). |
| `maxIntron` | integer | No | Maximum intron length for window sizing (default 10000; at least minIntron). |
| `seedMaxEValue` | number | No | E-value cut-off of the seed hits (> 0; default 1e-3). |
| `geneticCode` | integer | No | NCBI genetic code (translation table) number of the spliced codon scoring and seed translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange. |
| `search` | string | No | Search layer: 'seeds' (default; tblastn-style seeds) or 'miniprot' (miniprot's own sketch index, anchor chaining, region refinement and alignment window; seedMaxEValue and maxIntron are then unused, miniprotMaxIntron applies). |
| `miniprotKmer` | integer | No | miniprot -k: k-mer size of the index (default 6; miniprot search only). |
| `miniprotModBit` | integer | No | miniprot -M: modimizer bits, sample rate 1/2^M (default 1; miniprot search only). |
| `miniprotBlockBits` | integer | No | miniprot -b: bits per block (default 8; miniprot search only). |
| `miniprotMinOrfLength` | integer | No | miniprot -L: minimum ORF length to index, in codons (default 30; miniprot search only). |
| `miniprotMaxIntron` | integer | No | miniprot -G: maximum intron size (default 200000; miniprot search only). |
| `miniprotKmer2` | integer | No | miniprot -l: k-mer size of the refinement round (default 5; miniprot search only). |
| `miniprotOutSimilarity` | number | No | miniprot --outs: output hits must score at least this fraction of the best (default 0.99; miniprot search only). |
| `miniprotGapOpen` | integer | No | miniprot -O: gap open of the alignment kernel (default 11; miniprot search only). |
| `miniprotGapExtend` | integer | No | miniprot -E: gap extension (default 1; miniprot search only). |
| `miniprotIntronOpen` | integer | No | miniprot -J: intron open penalty (default 29, +10 with spliceScores unless given; miniprot search only). |
| `miniprotIntronOpenEnd` | integer | No | miniprot --J2: intron open penalty of the 5'/3' end re-extension (default 19; miniprot search only). |
| `miniprotFrameshift` | integer | No | miniprot -F: frameshift penalty, also the stop-codon score of the matrix (default 23; miniprot search only). |
| `miniprotXDrop` | integer | No | miniprot --xdrop: X-drop of the 5'/3' extensions (default 100; miniprot search only). |
| `miniprotEndBonus` | integer | No | miniprot -B: bonus for an extension that reaches the protein end (default 5; miniprot search only). |
| `miniprotSpliceModel` | integer | No | miniprot -j: splice-signal model, 0 none, 1 generic (default), 2 mammal (miniprot search only). |
| `spliceScores` | array<object> | No | miniprot --spsc: external splice-site scores (contig, 0-based position, strand '+'/'-', type 'D'/'A', score); null = none (miniprot search only). |
| `miniprotNoSplicing` | boolean | No | miniprot -S: no splicing (non-spliced chaining, no pre-chaining; -G 1000 -e 1000 -J 10000 --J2 10000). A miniprotMaxIntron other than 200000 and an explicit miniprotIntronOpen / miniprotIntronOpenEnd override it as options after -S do (miniprot search only). (default: false) |
| `miniprotDebugAlignFilterOff` | boolean | No | miniprot --dbg-aflt: debugging flag of mp_align, no seed filter and one global DP over the whole region instead of patching the gaps between anchors (miniprot search only). (default: false) |
| `miniprotMaxOccurrence` | integer | No | miniprot -c: maximum occurrence of an indexed k-mer used as a seed (default 20000; miniprot search only). |
| `miniprotMaxGap` | integer | No | miniprot -g: maximum gap on the protein in residues (default 1000; miniprot search only). |
| `miniprotMaxExtension` | integer | No | miniprot -e: maximum extension at the ends (omit for 10000, 1000 with miniprotNoSplicing; miniprot search only). |
| `miniprotMinChainCount` | integer | No | miniprot -n: minimum anchors per chain (default 3; miniprot search only). |
| `miniprotMinChainScore` | integer | No | miniprot -m: minimum chain score (default 0; miniprot search only). |
| `miniprotMaxChainSkip` | integer | No | miniprot --max-skip: chaining predecessors skipped before stopping (default 25; miniprot search only). |
| `miniprotChainLogCoefficient` | number | No | miniprot -w: weight of the log gap penalty of chaining (default 0.75; miniprot search only). |
| `miniprotPrimaryRatio` | number | No | miniprot -p: a secondary hit must score at least this fraction of its primary (default 0.7; miniprot search only). |
| `miniprotMaxSecondary` | integer | No | miniprot -N: secondary hits kept (default 30; miniprot search only). |
| `miniprotOutCoverage` | number | No | miniprot --outc: minimum fraction of the protein an output hit covers (default 0.1; miniprot search only). |
| `miniprotOutCount` | integer | No | miniprot --outn: maximum number of output hits (default 1000; miniprot search only). |
| `miniprotSpliceScale` | number | No | miniprot -C: weight of the splice-signal scores (default 1; miniprot search only). |
| `miniprotIntronExtensionCoefficient` | number | No | miniprot --ie-coef: coefficient of the log(extension) intron penalty of the end extensions (default 0.5; miniprot search only). |
| `miniprotPreChain` | boolean | No | false = miniprot --no-pre-chain (default true; miniprot search only). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array<object> | Per locus: `hit`, `score`, `exons`, `introns`, `frameshifts` and the miniprot stop accounting `stopCodons` (n_stop), `distStop` (dist_stop, -1 none), `terminalStop` (stop_codon feature or null), `exonStopCodons` (per exon n_stop). Spliced alignments have no BLAST statistics: `hit.bitScore` and `hit.eValue` are the string `"NaN"`. |

## miniprot search layer (R4-WP10b)

`search = miniprot` replaces the tblastn seeding by miniprot's search layer (`mp_idx_build` sketch index, `mp_map` anchors, pre-chain and chain, regions, `mp_refine_reg`, the `mp_align` window) and applies miniprot's hit selection (`-p`, `-N`, `--outs`, `--outc`) to the alignment scores; hits are returned by decreasing score. See `map_miniprot_protein` for the intermediate stages and the algorithm document section 6.5 for the verification (oracle `miniprot_index_oracle.py`, 150 map cases + 120 selection sets).

## miniprot alignment kernel (R4-WP14, F650-F653)

With `search = miniprot` every region is aligned exactly as `mp_align` does (lh3/miniprot `align.c`, `nasw-sse.c`): `mp_filter_seed` keeps the anchors of tight chain blocks, the 5' end is extended with the X-drop kernel `ns_global_gs16b` (`NS_F_EXT_LEFT`, reversed sequences, the log-length intron-extension penalty `--ie-coef`, end bonus `-B`) and, when the extension stops short of the protein start inside `max_ext`, repeated with the lower end intron penalty `--J2`; the gaps between kept anchors are aligned globally (`-O -E -J -F`, splice-signal model `-j`, optional `--spsc` scores through `ss[]`, `ns_fix_tiny_UV`); the 3' end is extended the same way. The hit then carries `dpMax` (`dp_max` of `mp_extra_cal`: substitution scores minus gap and frameshift penalties, no intron or splice terms), the key of miniprot's `mp_sort_reg`, `mp_select_sub`, `mp_select_multi_exon` and `--outs`; `score` is `dp_score` (with intron and splice terms). A region for which the binary would abort (a failed assert in an extension that finds no cell) is dropped. Oracle `miniprot_align_oracle.py` (independent numpy int16-lane transcription of the SSE2 kernel): 140 kernel cases and 140 `mp_align` cases equal.

## Stop accounting (R3-WP6b)

Ported from lh3/miniprot `align.c` (`mp_extra_cal`: `n_stop` counts in-frame stop codons in M columns, D columns and joined phase-1/2 codons; `mp_extra_stop`: `dist_stop`) and `format.c` (`mp_write_gff`: `has_stop = qe == qlen && dist_stop == 0` emits a `stop_codon` feature after the last CDS). compleasm (`compleasm.py` v0.2.6) ignores stops (it parses Identity, Positive and frameshifts), so classification is unchanged. Oracle: `tools/review/oracles/B10/spliced_protein_oracle.py` (stops mode, 48 genes).

## Errors

| Code | Message |
|------|---------|
| 1001 | Marker sequence cannot be null |
| 1002 | Assembly cannot be null |
| 1003 | Minimum intron length must be at least 4 |
| 1004 | Maximum intron length cannot be below the minimum |
| 1005 | Seed E-value cut-off must be positive |
| 1006 | Search must be 'seeds' or 'miniprot' |

## Examples

### Example 1: Gene with one GT-AG intron

**Tool Call:**
```json
{
  "tool": "find_spliced_protein_hits",
  "arguments": {
    "markerSequence": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLY",
    "assembly": [
      {
        "id": "scaf",
        "sequence": "ACGTTGCAATGAAAACTGCTTATATTGCTAAACAGCGTCAGATTTCTTTTGTTAAATCTCATTTTTCTCGTCAGCTGGAAGAACGTCTGGGTCTGATTGAAGTTCAGGCTCCTATTCTGTCTCGTGTTGGTGATGGTACTCAGGATAATCTGTCTGGTGTAAGTATGCATGCATGCATTTCTCTTTCTCTTTCCAGGCTGAAAAAGCTGTTCAGGTTAAAGTTAAAGCTCTGCCTGATGCTCAGTTTGAAGTTGTTCATTCTCTGGCTAAATGGAAACGTCAGACTCTGGGTCAGCATGATTTTTCTGCTGGTGAAGGTCTGTATTTGACCAG"
      }
    ]
  }
}
```

**Response:**
```json
{
  "items": [
    {
      "hit": {
        "sequenceId": "scaf",
        "strand": "+",
        "start": 8,
        "end": 324,
        "markerStart": 0,
        "markerEnd": 92,
        "identity": 1,
        "coverage": 1,
        "bitScore": "NaN",
        "eValue": "NaN",
        "linkedHsps": 1
      },
      "score": 438,
      "exons": [
        {"start": 8, "end": 157, "markerStart": 0, "markerEnd": 49},
        {"start": 196, "end": 324, "markerStart": 50, "markerEnd": 92}
      ],
      "introns": ["GT-AG"],
      "frameshifts": 0,
      "stopCodons": 0,
      "distStop": -1,
      "exonStopCodons": [0, 0],
      "dpMax": 0
    }
  ]
}
```

