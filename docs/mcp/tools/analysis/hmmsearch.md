# hmmsearch

Search protein sequences with HMMER3 profile HMMs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `hmmsearch` |
| **Method ID** | `Plan7ProfileHmm.HmmSearch` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Runs the `hmmsearch` program of HMMER 3.4 on text you supply: one or more profiles (a Pfam entry, or your own `hmmbuild`
output) against a set of protein sequences. Options and defaults are those of the program. Scores, E-values and envelopes agree
with it as printed on the test set of 69 proteins and three Pfam profiles.

- Use `cutoff: "ga"` with Pfam profiles: these are the curated cutoffs that define the family.
- A sequence or domain is *reported* when it passes the reporting thresholds and *included* (`!` in the program output) when it
  passes the stricter inclusion thresholds. Domains that are not reported are only counted, in `unreportedDomains`.
- E-values depend on the number of targets. Set `z` to compare searches of different sets.
- Coordinates are **1-based inclusive**, as HMMER prints them. The envelope is where the domain lies, the alignment the part
  aligned with confidence.
- Characters other than letters and `*` in a target score as background; `hmmsearch` itself rejects such a file.

## Core Documentation Reference

- Source: [Plan7ProfileHmm.HmmSearch.cs#L65](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/Plan7ProfileHmm.HmmSearch.cs#L65)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `hmmText` | string | Yes | Text of a HMMER3 ASCII profile file (formats 3/a to 3/f, amino acids, with `STATS LOCAL` lines); may hold several profiles, each ending with `//` |
| `targets` | array | Yes | Protein sequences to search: `{ name, sequence }` |
| `cutoff` | string | No | `none` (default), `ga`, `tc` or `nc` (`--cut_ga`, `--cut_tc`, `--cut_nc`): the bit cutoffs of the profile replace all E-value and score thresholds |
| `maxEValue` | number | No | Highest E-value of a reported sequence (`-E`, default 10) |
| `minScore` | number | No | Lowest bit score of a reported sequence (`-T`); replaces `maxEValue` |
| `maxDomainEValue` | number | No | Highest conditional E-value of a reported domain (`--domE`, default 10) |
| `minDomainScore` | number | No | Lowest bit score of a reported domain (`--domT`); replaces `maxDomainEValue` |
| `inclusionEValue` | number | No | Highest E-value of an included sequence (`--incE`, default 0.01) |
| `inclusionScore` | number | No | Lowest bit score of an included sequence (`--incT`); replaces `inclusionEValue` |
| `inclusionDomainEValue` | number | No | Highest conditional E-value of an included domain (`--incdomE`, default 0.01) |
| `inclusionDomainScore` | number | No | Lowest bit score of an included domain (`--incdomT`); replaces `inclusionDomainEValue` |
| `z` | number | No | Database size for the E-values (`-Z`). Default: number of targets |
| `domZ` | number | No | Domain search space for the conditional E-values (`--domZ`). Default: number of reported sequences |
| `noFilters` | boolean | No | Switch off all acceleration filters (`--max`): slower, finds a few more weak hits (default false) |
| `f1` | number | No | P-value limit of the MSV filter (`--F1`, default 0.02) |
| `f2` | number | No | P-value limit of the Viterbi filter (`--F2`, default 0.001) |
| `f3` | number | No | P-value limit of the Forward filter (`--F3`, default 0.00001) |
| `biasFilter` | boolean | No | Composition bias filter (default true; false = `--nobias`) |
| `null2` | boolean | No | Score correction for biased composition (default true; false = `--nonull2`) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `profiles` | array | One entry per profile, in file order: `{ name, accession, description, length, z, domZ, hits }`; `z` and `domZ` are the search-space sizes used |
| `profiles[].hits` | array | Reported sequences, best first: `{ name, eValue, score, bias, included, domains, unreportedDomains }` |
| `profiles[].hits[].domains` | array | Reported domains in sequence order: `{ envelopeFrom, envelopeTo, alignmentFrom, alignmentTo, hmmFrom, hmmTo, score, bias, conditionalEValue, independentEValue, included, statePath, alignedTarget }`. `statePath` has M, I or D per alignment column; `alignedTarget` the residue (lower case for I, `-` for D) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Profile text cannot be null or empty |
| 1002 | At least one target sequence is required |
| 1003 | Target sequences cannot be null or empty |
| 1004 | Cutoff must be 'none', 'ga', 'tc' or 'nc' |
| 1005 | E-value limits, z and domZ must be greater than 0 |
| 1006 | The text is not a valid HMMER3 amino-acid profile |
| 1007 | The profile has no `STATS LOCAL` lines, or not the requested cutoff line |
| 1008 | Score thresholds and `f1`/`f2`/`f3` must be numbers (NaN is rejected) |

## Examples

### Example 1: Pfam SH3 against two sequences

**User Prompt:**
> Which of these sequences has an SH3 domain?

**Expected Tool Call:**
```json
{
  "tool": "hmmsearch",
  "arguments": { "hmmText": "HMMER3/f [3.3 | Nov 2019]\nNAME  SH3_1\n...\n//\n", "targets": [{ "name": "SRC_SH3", "sequence": "TFVALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLSTGQTGYIPSNYVAP" }, { "name": "polyA", "sequence": "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA" }], "cutoff": "ga" }
}
```

**Response:**
```json
{
  "profiles": [
    {
      "name": "SH3_1",
      "accession": "PF00018.35",
      "description": "SH3 domain",
      "length": 48,
      "z": 2,
      "domZ": 1,
      "hits": [
        {
          "name": "SRC_SH3",
          "eValue": 2.6208356961333098e-23,
          "score": 68.68416595458984,
          "bias": 0.025569327136545854,
          "included": true,
          "domains": [
            {
              "envelopeFrom": 3,
              "envelopeTo": 50,
              "alignmentFrom": 3,
              "alignmentTo": 50,
              "hmmFrom": 1,
              "hmmTo": 48,
              "score": 68.54069519042969,
              "bias": 0.025569327136545854,
              "conditionalEValue": 1.452860732937177e-23,
              "independentEValue": 2.905721465874354e-23,
              "included": true,
              "statePath": "MMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMM",
              "alignedTarget": "VALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLSTGQTGYIPS"
            }
          ],
          "unreportedDomains": 0
        }
      ]
    }
  ]
}
```
`hmmText` is the complete profile file; it is shortened here.

### Example 2: No hit

**User Prompt:**
> Does poly-alanine match the SH3 profile?

**Expected Tool Call:**
```json
{
  "tool": "hmmsearch",
  "arguments": { "hmmText": "HMMER3/f [3.3 | Nov 2019]\nNAME  SH3_1\n...\n//\n", "targets": [{ "name": "polyA", "sequence": "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA" }] }
}
```

**Response:**
```json
{ "profiles": [{ "name": "SH3_1", "accession": "PF00018.35", "description": "SH3 domain", "length": 48, "z": 1, "domZ": 0, "hits": [] }] }
```

## Performance

- **Time Complexity:** O(T · n · M) for T targets of length n and a profile of length M; most targets stop at the first filter unless `noFilters` is set.
- **Space Complexity:** O(n · M).

## See Also

- [find_protein_domains_hmm](find_protein_domains_hmm.md) — the bundled SH3, PDZ and WD40 profiles
- [find_protein_domains](find_protein_domains.md) — PROSITE patterns
