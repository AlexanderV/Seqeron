# Shin "either end" numeric search

## Shin 'either end' numeric search 2026-12-25

Question: is there any published numeric definition of "without substantial pairing to either the 5' or the 3' ends" for Shin 2010 centered sites?

Verdict: NOT FOUND after 12 sources. The only numeric content is the contiguous run (>=11 WC pairs at miRNA nt 4-14 or 5-15). No threshold for end pairing exists in any readable source.

| Source | Reachable | What it says |
|---|---|---|
| Shin 2010 main text (PMC2942757, NIH-MS full text via NCBI efetch) | yes | Results: "at least 11 nucleotides of contiguous Watson-Crick base pairing to the center region of the miRNA at either nucleotides 4-14 or 5-15, without substantial pairing to either the 5' or the 3' ends of the miRNA". Abstract/Intro: "lacks both perfect seed pairing and 3'-compensatory pairing". Discussion: "there is potential overlap between a few extended centered sites and a few 3'-compensatory sites ... such overlap with previously known site types is very rare", i.e. the paper itself tolerates extra flanking pairing. Fig 1E legend: "centered sites had 11 contiguous Watson-Crick pairs to miRNA positions 4-14 or 5-15". Experimental Procedures defer to the Supplemental Text. No number for "substantial". |
| Shin 2010 supplement NIHMS218914 | text read earlier by lead | No number (per lead). Fig S1C/D: near-perfect 11-mers (single mismatch/wobble) and perfect 9/10-mers not significantly repressed. |
| Agarwal 2015 eLife 05005 (PMC4532895) | yes | Only: "centered sites, which have 11-12 contiguous Watson-Crick pairs to the center of the miRNA"; "Effective non-canonical site types, that is, 3'-compensatory and centered sites, were also predicted." No rule, no threshold. |
| McGeary 2019 Science (PMC7051167) main text | yes | "this pairing begins at miRNA positions 3 or 4 and extends 11-12 nt through the center"; "the 11-nt sites that satisfied the criteria for annotation as centered sites" - criteria are in the Supplementary Materials PDF (NIHMS1065638), which was not reachable (403/captcha). |
| McGeary 2019 code (smcgeary/agorbns, raw GitHub) | partly | Site list "centered11" is named in the makefile and RBNS_methods.py (SiteList reads files from AssignSiteTypes/site_categories/); the list files themselves returned 404, so no end rule seen. |
| McGeary 2022 eLife 69803 (PMC8940178) | yes | No centered-site definition; only 3'-pairing architectures (length/offset). |
| Bartel 2018 Cell "Metazoan MicroRNAs" (PMC6091663) | yes | No centered-site definition; 3'-compensatory described qualitatively ("less than 1%"). |
| Bartel 2009 Genome Res/Cell (PMC3794896) | yes | 3'-compensatory: "pairing centered on miRNA nucleotides 13-17 extends to at least 9 contiguous Watson-Crick pairs" (about 3'-compensatory, not a centered-site end rule). |
| Chi 2009 Nature HITS-CLIP (PMC2733940) | yes | No mention of centered sites. |
| Helwak 2013 CLASH (PMC3650559) | yes | Only restates: "11 consecutive Watson-Crick base pairs ... positions 4-14 or 5-15". |
| Moore 2015 Nat Commun (PMC4674787) | yes | Cites Shin only in references; no definition. |
| Chipman and Pasquinelli 2019 (PMC7083087) | partly (about 30k chars) | No centered text retrieved. |
| Grimson 2007 (PMC3800283) | abstract only | Not usable for this question. |
| TargetScan 7/8 pages and release notes | no | Anubis access-denied page. Earlier work: targetscan_70.pl has no centered code. |
| Khorshid 2013, STarMir, seedVicious, miRDB, RNA22 | not opened or no rule | Earlier worker notes found no centered rule; no tool implementing a numeric end criterion was found. |

Conclusion: keep the library rule (>=11 contiguous WC at 4-14/5-15 or 4-15 run, no perfect seed, not 3'-compensatory). Any numeric end limit would be an unsourced choice.
