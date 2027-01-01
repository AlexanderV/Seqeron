# windowmasker_counts

NCBI WindowMasker unit-counts database of a genome (windowmasker -mk_counts): counts every canonical unit (both strands pooled; windows with non-ACGT bases skipped), derives t_low / t_extend / t_threshold / t_high from the distribution percentiles (-th 90,99,99.5,99.8) and writes the file in -sformat ascii (text), oascii (text hash table, -smem), binary or obinary (base64 of the bytes). Output is byte-identical to the BLAST+ 2.12.0 windowmasker. Feed ascii/oascii text to find_repetitive_regions(countsText) (windowmasker -ustat) to mask other sequences with the genome's counts. -checkdup (log-only warnings in the toolkit) and -mem do not change the counts. The toolkit has no discontiguous-pattern counts.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `windowmasker_counts` |
| **Method ID** | `GenomeAssemblyAnalyzer.GenerateWindowMaskerCounts` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

NCBI WindowMasker unit-counts database of a genome (windowmasker -mk_counts): counts every canonical unit (both strands pooled; windows with non-ACGT bases skipped), derives t_low / t_extend / t_threshold / t_high from the distribution percentiles (-th 90,99,99.5,99.8) and writes the file in -sformat ascii (text), oascii (text hash table, -smem), binary or obinary (base64 of the bytes). Output is byte-identical to the BLAST+ 2.12.0 windowmasker. Feed ascii/oascii text to find_repetitive_regions(countsText) (windowmasker -ustat) to mask other sequences with the genome's counts. -checkdup (log-only warnings in the toolkit) and -mem do not change the counts. The toolkit has no discontiguous-pattern counts. A genome with residues but no countable unit (records shorter than the unit, all N) gives the tool's table without units and with all four thresholds 0.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.WindowMaskerCounts.cs#L526](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.WindowMaskerCounts.cs#L526)
- Algorithm: [Assembly Repeat Analysis](../../../algorithms/Assembly/Assembly_Repeat_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | array | Yes | The genome (id, sequence). |
| `unitSize` | integer | No | Unit size 1..16 (-unit). Default null/0 = from the genome size: the largest k <= 15 with genomeSize / 4^k >= 5, plus one. |
| `genomeSize` | integer | No | Genome size for the unit-size rule (-genome_size); default null = total length of the sequences. |
| `lowCount` | integer | No | -t_low: store only units counted at least this often (0/null = derive from the 90th percentile in a second pass). |
| `highCount` | integer | No | -t_high: cap of the stored counts (0/null = derive from the 99.8th percentile). With lowCount also given a single pass is made. |
| `format` | string | No | Output format -sformat: ascii (default), oascii, binary, obinary. (default: ascii) |
| `smemMb` | integer | No | -smem for oascii/obinary: target size in MB of the hash table (default 512). (default: 512) |
| `metadata` | string | No | -meta: note written as the ##note: header line. |
| `lowPercentile` | number | No | Percentile of t_low (default 90). (default: 90.0) |
| `extendPercentile` | number | No | Percentile of t_extend (default 99). (default: 99.0) |
| `thresholdPercentile` | number | No | Percentile of t_threshold (default 99.5). (default: 99.5) |
| `highPercentile` | number | No | Percentile of t_high (default 99.8). (default: 99.8) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `format` | string | Format written. |
| `unitSize` | integer | Unit size. |
| `tLow` | integer | t_low. |
| `tExtend` | integer | t_extend. |
| `tThreshold` | integer | t_threshold. |
| `tHigh` | integer | t_high. |
| `unitCount` | integer | Number of stored canonical units. |
| `text` | string | File text (ascii/oascii), else null. |
| `base64` | string | Base64 of the file bytes (binary/obinary), else null. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequences cannot be null |
| 1002 | Unit size must be 1..16 / empty genome (no residues) / format must be ascii, binary, oascii or obinary |

## Examples

### Example 1: Hand case AACGTTAACGTTGGCC, unit 3

**Tool Call:**
```json
{
  "tool": "windowmasker_counts",
  "arguments": {"sequences": [{"id": "a", "sequence": "AACGTTAACGTTGGCC"}], "unitSize": 3}
}
```

**Response:**
```json
{
  "format": "ascii",
  "unitSize": 3,
  "tLow": 4,
  "tExtend": 4,
  "tThreshold": 4,
  "tHigh": 4,
  "unitCount": 2,
  "text": "##windowmasker-statistics-format-version:ascii 1.0.0\n##windowmasker-statistics-algorithm-version:1.0.0\n##parameters:unit=3 t_low=4 t_high=4\n3\n1 4\n6 4\n\n# 12 ecodes\n# 1\t8\t66.6667\n# 2\t8\t66.6667\n# 3\t8\t66.6667\n# 4\t12\t100\n# 5\t12\t100\n# 6\t12\t100\n# 7\t12\t100\n# 8\t12\t100\n# 9\t12\t100\n# 10\t12\t100\n# 11\t12\t100\n# 12\t12\t100\n# 13\t12\t100\n# 14\t12\t100\n# 15\t12\t100\n# 16\t12\t100\n# 17\t12\t100\n# 18\t12\t100\n# 19\t12\t100\n# 20\t12\t100\n# 21\t12\t100\n# 22\t12\t100\n# 23\t12\t100\n# 24\t12\t100\n# 25\t12\t100\n# 26\t12\t100\n# 27\t12\t100\n# 28\t12\t100\n# 29\t12\t100\n# 30\t12\t100\n# 31\t12\t100\n# 32\t12\t100\n# 33\t12\t100\n# 34\t12\t100\n# 35\t12\t100\n# 36\t12\t100\n# 37\t12\t100\n# 38\t12\t100\n# 39\t12\t100\n# 40\t12\t100\n# 41\t12\t100\n# 42\t12\t100\n# 43\t12\t100\n# 44\t12\t100\n# 45\t12\t100\n# 46\t12\t100\n# 47\t12\t100\n# 48\t12\t100\n# 49\t12\t100\n# 50\t12\t100\n# 51\t12\t100\n# 52\t12\t100\n# 53\t12\t100\n# 54\t12\t100\n# 55\t12\t100\n# 56\t12\t100\n# 57\t12\t100\n# 58\t12\t100\n# 59\t12\t100\n# 60\t12\t100\n# 61\t12\t100\n# 62\t12\t100\n# 63\t12\t100\n# 64\t12\t100\n# 65\t12\t100\n# 66\t12\t100\n# 67\t12\t100\n# 68\t12\t100\n# 69\t12\t100\n# 70\t12\t100\n# 71\t12\t100\n# 72\t12\t100\n# 73\t12\t100\n# 74\t12\t100\n# 75\t12\t100\n# 76\t12\t100\n# 77\t12\t100\n# 78\t12\t100\n# 79\t12\t100\n# 80\t12\t100\n# 81\t12\t100\n# 82\t12\t100\n# 83\t12\t100\n# 84\t12\t100\n# 85\t12\t100\n# 86\t12\t100\n# 87\t12\t100\n# 88\t12\t100\n# 89\t12\t100\n# 90\t12\t100\n# 91\t12\t100\n# 92\t12\t100\n# 93\t12\t100\n# 94\t12\t100\n# 95\t12\t100\n# 96\t12\t100\n# 97\t12\t100\n# 98\t12\t100\n# 99\t12\t100\n# 100\t12\t100\n# 101\t12\t100\n# 102\t12\t100\n# 103\t12\t100\n# 104\t12\t100\n# 105\t12\t100\n# 106\t12\t100\n# 107\t12\t100\n# 108\t12\t100\n# 109\t12\t100\n# 110\t12\t100\n# 111\t12\t100\n# 112\t12\t100\n# 113\t12\t100\n# 114\t12\t100\n# 115\t12\t100\n# 116\t12\t100\n# 117\t12\t100\n# 118\t12\t100\n# 119\t12\t100\n# 120\t12\t100\n# 121\t12\t100\n# 122\t12\t100\n# 123\t12\t100\n# 124\t12\t100\n# 125\t12\t100\n# 126\t12\t100\n# 127\t12\t100\n# 128\t12\t100\n# 129\t12\t100\n# 130\t12\t100\n# 131\t12\t100\n# 132\t12\t100\n# 133\t12\t100\n# 134\t12\t100\n# 135\t12\t100\n# 136\t12\t100\n# 137\t12\t100\n# 138\t12\t100\n# 139\t12\t100\n# 140\t12\t100\n# 141\t12\t100\n# 142\t12\t100\n# 143\t12\t100\n# 144\t12\t100\n# 145\t12\t100\n# 146\t12\t100\n# 147\t12\t100\n# 148\t12\t100\n# 149\t12\t100\n# 150\t12\t100\n# 151\t12\t100\n# 152\t12\t100\n# 153\t12\t100\n# 154\t12\t100\n# 155\t12\t100\n# 156\t12\t100\n# 157\t12\t100\n# 158\t12\t100\n# 159\t12\t100\n# 160\t12\t100\n# 161\t12\t100\n# 162\t12\t100\n# 163\t12\t100\n# 164\t12\t100\n# 165\t12\t100\n# 166\t12\t100\n# 167\t12\t100\n# 168\t12\t100\n# 169\t12\t100\n# 170\t12\t100\n# 171\t12\t100\n# 172\t12\t100\n# 173\t12\t100\n# 174\t12\t100\n# 175\t12\t100\n# 176\t12\t100\n# 177\t12\t100\n# 178\t12\t100\n# 179\t12\t100\n# 180\t12\t100\n# 181\t12\t100\n# 182\t12\t100\n# 183\t12\t100\n# 184\t12\t100\n# 185\t12\t100\n# 186\t12\t100\n# 187\t12\t100\n# 188\t12\t100\n# 189\t12\t100\n# 190\t12\t100\n# 191\t12\t100\n# 192\t12\t100\n# 193\t12\t100\n# 194\t12\t100\n# 195\t12\t100\n# 196\t12\t100\n# 197\t12\t100\n# 198\t12\t100\n# 199\t12\t100\n# 200\t12\t100\n# 201\t12\t100\n# 202\t12\t100\n# 203\t12\t100\n# 204\t12\t100\n# 205\t12\t100\n# 206\t12\t100\n# 207\t12\t100\n# 208\t12\t100\n# 209\t12\t100\n# 210\t12\t100\n# 211\t12\t100\n# 212\t12\t100\n# 213\t12\t100\n# 214\t12\t100\n# 215\t12\t100\n# 216\t12\t100\n# 217\t12\t100\n# 218\t12\t100\n# 219\t12\t100\n# 220\t12\t100\n# 221\t12\t100\n# 222\t12\t100\n# 223\t12\t100\n# 224\t12\t100\n# 225\t12\t100\n# 226\t12\t100\n# 227\t12\t100\n# 228\t12\t100\n# 229\t12\t100\n# 230\t12\t100\n# 231\t12\t100\n# 232\t12\t100\n# 233\t12\t100\n# 234\t12\t100\n# 235\t12\t100\n# 236\t12\t100\n# 237\t12\t100\n# 238\t12\t100\n# 239\t12\t100\n# 240\t12\t100\n# 241\t12\t100\n# 242\t12\t100\n# 243\t12\t100\n# 244\t12\t100\n# 245\t12\t100\n# 246\t12\t100\n# 247\t12\t100\n# 248\t12\t100\n# 249\t12\t100\n# 250\t12\t100\n# 251\t12\t100\n# 252\t12\t100\n# 253\t12\t100\n# 254\t12\t100\n# 255\t12\t100\n# 256\t12\t100\n# 257\t12\t100\n# 258\t12\t100\n# 259\t12\t100\n# 260\t12\t100\n# 261\t12\t100\n# 262\t12\t100\n# 263\t12\t100\n# 264\t12\t100\n# 265\t12\t100\n# 266\t12\t100\n# 267\t12\t100\n# 268\t12\t100\n# 269\t12\t100\n# 270\t12\t100\n# 271\t12\t100\n# 272\t12\t100\n# 273\t12\t100\n# 274\t12\t100\n# 275\t12\t100\n# 276\t12\t100\n# 277\t12\t100\n# 278\t12\t100\n# 279\t12\t100\n# 280\t12\t100\n# 281\t12\t100\n# 282\t12\t100\n# 283\t12\t100\n# 284\t12\t100\n# 285\t12\t100\n# 286\t12\t100\n# 287\t12\t100\n# 288\t12\t100\n# 289\t12\t100\n# 290\t12\t100\n# 291\t12\t100\n# 292\t12\t100\n# 293\t12\t100\n# 294\t12\t100\n# 295\t12\t100\n# 296\t12\t100\n# 297\t12\t100\n# 298\t12\t100\n# 299\t12\t100\n# 300\t12\t100\n# 301\t12\t100\n# 302\t12\t100\n# 303\t12\t100\n# 304\t12\t100\n# 305\t12\t100\n# 306\t12\t100\n# 307\t12\t100\n# 308\t12\t100\n# 309\t12\t100\n# 310\t12\t100\n# 311\t12\t100\n# 312\t12\t100\n# 313\t12\t100\n# 314\t12\t100\n# 315\t12\t100\n# 316\t12\t100\n# 317\t12\t100\n# 318\t12\t100\n# 319\t12\t100\n# 320\t12\t100\n# 321\t12\t100\n# 322\t12\t100\n# 323\t12\t100\n# 324\t12\t100\n# 325\t12\t100\n# 326\t12\t100\n# 327\t12\t100\n# 328\t12\t100\n# 329\t12\t100\n# 330\t12\t100\n# 331\t12\t100\n# 332\t12\t100\n# 333\t12\t100\n# 334\t12\t100\n# 335\t12\t100\n# 336\t12\t100\n# 337\t12\t100\n# 338\t12\t100\n# 339\t12\t100\n# 340\t12\t100\n# 341\t12\t100\n# 342\t12\t100\n# 343\t12\t100\n# 344\t12\t100\n# 345\t12\t100\n# 346\t12\t100\n# 347\t12\t100\n# 348\t12\t100\n# 349\t12\t100\n# 350\t12\t100\n# 351\t12\t100\n# 352\t12\t100\n# 353\t12\t100\n# 354\t12\t100\n# 355\t12\t100\n# 356\t12\t100\n# 357\t12\t100\n# 358\t12\t100\n# 359\t12\t100\n# 360\t12\t100\n# 361\t12\t100\n# 362\t12\t100\n# 363\t12\t100\n# 364\t12\t100\n# 365\t12\t100\n# 366\t12\t100\n# 367\t12\t100\n# 368\t12\t100\n# 369\t12\t100\n# 370\t12\t100\n# 371\t12\t100\n# 372\t12\t100\n# 373\t12\t100\n# 374\t12\t100\n# 375\t12\t100\n# 376\t12\t100\n# 377\t12\t100\n# 378\t12\t100\n# 379\t12\t100\n# 380\t12\t100\n# 381\t12\t100\n# 382\t12\t100\n# 383\t12\t100\n# 384\t12\t100\n# 385\t12\t100\n# 386\t12\t100\n# 387\t12\t100\n# 388\t12\t100\n# 389\t12\t100\n# 390\t12\t100\n# 391\t12\t100\n# 392\t12\t100\n# 393\t12\t100\n# 394\t12\t100\n# 395\t12\t100\n# 396\t12\t100\n# 397\t12\t100\n# 398\t12\t100\n# 399\t12\t100\n# 400\t12\t100\n# 401\t12\t100\n# 402\t12\t100\n# 403\t12\t100\n# 404\t12\t100\n# 405\t12\t100\n# 406\t12\t100\n# 407\t12\t100\n# 408\t12\t100\n# 409\t12\t100\n# 410\t12\t100\n# 411\t12\t100\n# 412\t12\t100\n# 413\t12\t100\n# 414\t12\t100\n# 415\t12\t100\n# 416\t12\t100\n# 417\t12\t100\n# 418\t12\t100\n# 419\t12\t100\n# 420\t12\t100\n# 421\t12\t100\n# 422\t12\t100\n# 423\t12\t100\n# 424\t12\t100\n# 425\t12\t100\n# 426\t12\t100\n# 427\t12\t100\n# 428\t12\t100\n# 429\t12\t100\n# 430\t12\t100\n# 431\t12\t100\n# 432\t12\t100\n# 433\t12\t100\n# 434\t12\t100\n# 435\t12\t100\n# 436\t12\t100\n# 437\t12\t100\n# 438\t12\t100\n# 439\t12\t100\n# 440\t12\t100\n# 441\t12\t100\n# 442\t12\t100\n# 443\t12\t100\n# 444\t12\t100\n# 445\t12\t100\n# 446\t12\t100\n# 447\t12\t100\n# 448\t12\t100\n# 449\t12\t100\n# 450\t12\t100\n# 451\t12\t100\n# 452\t12\t100\n# 453\t12\t100\n# 454\t12\t100\n# 455\t12\t100\n# 456\t12\t100\n# 457\t12\t100\n# 458\t12\t100\n# 459\t12\t100\n# 460\t12\t100\n# 461\t12\t100\n# 462\t12\t100\n# 463\t12\t100\n# 464\t12\t100\n# 465\t12\t100\n# 466\t12\t100\n# 467\t12\t100\n# 468\t12\t100\n# 469\t12\t100\n# 470\t12\t100\n# 471\t12\t100\n# 472\t12\t100\n# 473\t12\t100\n# 474\t12\t100\n# 475\t12\t100\n# 476\t12\t100\n# 477\t12\t100\n# 478\t12\t100\n# 479\t12\t100\n# 480\t12\t100\n# 481\t12\t100\n# 482\t12\t100\n# 483\t12\t100\n# 484\t12\t100\n# 485\t12\t100\n# 486\t12\t100\n# 487\t12\t100\n# 488\t12\t100\n# 489\t12\t100\n# 490\t12\t100\n# 491\t12\t100\n# 492\t12\t100\n# 493\t12\t100\n# 494\t12\t100\n# 495\t12\t100\n# 496\t12\t100\n# 497\t12\t100\n# 498\t12\t100\n# 499\t12\t100\n# 500\t12\t100\n#\n# 90%% threshold at 4\n# 99%% threshold at 4\n# 99.5%% threshold at 4\n# 99.8%% threshold at 4\n\n>t_low 4\n>t_extend 4\n>t_threshold 4\n>t_high 4\n\n"
}
```

## References

- NCBI C++ Toolkit `src/algo/winmask/win_mask_gen_counts.cpp`, `seq_masker_ostat*.cpp`, `seq_masker_ostat_opt*.cpp`, `seq_masker_util.hpp` (`hash_code`). Oracle: `tools/review/oracles/B10/windowmasker_counts_parity.py` (BLAST+ 2.12.0 `windowmasker -mk_counts`).
- [find_repetitive_regions](find_repetitive_regions.md), [convert_windowmasker_counts](convert_windowmasker_counts.md)
