#!/usr/bin/env python3
"""B25 R2-B1 (ONCO-ACTION-001): the inferred mutation effect of OncoKB.

Declared oracle: an independent transcription, step by step, of the rules of oncokb/oncokb d9ef663
  IndicatorUtils.getMutationEffect, MainUtils.findHighestMutationEffectByEvidence,
  MainUtils.getMutationEffectFromAlternativeAlleles, MainUtils.setToAlternativeAlleleMutationEffect,
  AlterationUtils.excludeVUS, HotspotUtils.getMutationEffect.
The original Java was read, not run. Works on sets of evidence and the priority list as the reference does.

  dotnet run -c Release --project tools/review/oracles/B25/mutation_effect -- cases.tsv
  python3 action_mutation_effect_oracle.py cases.tsv
"""
import collections
import sys

PRIORITY = ["GainOfFunction", "LikelyGainOfFunction", "LikelySwitchOfFunction", "SwitchOfFunction", "LikelyLossOfFunction",
            "LossOfFunction", "Inconclusive", "LikelyNeutral", "Neutral", "Unknown"]


class ReferenceFails(Exception):
    """The reference dereferences null."""


def likely(effect):
    name = "Likely" + effect.replace("Likely", "")
    return name if name in PRIORITY else None


def highest(evidence):
    ranks = [PRIORITY.index(e) for e in evidence]
    return PRIORITY[min(ranks)] if ranks else None


def from_alleles(evidence):
    by_effect, index = {}, 100
    for e in evidence:
        effect = likely(e) or e
        by_effect.setdefault(effect, []).append(e)
        index = min(index, PRIORITY.index(effect))
    by_effect.pop("Unknown", None)
    if len(by_effect) > 1 or index == 100:
        return []
    found = by_effect.get(PRIORITY[index])
    if found is None:
        raise ReferenceFails
    return found


def to_allele(effect):
    form = likely(effect)
    return None if form in (None, "LikelyNeutral") else form


def mutation_effect(own, alleles, others, is_residue):
    """own: evidence of the alteration; alleles, others: evidence lists of the entries, in order."""
    effect = highest(own)
    if effect in (None, "Unknown"):
        if alleles and not is_residue:
            found = from_alleles([e for entry in alleles for e in entry])
            if found:
                effect = to_allele(found[0])
        if effect in (None, "Inconclusive", "Unknown"):
            for entry in others:
                effect = highest(entry)
                if effect not in (None, "Inconclusive", "Unknown"):
                    break
    return effect or "Unknown"


def expected(query, states):
    """Entries: the query itself, V600G, V600K, a near range and a wide range; for V600 the alleles are not relevant entries."""
    own, *alleles, near, wide = [None if s == "-" else (s == "V", [] if s in "0V" else [s]) for s in states]
    alleles = [e for e in alleles if e]
    ranges = [e for e in (near, wide) if e]
    is_residue = query == "V600"
    relevant = [e for e in [own, *([] if is_residue else alleles), *ranges] if e]
    if not any(not is_vus or evidence for is_vus, evidence in relevant):
        return "Unknown"
    return mutation_effect(own[1] if own else [], [e[1] for e in alleles],
                           [evidence for is_vus, evidence in ranges if not is_vus or evidence], is_residue)


def main(path):
    count, fails, different = collections.Counter(), 0, 0
    with open(path, encoding="utf-8") as lines:
        for line in lines:
            query, *states, result = line.rstrip("\n").split("\t")
            count[query] += 1
            try:
                value = expected(query, states)
            except ReferenceFails:
                fails += 1
                continue
            if value != result:
                different += 1
                if different <= 20:
                    print("DIFFERENT", query, states, "reference", value, "Seqeron", result)
    print(f"cases={dict(count)} reference_fails={fails} different={different}")


if __name__ == "__main__":
    main(sys.argv[1])
