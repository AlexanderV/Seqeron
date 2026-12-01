# Mutants of the audit of S2.6 (make_s26_mutants.py) that no test kills, argued (id -> argument). Quoted in PROGRESS-S2.md (S2 2026-12-01 S2.6 agent hand-off); the verdicts of all 83 are in results_s26_mutants.tsv (join_s26_results.py).
EQUIVALENT = {
    's26_A06': 'EsaSuffixTree.FromFile, the guard of the 32-bit entry (`if (!allowBeyond32) EnsureTextLength(file.Header.TextLength)`) removed. The constructor that the next line calls has the same guard on the same number '
               '(`EnsureTextLength(index.TextLength)`, `index.TextLength` is `file.Header.TextLength`), so a container above IndexLimits.MaxFacadeText is refused with the same exception and the same message, the file is disposed by the same `catch`, '
               'and the only difference is that `EsaIndex.FromFile` has run first (it makes no more than the views and cannot fail for a header that the reader accepted). The guard of FromFile is kept for the early refusal (before any view is made); '
               'the constructor guard is killed (A05) by TheConstructorOfTheFacade_RefusesAContainerAboveTheLimit_AsTheEntryDoes, the entry guard as a whole (A07, A08) by R10_EveryContainerOfTheFiftySixAboveTheLimit_.',
    's26_B12': 'EsaSuffixTree.EnumerateOccurrences of an absent pattern: the mutant continues with the interval [0..-1] instead of returning the empty sequence. `Occurrences(0, -1)` asks `EsaIndex.Locate(0, -1, 0, page)`, whose `PageOf` accepts it (for the check '
               '`(ulong)lo > (ulong)hi` the number -1 is the largest, `hi > length` is false) and finds `available = hi - lo + 1 - skip = 0`, so it returns 0 and the sequence ends at once: an empty sequence, the same as `[]`. The only difference is an iterator object '
               'and a call of `Locate` at the first step (and, for a tree over a container, the guard that every step registers).',
}
