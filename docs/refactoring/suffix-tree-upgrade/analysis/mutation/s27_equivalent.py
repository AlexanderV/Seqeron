# Mutants of the audit of S2.7 (make_s27_mutants.py) that no test kills, argued (id -> argument). Quoted in PROGRESS-S2.md (S2 2026-12-02 S2.7 agent hand-off); the verdicts of all 93 are in results_s27_mutants.tsv (join_s27_results.py).
EQUIVALENT = {
    's27_H19': 'SesaHeaderReader.CheckPadding without its first line (`if (padding == 0) return;`). For a section of width 4 the padding is 0, the span that the next line builds is `new ReadOnlySpan<byte>(p + s.Offset + s.Length - 0, 0)`: an empty span, and `IndexOfAnyExcept((byte)0)` of an empty '
               'span is -1, so nothing is thrown, the same as the early return. The line only avoids computing a pointer one past the section. (The span is never read: the pointer may point at the end of the mapping, which a pointer of length 0 does not dereference.)',
    's27_V17': 'SesaVerifier.CheckStructure<TPos>, the number of entries of the readers of SA, CHILD and PSI is n instead of n + 1. The readers of the pass are `Pos32<TrustedAccess>` / `Pos40<TrustedAccess>`: the count of a reader is read only by the bounds check of '
               '`CheckedAccess` (`TAccess.IsChecked && (ulong)index >= (ulong)_count`), which the Trusted instantiation does not have, so the count is never read. The pass reads only ranks 0..n and cells 0..n of its tables, which the header level has shown to be inside their sections '
               '(COUNT = n + 1, LENGTH checked); the access mode of the pass is Trusted on purpose (every value that it reads is compared with the definition before it is used).',
}
