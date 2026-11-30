# Mutants of the audit of S2.5 that no test kills, argued (id -> argument). Quoted in PROGRESS-S2.md (S2 2026-11-25 work package S2.5, S2 2026-11-30 work package S2.5c). Filled in by the audit of S2.5c: every mutant of
# make_s25_mutants.py is either killed (results_s25c_mutants.tsv) or listed here with the argument and, where there is one, the test that pins the behaviour the argument relies on.
EQUIVALENT = {
    's25_P09': 'Checked: the endpoint a equal to n + 1 passes the first clause (a > n + 1 instead of a > n). The same line has two more clauses: b < a and b > n. For a = n + 1 either b <= n, and then b < a throws, or b > n, and then the third clause throws; the same DamagedNode. '
               'No pair (a, b) is decided differently. (The 32-bit counterpart P54 reads SA[a] before the range of b is looked at: see there.)',
    's25_N13': 'MakeChild of the long navigator, a leaf: a suffix position of n + 1 passes the first clause ((ulong)saA > n + 1 instead of > n); the second clause is _n - saA + 1 <= parentDepth, which for saA = n + 1 is 0 <= parentDepth, true for every '
               'node (a depth is never negative), so the same ThrowCorruptChildTable is reached. Every other position above n is refused by the mutated clause as well.',
    's25_V01': 'MakeChild of the 32-bit navigator, a leaf, vetting of the suffix array entry: the same argument as N13 (saA = n + 1 gives _n - saA + 1 = 0 <= parentDepth in the first clause of the same condition; the vetting clause only decides the entries above n + 1 and below 0, which the mutant also refuses).',
    's25_W28': 'WideLcpPyramid.NextLess of a position equal to the length (pos > _length instead of pos >= _length): the loop over the block is empty (end = length - 1 < pos) and every level loop starts at a block above the last one '
               '(idx + 1 >= ceil(length / F^k) because floor(x) + 1 >= ceil(x)), so the walk returns the length as well. Pinned by PyramidGuardTests.TheNextLess_OfAPositionAtOrBeyondTheLength_IsTheLength_Whatever_TheBound.',
    's25_L09': 'LcpPyramid.NextLess at 64-bit ranks, a position equal to the length: the 32-bit core that the wrapper calls returns the length for pos >= _length too (the same first line), and Rank(pos) fits an int for pos = length <= int.MaxValue; the early exit '
               'of the wrapper is needed only for pos above int.MaxValue, which the mutated test still takes. Pinned by the same test as W28.',
    's25_R12': 'RmqWriter.Build: the size of a read block, a multiple of the fanout or not. The block of a level-0 minimum is closed by the GLOBAL index ((first + i + 1) % fanout), and the running minimum and the block counter live outside the loop over '
               'the read blocks, so the way the LCP section is cut into reads changes the I/O and nothing else.',
    's25_F13': 'SesaFile.RmqEntry: the first or the last of two entries of kind 9. The header reader refuses a table with two entries of the same kind among 1..13 ("the section kind 9 occurs twice"), at every level, before any reader of the entry exists; '
               'there is never more than one to choose from. Pinned by SesaRmqEntryGapTests.TwoEntriesOfKind9_AreRefusedByTheHeaderReader_SoThereIsNeverMoreThanOneToChoose.',
}
