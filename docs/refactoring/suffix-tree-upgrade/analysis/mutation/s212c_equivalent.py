# Mutants of the audit of S2.12c (make_s212c_mutants.py) that no test kills in the final tests, argued (id -> argument). Quoted in PROGRESS-S2.md (S2.12c agent hand-off).
EQUIVALENT = {
    's212c_V01': 'the same directory is not one volume by itself (`sameDirectory ||` removed from the condition of the one-volume branch): for one directory `freeScratch` IS `freeContainer` (the ternary of the line above reads the room once), so the clause `freeContainer >= 0 && freeContainer == freeScratch` is true whenever the room is known and the branch is taken just the same; when the room is unknown (-1) neither the one-volume branch (`free < 0` returns) nor the two-volume branch (`freeContainer >= 0` and `freeScratch >= 0` are false) checks anything. The same behaviour for every source, so the condition `sameDirectory` is a statement of the first case of the rule and not a different outcome.',
    's212c_V04': 'equal readings count when both are unknown (`freeContainer >= 0 &&` removed): two readings of -1 would then be taken for one volume; the one-volume branch computes `free = LowerKnown(-1, -1) = -1` and returns (`free < 0`), and the two-volume branch of the original checks neither volume (`freeContainer >= 0` and `freeScratch >= 0` are false): nothing is checked either way.',
}
SECOND_LINE = {}
NOT_TESTABLE = {
    's212c_L12': 'a platform that cannot set the time through a handle is refused instead of asked about the name (`return File.Exists(path)` becomes `return false`): the `catch` is reached only where `File.SetLastWriteTimeUtc(SafeFileHandle, DateTime)` or the read of the time throws (IOException, UnauthorizedAccessException, NotSupportedException, ArgumentException), which does not happen on Linux with a local file system; a test that makes it throw needs a seam in the production code, which the owner rules out. The mutant is not equivalent on such a platform (it would retry 50 times and then keep the lock), so it is a gap that is stated, not closed: the fallback is the rule of S2.12b, which the earlier stress covered.',
}
PINNED_LESS = {
    's212c_L10': 'the retry without the bound of 50 attempts (the last attempt is not accepted as it is): only a name that keeps failing the token for ever shows the difference, and a hostile thread that removes the name in a loop (AHostileThreadThatRemovesTheNameInALoop_DoesNotKeepABuildFromTakingTheLock) wins one of the 50 races so fast that the unbounded loop ends too; a deterministic name that never verifies needs a seam. The same position as s212_K06 of S2.12b (a bound that is pinned only by a hostile thread).',
}
CLOSED = {
    's212c_V06': 'the test case of two mount names that differ only by case (`OnTwoMounts_TwoDifferentReadings_AreTwoChecks_AndTwoNamesThatDifferByCaseAreTwoMounts`): the first pass of the audit (head a3eaab74) did not kill it in stage 1',
    's212c_W07': '`ADirectoryBelowASubMount_HasTheSubMountAndNotTheRoot_ReturnsWithoutAssertingWhenDevShmIsNotAMountPoint` (a path of other case is not the mount): the first pass of the audit (head a3eaab74) did not kill it in stage 1',
}
