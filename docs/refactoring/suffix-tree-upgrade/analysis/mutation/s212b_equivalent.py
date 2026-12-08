# Mutants of the audit of S2.12b (make_s212b_mutants.py) that no test kills in the final tests, argued (id -> argument). Quoted in PROGRESS-S2.md (S2.12b agent hand-off).
from s212_equivalent import SECOND_LINE as OLD_SECOND_LINE
from s212_equivalent import EQUIVALENT as OLD_EQUIVALENT

EQUIVALENT = {
    's212b_U06': 'Ph1Workers without the `reused ? 0 :` : when the rank file of an earlier run is reused, `dcs` is `new ExtDcsStats()` (SaBuilder.cs, the line above), whose Levels list is empty, so that the maximum of the workers of its levels, `DefaultIfEmpty(0).Max()`, is 0 anyway: the conditional says it twice (stages 1, 2 and 3 survive it; the new test AResumedBuildThatReusesTheRankFile_... pins the 0 and is green with and without the conditional).',
    's212b_C02': 'a successful build that does not remove the scratch of the target right after the rename: the `finally` of the same method removes it (`if (!keep) DeleteDirectoryQuietly(scratch)`, with keep false once the container is published), a few statements later and before the locks are given up; the result and the files left are the same (BuildScratchDirectoryTests leaves nothing in either directory after every build; the stage-2 run of the mutant hit the watchdog without a failure).',
    's212_F20': 'an input that no factory made accepted by the facade: SesaBuilder.Build repeats the rule on its first line, with the same exception type, the same parameter name and the same message, before any lock, file or option is looked at (the facade has no statement between its check and the call that could tell them apart); the stage-2 run of the mutant hit the watchdog without a failure.',
    **{k: v for k, v in OLD_EQUIVALENT.items() if k in ('s212_C05',)},
}
SECOND_LINE = {k: v for k, v in OLD_SECOND_LINE.items() if k in ('s212_X12', 's212_X20')}
PINNED_LESS = {
    's212_K06': 'the lock taken again without the bound of four attempts when the name keeps going away: the bound is pinned only by a hostile thread that removes the name in a loop and the build still taking the lock (AHostileThreadThatRemovesTheNameInALoop_...); an unbounded retry also ends there, because the thread is not fast enough to remove the name in every window. The first version of the test had a seam that made the name go away at every attempt; production code has none now (owner decision 5), and a deterministic hostile name needs one. Pinned less sharply, as the brief prefers to a hook.',
}
