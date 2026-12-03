# Mutants of the audit of S2.9 (make_s29_mutants.py) that SURVIVED THE FINAL TESTS and were closed afterwards by a test (S2.9 closing, 2026-12-03): id -> the test that kills the mutant. The verdicts of the first passes had called five of them (E01, E03, E04, E06, E07)
# killed by one test, ABlockThatNobodyReleased_IsFreedByTheFinalizer_Once, whose live-block count was flaky (the Settled() fix, 1867bace, made the count stable and the five mutants survived); the sixth (S12) was not in the list. Quoted in PROGRESS-S2.md (S2.9 closing).
CLOSED = {
    's29_E01': 'ARefusedBuild_GivesItsLeaseBack_SoTheCallersDisposalFreesTheBlockAtOnce',
    's29_E03': 'Build_AboveTheInMemoryLimit_IsNotSupported_AtAnyLengthAndNeverAnOverflow',
    's29_E04': 'ReleasePackedText_GivesBackOneShare_WhateverTheNumberOfCalls',
    's29_E06': 'HoldsPackedText_IsTrueUntilTheShareIsGivenBack_AndFalseForAnIndexThatNeverHeldOne',
    's29_E07': 'WithLayout_HoldsAShareOfItsOwn_AndRefusesAnIndexWhoseTextIsGone',
    's29_E12': 'WithLayout_HoldsAShareOfItsOwn_AndRefusesAnIndexWhoseTextIsGone',
    's29_S12': 'ALeakedOwnedBlock_IsReallyFreedByTheFinalizer_NotOnlyCountedDown',
}
