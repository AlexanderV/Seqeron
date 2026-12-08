# Mutants of the audit of S2.12b that an earlier reading of the audit did not kill (a survivor of a pass, or killed only by a later stage) and that a test written for them kills now (id -> the test). Quoted in PROGRESS-S2.md.
CLOSED = {
    's212b_T13': 'BuildThreadsTests.ThreadsUsed_IsTheLargestNumberOfWorkersOfAnyPhase_WhichDifferWhenTheirBucketsDo (PH1 given the workers of PH2 / PH3: equal at the default sizes)',
    's212b_U02': 'BuildThreadsTests.ThreadsUsed_IsTheLargestNumberOfWorkersOfAnyPhase_WhichDifferWhenTheirBucketsDo (ThreadsUsed without PH2 / PH3)',
    's212b_U03': 'BuildThreadsTests.ThreadsUsed_IsTheLargestNumberOfWorkersOfAnyPhase_WhichDifferWhenTheirBucketsDo (ThreadsUsed without PH4)',
    's212b_U04': 'BuildThreadsTests.ThreadsUsed_IsTheLargestNumberOfWorkersOfAnyPhase_WhichDifferWhenTheirBucketsDo (ThreadsUsed is the smallest of the phases: equal bounds do not tell the smallest from the largest)',
    's212b_U01': 'BuildThreadsTests.ThreadsUsed_IsTheLargestNumberOfWorkersOfAnyPhase_WhichDifferWhenTheirBucketsDo (ThreadsUsed without PH1: the default sizes give PH1 and PH2 / PH3 the same bound)',
    's212b_S05': 'BuildScratchDirectoryTests.ABuildWithoutResume_RemovesWhatAFailedOrCancelledResumableBuildLeft_TheRecipeToDiscardIt (the old state is gone at the hook Created: the end of the build removed it anyway)',
    's212b_F08': 'BuildScratchDirectoryTests.TheCheckOfTheFreeSpace_OnOneVolume_IsOneSum_OnTwoVolumes_ItIsTwoChecks (the two cases in which what a resume frees on one volume is not room on the other)',
    's212_F15': 'BuildOptionsValidationTests.AMissingInputFile_IsAFileNotFoundException_BeforeAnyFileIsMade (the message "does not exist" is the facade\'s: the internal builder fails later with the message of the operating system)',
    's212_F14': 'BuildOptionsValidationTests.ATextFileAboveTheDesignLimit_... (a build whose lock another build holds is still refused for the size: the facade judges it before the lock)',
    's212b_M03': 'FacadeFamiliesTests.EveryOptionOfTheFacade_ReachesTheInternalOptions_ThroughTheMapping_... (the filter of the facade mutants did not match the parameterized fixture in stage 1; the test kills it in stage 2)',
}
