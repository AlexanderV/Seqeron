### Large

396 passed, 6 failed, 0 not executed; 402 ran in 15 min 18 s (the span of the run, from the trx).

**Red as expected (6 of 6 listed):**
- `SuffixTree.Esa.Tests.Large.LargeRedTests.Width5_TheHeaderLevelOpens_InUnderFiveSecondsAndUnder100MbOfAnonymousMemory` (green at S2.7): System.IO.InvalidDataException : POS_WIDTH is 5: 4 or 8
- `SuffixTree.Esa.Tests.Large.LargeRedTests.Width4_TheStructureLevelIsNotRefusedForTheLengthOfTheText_ItFindsTheDamageOfTheShell` (green at S2.8): the Structure level must run above 2^31 symbols and say that the zero suffix array is damaged (S1: NotSupportedException, SesaVerifier.Re...
- `SuffixTree.Esa.Tests.Large.LargeRedTests.Width5_TheSectionsLevelOpens_AndTheChecksumPassOver78GbOfHolesIsFast` (green at S2.7): System.IO.InvalidDataException : POS_WIDTH is 5: 4 or 8
- `SuffixTree.Esa.Tests.Large.LargeRedTests.Width5_TheIntSurfaceRefusesTheContainerAsTooLong_NotAsDamaged` (green at S2.7): Assert.That(caughtException, expression) Expected: <System.NotSupportedException> But was: <System.IO.InvalidDataException: POS_WIDTH is ...
- `SuffixTree.Esa.Tests.Large.LargeRedTests.Width5_TheStructureLevelFindsTheDamageOfTheShell_NotALimit` (green at S2.8): the damage found must be in the suffix array of the shell, not the refusal of the width (S1: POS_WIDTH is 5: 4 or 8) Assert.That(e.Messag...
- `SuffixTree.Esa.Tests.Large.LargeRedTests.Width5_TheDescentOverTheContainerAnswersContains_AtTheEndsOfTheText` (green at S2.7): System.IO.InvalidDataException : POS_WIDTH is 5: 4 or 8

**UNEXPECTED failures (0):** none

`LARGE-REPORT` lines of the tests:

```
LARGE-REPORT test=TheWriter_MakesAHeaderThatDescribesTheFile_AndTakesNoDisk(2147483658L) outcome=Passed seconds=0.02 rss_anon_start_mb=818.5 rss_anon_peak_mb=818.5 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=TheContractIndex_ReadsTheSuffixArrayAndTheLcpArray_AtTheEnds(2147483647L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=AnAbsentPattern_OfAPeriodicText_IsAbsent_AtEverySize((a^20 b)* n=2147483658 (n = 2147483658)) outcome=Passed seconds=0.00 rss_anon_start_mb=5678.8 rss_anon_peak_mb=5678.8 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=Lcp_U64_AtTheEndsAtPowersOfTwoAndAtRandomRanks_EqualsTheClosedForm((ab)^1073741829 (n = 2147483658)) outcome=Passed seconds=0.00 rss_anon_start_mb=104.0 rss_anon_peak_mb=104.3 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=ThePowerReaders_AreTheClosedFormOfPowerOfA(2147483658L) outcome=Passed seconds=0.00 rss_anon_start_mb=5681.9 rss_anon_peak_mb=5681.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheParent_OfTheInternalNodeOfAFactor_IsTheNodeOfThePrefixOfItsParentDepth(a^4294967306) outcome=Passed seconds=0.11 rss_anon_start_mb=872.2 rss_anon_peak_mb=872.4 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=OpenIndex_OpensTheContainer_AndTheLongMembersAnswerAtTheEndsOfTheText(2147483658L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5435.2 rss_anon_peak_mb=5435.2 disk_mb=0.15 nominal_gb=32.25
LARGE-REPORT test=TheIndexOverTheContainer_IsMade_AndAnswersContains_AtTheEndsOfTheText(2147483647L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=TheSearchSideOfTheIndex_CountsAndRanksAt64Bits_AndTheThirtyTwoBitShapesRefuseByName(2147483646L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.12 nominal_gb=24.25
LARGE-REPORT test=OpenIndex_OpensTheContainer_AndTheLongMembersAnswerAtTheEndsOfTheText(2147483592L,Trusted) outcome=Passed seconds=0.01 rss_anon_start_mb=5427.5 rss_anon_peak_mb=5427.5 disk_mb=0.15 nominal_gb=32.25
LARGE-REPORT test=TheDistinctSubstrings_OfPowerOfA_AreCounted_At2To32Plus10_WhereNTimesNPlus1WrapsIn64Bits outcome=Passed seconds=39.15 rss_anon_start_mb=5681.9 rss_anon_peak_mb=5681.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=ChildCells_Packed_ReadTheCellsOfTheClosedForm((a^3 b)* n=4294967306 (n = 4294967306)) outcome=Passed seconds=0.00 rss_anon_start_mb=96.5 rss_anon_peak_mb=97.0 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheTraversalOfATextWhoseTableOfOccurrencesCannotExist_IsRefusedByName_BeforeTheFirstEvent(4294967292L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.12 nominal_gb=48.50
LARGE-REPORT test=Lcp_U64_AtTheEndsAtPowersOfTwoAndAtRandomRanks_EqualsTheClosedForm(a^4294967306 (n = 4294967306)) outcome=Passed seconds=0.00 rss_anon_start_mb=104.7 rss_anon_peak_mb=105.1 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheIndexOverTheContainer_IsMade_AndAnswersContains_AtTheEndsOfTheText(2147483658L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=TheRuns_OfPowerOfA_HaveTheirBoundsInTheViews(2L,4294967306L) outcome=Passed seconds=0.00 rss_anon_start_mb=1719.1 rss_anon_peak_mb=1719.1 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheStatisticsOfTheHeader_AreTheNumbersOfTheText_At64Bits(4294967292L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.12 nominal_gb=48.50
LARGE-REPORT test=TheContractIndex_ListsTheChildrenOfTheNodesAtTheStart_AsTheClosedFormSays(2147483648L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=TheIndexOverTheContainer_AtTheBoundary_RefusesTheInt32SurfaceByName_OrServesIt(2147483646L) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.12 nominal_gb=24.25
LARGE-REPORT test=TheConstructorOfTheFacade_RefusesAContainerAboveTheLimit_AsTheEntryDoes outcome=Passed seconds=0.00 rss_anon_start_mb=5435.1 rss_anon_peak_mb=5435.1 disk_mb=0.15 nominal_gb=32.25
LARGE-REPORT test=TheContractIndex_ListsTheChildrenOfTheNodesAtTheStart_AsTheClosedFormSays(2147483658L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=TheRuns_OfPowerOfA_HaveTheirBoundsInTheViews(2147483648L,4294967306L) outcome=Passed seconds=0.00 rss_anon_start_mb=1719.1 rss_anon_peak_mb=1719.2 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=Lcp_TheOverflowList_OfPowerOfA_IsSearchedOverAHugeNumberOfPairs(255,2147483658L) outcome=Passed seconds=0.00 rss_anon_start_mb=99.4 rss_anon_peak_mb=100.3 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheParent_OfTheInternalNodeOfAFactor_IsTheNodeOfThePrefixOfItsParentDepth((a^1000 b)* n=8589934595) outcome=Passed seconds=0.04 rss_anon_start_mb=346.9 rss_anon_peak_mb=346.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheInt32Members_OfATreeAboveTheFacadeLimit_AnswerWhatFitsAndRefuseTheRestByName(4294967292L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5435.1 rss_anon_peak_mb=5435.1 disk_mb=0.15 nominal_gb=64.50
LARGE-REPORT test=Lcp_U64_AtTheEndsAtPowersOfTwoAndAtRandomRanks_EqualsTheClosedForm((a^3 b)* n=2147483658 (n = 2147483658)) outcome=Passed seconds=0.00 rss_anon_start_mb=104.4 rss_anon_peak_mb=104.7 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheWriter_MakesAHeaderThatDescribesTheFile_AndTakesNoDisk(4294967293L) outcome=Passed seconds=0.00 rss_anon_start_mb=818.5 rss_anon_peak_mb=818.5 disk_mb=0.13 nominal_gb=56.50
LARGE-REPORT test=SaView_AtTheEndsAtPowersOfTwoAndAtRandomRanks_EqualsTheClosedForm((a^3 b)* n=4294967306 (n = 4294967306)) outcome=Passed seconds=0.00 rss_anon_start_mb=110.5 rss_anon_peak_mb=111.0 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheDescent_AtTheBoundariesOfTheStoredWidth_HasNoOffByOne(4294967292L) outcome=Passed seconds=0.00 rss_anon_start_mb=5681.9 rss_anon_peak_mb=5681.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheContractIndex_ExtendsRightAndCounts_WithRanksAndCountsAbove2To31(4294967292L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.12 nominal_gb=48.50
LARGE-REPORT test=TheSuffixLink_OfTheNodeAk_IsTheNodeAkMinus1_AcrossTheBoundary_WithNoHeap(2147483658L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=3379.4 rss_anon_peak_mb=3379.4 disk_mb=0.24 nominal_gb=32.51
LARGE-REPORT test=ThePolicyOfThePack_AtThePackHeapLimit_WithAnInPlaceLimitAboveIt(268435456L,268435457L,False) outcome=Passed seconds=0.73 rss_anon_start_mb=1334.4 rss_anon_peak_mb=2358.5 disk_mb=0.25 nominal_gb=4.06
LARGE-REPORT test=TheChildren_OfTheNodeAk_AreTheLeafOfItsSuffixAndTheNextNode_AcrossTheBoundary(2147483648L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=1334.4 rss_anon_peak_mb=1334.4 disk_mb=0.24 nominal_gb=32.51
LARGE-REPORT test=TheSearchSideOfTheIndex_CountsAndRanksAt64Bits_AndTheThirtyTwoBitShapesRefuseByName(4294967292L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.12 nominal_gb=48.50
LARGE-REPORT test=TheContractIndex_ReadsTheSuffixArrayAndTheLcpArray_AtTheEnds(4294967292L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.12 nominal_gb=48.50
LARGE-REPORT test=ThePagesOfLocate_AroundTheBoundaries_ReadTheSuffixArrayAtRanksAbove2To31(2147483646L) outcome=Passed seconds=0.00 rss_anon_start_mb=5681.9 rss_anon_peak_mb=5681.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheFactors_OfAPeriodicText_AroundTheBoundaries2To31And2To32_AreFound((a^3 b)* n=8589934592 (n = 8589934592)) outcome=Passed seconds=0.00 rss_anon_start_mb=5681.9 rss_anon_peak_mb=5681.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=SaView_CopiesBlocksAcross2To31And2To32_AndNeverNarrowsAPosition((ab)^4294967296 (n = 8589934592)) outcome=Passed seconds=0.00 rss_anon_start_mb=114.3 rss_anon_peak_mb=114.5 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=OpenIndex_LocatePagesAcross2To31_AndTheSequenceIsLazy(2147483591L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5427.5 rss_anon_peak_mb=5427.5 disk_mb=0.15 nominal_gb=32.25
LARGE-REPORT test=ARunLongerThanTheText_IsAbsent_AfterTheWholeChain_NearN(2147483647L) outcome=Passed seconds=48.47 rss_anon_start_mb=5647.3 rss_anon_peak_mb=5647.3 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheSearchSideOfTheIndex_CountsAndRanksAt64Bits_AndTheThirtyTwoBitShapesRefuseByName(2147483647L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=TheParent_OfTheNodeAk_IsTheNodeAkMinus1_AcrossTheBoundary(2147483647L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=1334.4 rss_anon_peak_mb=1334.4 disk_mb=0.46 nominal_gb=32.51
LARGE-REPORT test=OpenIndex_OpensTheContainer_AndTheLongMembersAnswerAtTheEndsOfTheText(4294967292L,Checked) outcome=Passed seconds=0.01 rss_anon_start_mb=5435.2 rss_anon_peak_mb=5435.2 disk_mb=0.15 nominal_gb=64.50
LARGE-REPORT test=TheIndexOverTheContainer_AtTheBoundary_RefusesTheInt32SurfaceByName_OrServesIt(2147483648L) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=OpenIndex_OpensTheContainer_AndTheLongMembersAnswerAtTheEndsOfTheText(2147483647L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5434.6 rss_anon_peak_mb=5434.7 disk_mb=0.14 nominal_gb=32.25
LARGE-REPORT test=TheTraversalOfATextWhoseTableOfOccurrencesCannotExist_IsRefusedByName_BeforeTheFirstEvent(2147483648L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=ThePagesOfLocate_AroundTheBoundaries_ReadTheSuffixArrayAtRanksAbove2To31(8589934592L) outcome=Passed seconds=0.00 rss_anon_start_mb=5681.9 rss_anon_peak_mb=5681.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheText_AtN_IsReadAt64BitPositions(4294967306L) outcome=Passed seconds=0.00 rss_anon_start_mb=1731.5 rss_anon_peak_mb=1731.7 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheRuns_OfPowerOfA_HaveTheirBoundsInTheViews(4294967295L,8589934592L) outcome=Passed seconds=0.00 rss_anon_start_mb=1719.2 rss_anon_peak_mb=1719.2 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheCapabilityMatrix_ChangesAtPackHeapLimit(268435456L,False,False) outcome=Passed seconds=1.19 rss_anon_start_mb=380.0 rss_anon_peak_mb=1309.2 disk_mb=0.04 nominal_gb=3.03
LARGE-REPORT test=TheSuffixLink_OfTheInternalNodeOfAFactor_IsTheNodeOfTheFactorWithoutItsFirstSymbol((a^1 b)* n=4294967306) outcome=Passed seconds=0.01 rss_anon_start_mb=346.9 rss_anon_peak_mb=346.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=ThePowerOfA_HasTheChainOfLinksAndParents_AtEveryK(4294967306L) outcome=Passed seconds=0.00 rss_anon_start_mb=346.9 rss_anon_peak_mb=346.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheScanOfTheLcpArray_OfADeBruijnRepeat_GivesTheStatisticsOfTheHeader_At2To31 outcome=Passed seconds=117.96 rss_anon_start_mb=5681.9 rss_anon_peak_mb=5691.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=AnAbsentPattern_OfAPeriodicText_IsAbsent_AtEverySize((a^3 b)* n=2147483658 (n = 2147483658)) outcome=Passed seconds=0.00 rss_anon_start_mb=5678.8 rss_anon_peak_mb=5678.8 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheLongestRepeat_IsReportedAt64Bits_AndTheStringOfAnOverlongRepeatRefusesByName(2147483647L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=TheChildren_OfTheNodeAk_AreTheLeafOfItsSuffixAndTheNextNode_AcrossTheBoundary(2147483646L,Checked) outcome=Passed seconds=0.02 rss_anon_start_mb=1334.4 rss_anon_peak_mb=1334.4 disk_mb=0.48 nominal_gb=32.51
LARGE-REPORT test=Width4_TheIntSurfaceRefusesTheContainer_NamingTheLongApi outcome=Passed seconds=0.02 rss_anon_start_mb=1335.7 rss_anon_peak_mb=1335.7 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=TheCountOfARun_ForK1To10000_IsTheClosedForm(2147483647L) outcome=Passed seconds=1.01 rss_anon_start_mb=5671.1 rss_anon_peak_mb=5681.4 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=Width5_TheHeaderLevelOpens_InUnderFiveSecondsAndUnder100MbOfAnonymousMemory outcome=Failed seconds=0.00 rss_anon_start_mb=811.6 rss_anon_peak_mb=811.6 disk_mb=0.16 nominal_gb=72.50
LARGE-REPORT test=TheSearchSideOfTheIndex_CountsAndRanksAt64Bits_AndTheThirtyTwoBitShapesRefuseByName(2147483647L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5691.9 rss_anon_peak_mb=5691.9 disk_mb=0.11 nominal_gb=24.25
```

