### Large

417 passed, 2 failed, 0 not executed; 419 ran in 13 min 47 s (the span of the run, from the trx).

**Red as expected (2 of 2 listed):**
- `SuffixTree.Esa.Tests.Large.LargeRedTests.Width5_TheStructureLevelFindsTheDamageOfTheShell_NotALimit` (green at S2.8): Assert.That(caughtException, expression) Expected: <System.IO.InvalidDataException> But was: <System.NotSupportedException: the structure...
- `SuffixTree.Esa.Tests.Large.LargeRedTests.Width4_TheStructureLevelIsNotRefusedForTheLengthOfTheText_ItFindsTheDamageOfTheShell` (green at S2.8): the Structure level must run above 2^31 symbols and say that the zero suffix array is damaged (S1: NotSupportedException, SesaVerifier.Re...

**UNEXPECTED failures (0):** none

`LARGE-REPORT` lines of the tests:

```
LARGE-REPORT test=TheContractIndex_ListsTheChildrenOfTheNodesAtTheStart_AsTheClosedFormSays(4294967292L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5431.9 rss_anon_peak_mb=5431.9 disk_mb=0.12 nominal_gb=48.50
LARGE-REPORT test=ThePagesOfLocate_AroundTheBoundaries_ReadTheSuffixArrayAtRanksAbove2To31(2147483646L) outcome=Passed seconds=0.00 rss_anon_start_mb=5421.5 rss_anon_peak_mb=5421.5 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheFactors_OfAPeriodicText_AroundTheBoundaries2To31And2To32_AreFound((a^3 b)* n=4294967306 (n = 4294967306)) outcome=Passed seconds=0.00 rss_anon_start_mb=5416.4 rss_anon_peak_mb=5416.4 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=SaView_AtTheEndsAtPowersOfTwoAndAtRandomRanks_EqualsTheClosedForm(a^8589934592 (n = 8589934592)) outcome=Passed seconds=0.00 rss_anon_start_mb=113.1 rss_anon_peak_mb=113.6 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=OpenIndex_OpensTheContainer_AndTheLongMembersAnswerAtTheEndsOfTheText(4294967306L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5436.4 rss_anon_peak_mb=5436.4 disk_mb=0.20 nominal_gb=92.50
LARGE-REPORT test=Lcp_U64_AtTheEndsAtPowersOfTwoAndAtRandomRanks_EqualsTheClosedForm(a^4294967306 (n = 4294967306)) outcome=Passed seconds=0.00 rss_anon_start_mb=106.8 rss_anon_peak_mb=107.1 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheTraversalOfATextWhoseTableOfOccurrencesCannotExist_IsRefusedByName_BeforeTheFirstEvent(2147483648L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5431.9 rss_anon_peak_mb=5431.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=TheContractIndex_ReadsTheSuffixArrayAndTheLcpArray_AtTheEnds(2147483648L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5431.9 rss_anon_peak_mb=5431.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=TheSuffixLink_OfTheNodeAk_IsTheNodeAkMinus1_AcrossTheBoundary_WithNoHeap(4294967292L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=3380.8 rss_anon_peak_mb=3380.8 disk_mb=0.25 nominal_gb=65.02
LARGE-REPORT test=TheLcpAndTheLca_OfRanksAcrossTheBoundaries_AreTheRangeMinimumAndTheNodeOfTheCommonPrefix((a^1 b)* n=4294967306) outcome=Passed seconds=0.06 rss_anon_start_mb=346.4 rss_anon_peak_mb=346.4 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=ChildCells_Packed_ReadTheCellsOfTheClosedForm((ab)^2147483653 (n = 4294967306)) outcome=Passed seconds=0.00 rss_anon_start_mb=97.3 rss_anon_peak_mb=97.8 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=ThePowerReaders_AreTheClosedFormOfPowerOfA(4294967292L) outcome=Passed seconds=0.00 rss_anon_start_mb=5421.5 rss_anon_peak_mb=5421.5 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=OpenIndex_OpensTheContainer_AndTheLongMembersAnswerAtTheEndsOfTheText(2147483646L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5428.9 rss_anon_peak_mb=5428.9 disk_mb=0.15 nominal_gb=32.25
LARGE-REPORT test=OpenIndex_LocatePagesAcross2To31_AndTheSequenceIsLazy(2147483647L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5428.9 rss_anon_peak_mb=5428.9 disk_mb=0.14 nominal_gb=32.25
LARGE-REPORT test=TheCountOfARun_ForK1To10000_IsTheClosedForm(2147483648L) outcome=Passed seconds=0.67 rss_anon_start_mb=5416.0 rss_anon_peak_mb=5416.0 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheRuns_OfPowerOfA_HaveTheirBoundsInTheViews(4294967295L,8589934592L) outcome=Passed seconds=0.00 rss_anon_start_mb=1722.9 rss_anon_peak_mb=1722.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheLcpCodec4_IsTheCodecOfAnyDepth(4294967295L) outcome=Passed seconds=0.00 rss_anon_start_mb=5431.9 rss_anon_peak_mb=5431.9 disk_mb=0.15 nominal_gb=72.50
LARGE-REPORT test=TheRuns_OfPowerOfA_HaveTheirBoundsInTheViews(10000L,8589934592L) outcome=Passed seconds=0.00 rss_anon_start_mb=1722.9 rss_anon_peak_mb=1722.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheContractIndex_ReadsTheSuffixArrayAndTheLcpArray_AtTheEnds(4294967292L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5431.9 rss_anon_peak_mb=5431.9 disk_mb=0.12 nominal_gb=48.50
LARGE-REPORT test=TheRuns_OfPowerOfA_HaveTheirBoundsInTheViews(2L,2147483658L) outcome=Passed seconds=0.00 rss_anon_start_mb=1722.9 rss_anon_peak_mb=1722.9 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=OpenIndex_OpensTheContainer_AndTheLongMembersAnswerAtTheEndsOfTheText(2147483658L,Checked) outcome=Passed seconds=0.01 rss_anon_start_mb=5434.8 rss_anon_peak_mb=5434.8 disk_mb=0.15 nominal_gb=32.25
LARGE-REPORT test=TheParent_OfTheInternalNodeOfAFactor_IsTheNodeOfThePrefixOfItsParentDepth((a^1 b)* n=4294967306) outcome=Passed seconds=0.00 rss_anon_start_mb=346.4 rss_anon_peak_mb=346.4 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheInt32Members_OfATreeAboveTheFacadeLimit_AnswerWhatFitsAndRefuseTheRestByName(2147483646L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5437.6 rss_anon_peak_mb=5437.6 disk_mb=0.15 nominal_gb=32.25
LARGE-REPORT test=TheLcpAndTheLca_OfRanks_AcrossTheBoundary_AreTheMinimumOfTheTwo(2147483658L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=1334.0 rss_anon_peak_mb=1334.0 disk_mb=0.24 nominal_gb=32.51
LARGE-REPORT test=TheCountOfARun_ForK1To10000_IsTheClosedForm(4294967306L) outcome=Passed seconds=0.72 rss_anon_start_mb=5437.6 rss_anon_peak_mb=5437.6 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=ThePolicyOfThePack_AtThePackHeapLimit_WithAnInPlaceLimitAboveIt(268435456L,536870912L,False) outcome=Passed seconds=0.30 rss_anon_start_mb=2358.0 rss_anon_peak_mb=2358.0 disk_mb=0.25 nominal_gb=4.06
LARGE-REPORT test=OpenIndex_OpensTheContainer_AndTheLongMembersAnswerAtTheEndsOfTheText(4294967306L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5436.4 rss_anon_peak_mb=5436.4 disk_mb=0.20 nominal_gb=92.50
LARGE-REPORT test=TheLcpAndTheLca_OfRanks_AcrossTheBoundary_AreTheMinimumOfTheTwo(2147483647L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=1334.0 rss_anon_peak_mb=1334.0 disk_mb=0.46 nominal_gb=32.51
LARGE-REPORT test=TheSuffixLink_OfTheNodeAk_IsTheNodeAkMinus1_AcrossTheBoundary_WithNoHeap(2147483647L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=3380.8 rss_anon_peak_mb=3380.8 disk_mb=0.46 nominal_gb=32.51
LARGE-REPORT test=R10_EveryContainerOfTheFiftySixAboveTheLimit_IsRefusedByTheFacadeEntries_ByNameAndNeverOutOfMemory outcome=Passed seconds=0.04 rss_anon_start_mb=5436.4 rss_anon_peak_mb=5436.4 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheChildren_OfTheNodeAk_AreTheLeafOfItsSuffixAndTheNextNode_AcrossTheBoundary(2147483648L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=1334.0 rss_anon_peak_mb=1334.0 disk_mb=0.24 nominal_gb=32.51
LARGE-REPORT test=TheText_AtN_IsReadAt64BitPositions(8589934592L) outcome=Passed seconds=0.00 rss_anon_start_mb=1727.4 rss_anon_peak_mb=1727.6 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=SaView_CopiesBlocksAcross2To31And2To32_AndNeverNarrowsAPosition((ab)^2147483653 (n = 4294967306)) outcome=Passed seconds=0.00 rss_anon_start_mb=115.8 rss_anon_peak_mb=116.0 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheLongestRepeat_IsReportedAt64Bits_AndTheStringOfAnOverlongRepeatRefusesByName(2147483646L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5431.9 rss_anon_peak_mb=5431.9 disk_mb=0.12 nominal_gb=24.25
LARGE-REPORT test=Lcp_U32_OfTheTextOf2To31Plus10_EqualsTheClosedForm(3) outcome=Passed seconds=0.00 rss_anon_start_mb=105.1 rss_anon_peak_mb=105.4 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=OpenIndex_OpensTheContainer_AndTheLongMembersAnswerAtTheEndsOfTheText(2147483592L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5428.9 rss_anon_peak_mb=5428.9 disk_mb=0.15 nominal_gb=32.25
LARGE-REPORT test=TheGenericAlgorithms_OverATextAbove2To31_AreRefusedByName(2147483658L) outcome=Passed seconds=0.00 rss_anon_start_mb=1334.0 rss_anon_peak_mb=1334.0 disk_mb=0.24 nominal_gb=32.51
LARGE-REPORT test=TheChildren_OfTheNodeAk_AreTheLeafOfItsSuffixAndTheNextNode_AcrossTheBoundary(2147483647L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=1334.0 rss_anon_peak_mb=1334.0 disk_mb=0.46 nominal_gb=32.51
LARGE-REPORT test=TheInverseSuffixArray_AboveThePackHeapLimit_IsUnsupportedByName_NotAnOutOfMemoryError(2147483658L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=1334.0 rss_anon_peak_mb=1334.0 disk_mb=0.24 nominal_gb=32.51
LARGE-REPORT test=OpenIndex_LocatePagesAcross2To31_AndTheSequenceIsLazy(2147483648L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5428.9 rss_anon_peak_mb=5428.9 disk_mb=0.15 nominal_gb=32.25
LARGE-REPORT test=TheCountOfARun_OverTheGeneralGeneratedReaders_IsTheClosedForm(2147483658L) outcome=Passed seconds=0.10 rss_anon_start_mb=5416.2 rss_anon_peak_mb=5416.2 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheLcpAndTheLca_OfRanksAcrossTheBoundaries_AreTheRangeMinimumAndTheNodeOfTheCommonPrefix(a^4294967306) outcome=Passed seconds=0.14 rss_anon_start_mb=341.8 rss_anon_peak_mb=347.5 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheContractIndex_ExtendsRightAndCounts_WithRanksAndCountsAbove2To31(2147483647L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5431.9 rss_anon_peak_mb=5431.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=TheCountOfARun_ForK1To10000_IsTheClosedForm(2147483646L) outcome=Passed seconds=0.69 rss_anon_start_mb=5437.6 rss_anon_peak_mb=5447.2 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=OpenIndex_LocatePagesAcross2To31_AndTheSequenceIsLazy(2147483658L,Checked) outcome=Passed seconds=0.01 rss_anon_start_mb=5428.9 rss_anon_peak_mb=5428.9 disk_mb=0.15 nominal_gb=32.25
LARGE-REPORT test=TheInverseSuffixArray_AboveThePackHeapLimit_IsUnsupportedByName_NotAnOutOfMemoryError(2147483648L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=1334.0 rss_anon_peak_mb=1334.0 disk_mb=0.24 nominal_gb=32.51
LARGE-REPORT test=ThePowerReaders_AreTheClosedFormOfPowerOfA(2147483647L) outcome=Passed seconds=0.00 rss_anon_start_mb=5421.5 rss_anon_peak_mb=5421.5 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=AnAbsentPattern_OfAPeriodicText_IsAbsent_AtEverySize((a^3 b)* n=2147483658 (n = 2147483658)) outcome=Passed seconds=0.00 rss_anon_start_mb=5437.6 rss_anon_peak_mb=5437.6 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheSuffixLink_OfTheNodeAk_IsTheNodeAkMinus1_AcrossTheBoundary_WithNoHeap(2147483658L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=3380.8 rss_anon_peak_mb=3380.8 disk_mb=0.24 nominal_gb=32.51
LARGE-REPORT test=TheIndexOverTheContainer_IsMade_AndAnswersContains_AtTheEndsOfTheText(2147483646L,Checked) outcome=Passed seconds=0.00 rss_anon_start_mb=5431.9 rss_anon_peak_mb=5431.9 disk_mb=0.12 nominal_gb=24.25
LARGE-REPORT test=TheLcpAndTheLca_OfRanks_AcrossTheBoundary_AreTheMinimumOfTheTwo(2147483648L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=1334.0 rss_anon_peak_mb=1334.0 disk_mb=0.24 nominal_gb=32.51
LARGE-REPORT test=ThePowerReaders_AreTheClosedFormOfPowerOfA(8589934592L) outcome=Passed seconds=0.00 rss_anon_start_mb=5421.5 rss_anon_peak_mb=5421.5 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheIndexOverTheContainer_AtTheBoundary_RefusesTheInt32SurfaceByName_OrServesIt(2147483647L) outcome=Passed seconds=0.00 rss_anon_start_mb=5431.9 rss_anon_peak_mb=5431.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=TheSectionsLevel_OfTheLargestFourByteContainer_ReadsEveryByteOfThreeSectionsOf17Gb outcome=Passed seconds=29.74 rss_anon_start_mb=1722.9 rss_anon_peak_mb=1726.5 disk_mb=0.12 nominal_gb=48.50
LARGE-REPORT test=R10_TheContainerOfExactlyTheLimit_IsOpenedByTheFacadeEntries_AndAnswers outcome=Passed seconds=0.00 rss_anon_start_mb=5436.4 rss_anon_peak_mb=5436.4 disk_mb=0.15 nominal_gb=32.25
LARGE-REPORT test=TheFactors_OfAPeriodicText_AroundTheBoundaries2To31And2To32_AreFound((ab)^2147483653 (n = 4294967306)) outcome=Passed seconds=0.00 rss_anon_start_mb=5416.4 rss_anon_peak_mb=5416.4 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=AnAbsentPattern_OfAPeriodicText_IsAbsent_AtEverySize((ab)^1073741829 (n = 2147483658)) outcome=Passed seconds=0.00 rss_anon_start_mb=5437.6 rss_anon_peak_mb=5437.6 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=AnAbsentPattern_OfAPeriodicText_IsAbsent_AtEverySize((a^20 b)* n=8589934592 (n = 8589934592)) outcome=Passed seconds=0.00 rss_anon_start_mb=5437.6 rss_anon_peak_mb=5437.6 disk_mb=0.00 nominal_gb=0.00
LARGE-REPORT test=TheTraversalOfATextWhoseTableOfOccurrencesCannotExist_IsRefusedByName_BeforeTheFirstEvent(2147483647L,Trusted) outcome=Passed seconds=0.00 rss_anon_start_mb=5431.9 rss_anon_peak_mb=5431.9 disk_mb=0.11 nominal_gb=24.25
LARGE-REPORT test=ThePowerReaders_AreTheClosedFormOfPowerOfA(4294967306L) outcome=Passed seconds=0.00 rss_anon_start_mb=5421.5 rss_anon_peak_mb=5421.5 disk_mb=0.00 nominal_gb=0.00
```

