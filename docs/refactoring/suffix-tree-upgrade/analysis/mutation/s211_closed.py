# Mutants of the audit of S2.11 (make_s211_mutants.py) that survived the first pass and are killed since by a test added for them (id -> the test). Filled by the closing of the audit.
CLOSED = {
    's211_R04': 'FastaReaderTests.Ruling4_EveryLetterFromAToZ_IsFolded_AndNoOtherByteOfThePrintableRangeIs (the corpus had no z)',
    's211_S18': 'FastaBuildTests.AFastaThatChangesItsLengthBetweenThePasses_IsRefused_AndNothingIsLeft (the message of the reader\'s own count: the packer\'s checks refuse the same input with another message)',
    's211_S19': 'IngestBoundaryTests.AMemorySource_PackedAgainstTheScanOfAnotherLength_NamesTheTwoLengths (killed in stage 2: the class is not in the stage 1 filter of the mutant)',
    's211_D03': 'DocMapReaderUnitTests.AnEntry_ThatIsNotARecordTable_IsRefusedAsDamage("count 0 and a length that agrees")',
    's211_D08': 'DocMapReaderUnitTests.AnEntry_ThatIsNotARecordTable_IsRefusedAsDamage("param0 above the length"): the message names PARAM0 (the length arithmetic refuses the same entry with another message)',
    's211_D09': 'DocMapReaderUnitTests.AnEntry_ThatIsNotARecordTable_IsRefusedAsDamage("count wraps the length"): a count of r + 2^61 has the length of a table of r records modulo 2^64',
    's211_T13': 'DocMapTableTests.AStartThatDoesNotFitFourBytes_IsNotSupported_AndTheCompleteIsOnceOnly (the record after the close is one that would be in order)',
    's211_Y03': 'IngestOptionsTests.ThePlan_RefusesANegativeLengthOfTheTable',
    's211_B13': 'IngestResumeTests.AKeptTable_IsTheTableOfThisInput__NamesOfTheSameTotalLength_SoThatOnlyTheBytesOfTheTableDiffer (the names of the old test had another total length, so the layout alone refused the state)',
    's211_E01': 'IngestResumeTests.AKeptTable_IsTheTableOfThisInput__NamesOfTheSameTotalLength_SoThatOnlyTheBytesOfTheTableDiffer',
}
