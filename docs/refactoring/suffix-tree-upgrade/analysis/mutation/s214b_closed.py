# Mutants of the audit of S2.14b (make_s214b_mutants.py) that survived the first pass and are killed since by a test added for them (id -> the test). Filled by the closing of the audit.
CLOSED = {
    's214b_W04': 'PositionBuffersTests.ABucketThatGrows_GivesEveryBufferThatItOutgrewBack',
    's214b_W11': 'PositionBuffersTests.AFailedSort_LeavesNothingOutstanding_AndAnEmptyPool (made again with a write buffer of 64 KB, so that the children of the root wait in memory when the fifth scan fails)',
    's214b_G09': 'GarbageBoundTests.TheSharedBound_ForcesTheCollectionThatDecommits_AfterTwoMegabytes',
}
