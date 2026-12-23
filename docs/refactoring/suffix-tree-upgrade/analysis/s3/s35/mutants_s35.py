#!/usr/bin/env python3
"""S3.5, row R9: the hand-made single-site mutants of the new code (the seed rule, re-seeding, the finder, the stream, the options, the seed value) and the arguments of the equivalent ones.
A mutant is (id, what, file, old, new, nth, count, cells): `old` occurs exactly `count` times in `file` (default 1) and its `nth` occurrence (default 1) is replaced by `new`; `cells` names the cells that judge a mutant that
survives the default tests and the Exhaustive fixture (stage 3: `limit`, the sparse container above the stated n of the matching statistics)."""
SRC = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
VAL, OPT, RULE, FIND, STR = (SRC + f for f in ('Seed.cs', 'SeedOptions.cs', 'SeedRule.cs', 'SeedFinder.cs', 'SeedStream.cs'))

MUTANTS = []


def m(mid, what, path, old, new, nth=1, count=1, cells=''):
    MUTANTS.append((mid, what, path, old, new, nth, count, cells))


# ---------------------------------------------------------------------------------------------------------------- the seed value
m('S01', 'HasPositions: a seed of one occurrence has no positions (> for >=)', VAL, 'public bool HasPositions => Hi >= Lo;', 'public bool HasPositions => Hi > Lo;')
m('S02', 'ForwardQueryStart drops the length of the seed', VAL, 'queryLength - (QueryStart + Length)', 'queryLength - QueryStart')
m('S03', 'ForwardQueryStart maps the forward strand as the reverse one', VAL, 'Strand == Strand.Forward ? QueryStart', 'Strand != Strand.Forward ? QueryStart')
m('S04', 'ForwardQueryStart is off by one', VAL, 'queryLength - (QueryStart + Length)', 'queryLength - (QueryStart + Length - 1)')

# ---------------------------------------------------------------------------------------------------------------- the options
m('O01', 'a minimum length of 0 is accepted', OPT, 'value >= 1 ? value : throw new ArgumentOutOfRangeException(nameof(MinLength)', 'value >= 0 ? value : throw new ArgumentOutOfRangeException(nameof(MinLength)')
m('O02', 'a minimum of 0 occurrences is accepted', OPT, 'value >= 1 ? value : throw new ArgumentOutOfRangeException(nameof(MinOccurrences)', 'value >= 0 ? value : throw new ArgumentOutOfRangeException(nameof(MinOccurrences)')
m('O03', 'a maximum of 0 occurrences is refused', OPT, 'value >= 0 ? value : throw new ArgumentOutOfRangeException(nameof(MaxOccurrences)', 'value > 0 ? value : throw new ArgumentOutOfRangeException(nameof(MaxOccurrences)')
m('O04', 'a maximum of -1 occurrences is accepted', OPT, 'value >= 0 ? value : throw new ArgumentOutOfRangeException(nameof(MaxOccurrences)', 'value >= -1 ? value : throw new ArgumentOutOfRangeException(nameof(MaxOccurrences)')
m('O05', 'a re-seed factor of 0 is refused', OPT, 'value >= 0 && double.IsFinite(value)', 'value > 0 && double.IsFinite(value)')
m('O06', 'an infinite re-seed factor is accepted', OPT, 'value >= 0 && double.IsFinite(value)', 'value >= 0')
m('O07', 'the default minimum of occurrences is 2', OPT, 'private readonly long _minOccurrences = 1;', 'private readonly long _minOccurrences = 2;')
m('O08', 'the default maximum of occurrences is 1000', OPT, 'private readonly long _maxOccurrences = long.MaxValue;', 'private readonly long _maxOccurrences = 1000;')
m('O09', 'the constructor sets the minimum length one higher', OPT, '=> MinLength = minLength;', '=> MinLength = minLength + 1;')

# ---------------------------------------------------------------------------------------------------------------- the state of the rule
m('R01', 'the state takes the minimum length one higher', RULE, 'MinLength = options.MinLength;', 'MinLength = options.MinLength + 1;')
m('R02', 'the state takes no maximum of occurrences', RULE, 'MaxOccurrences = options.MaxOccurrences;', 'MaxOccurrences = long.MaxValue;')
m('R03', 're-seeding is on with the factor 0', RULE, 'Reseeds = options.ReseedFactor > 0;', 'Reseeds = options.ReseedFactor >= 0;')
m('R04', 'the split length drops the rounding term', RULE, '((options.MinLength * options.ReseedFactor) + 0.499)', '(options.MinLength * options.ReseedFactor)')
m('R05', 'the split length rounds by one half (not by .499)', RULE, '(options.MinLength * options.ReseedFactor) + 0.499)', '(options.MinLength * options.ReseedFactor) + 0.5)')
m('R06', 'the split length with re-seeding off is 0', RULE, ': long.MaxValue;\n        Strand = strand;', ': 0;\n        Strand = strand;')

# ---------------------------------------------------------------------------------------------------------------- the navigator of the minimum of occurrences and the window
m('M01', 'a child needs one occurrence more than the minimum', RULE, 'child.Hi - child.Lo + 1 >= minimum', 'child.Hi - child.Lo + 1 > minimum')
m('M02', 'the count of a child is taken one short', RULE, 'child.Hi - child.Lo + 1 >= minimum', 'child.Hi - child.Lo >= minimum')
m('M03', 'the minimum of occurrences is ignored', RULE, 'child.Hi - child.Lo + 1 >= minimum', 'child.Hi - child.Lo + 1 >= Math.Min(minimum, 1)')
m('M04', 'the navigator of the walk reads the text one position on', RULE, 'public int TextAt(long position) => _inner.TextAt(position);', 'public int TextAt(long position) => _inner.TextAt(position + 1);')
m('W01', 'the window is one symbol short', RULE, 'public readonly long Length => last.End;', 'public readonly long Length => last.End - 1;')
m('W02', 'the window reads one symbol of the first seed too far', RULE, 'if (index < first.End) span = first;', 'if (index <= first.End) span = first;')
m('W03', 'the window reads one symbol of the second seed too far', RULE, 'else if (index < second.End) span = second;', 'else if (index <= second.End) span = second;')
m('W04', 'the window reads the text one position on', RULE, 'return _navigator.TextAt(span.Position + (index - span.Start));', 'return _navigator.TextAt(span.Position + (index - span.Start) + 1);')
m('W05', 'the window never reads the second seed', RULE, 'else if (index < second.End) span = second;', 'else if (index < 0) span = second;')

# ---------------------------------------------------------------------------------------------------------------- the rule of the second pass
m('F01', 'a re-seed of exactly the minimum length is dropped', RULE, 'if (length >= minLength && end > _previousEnd', 'if (length > minLength && end > _previousEnd')
m('F02', 'a match contained in the one before is a re-seed (>= for >)', RULE, 'end > _previousEnd && queryStart <= middle', 'end >= _previousEnd && queryStart <= middle')
m('F03', 'a match that starts at the middle does not cover it', RULE, 'queryStart <= middle && end > middle', 'queryStart < middle && end > middle')
m('F04', 'a match that ends at the middle covers it', RULE, 'queryStart <= middle && end > middle', 'queryStart <= middle && end >= middle')
m('F05', 'a re-seed is not flagged', RULE, 'ref User, queryStart, length, lo, hi, true);', 'ref User, queryStart, length, lo, hi, false);')
m('F06', 'the maximum of occurrences does not apply to re-seeds', RULE, 'SeedRule.Emit(maxOccurrences, strand', 'SeedRule.Emit(Math.Max(maxOccurrences, long.MaxValue), strand')
m('F07', 'the right end of the match before is not kept in the second pass', RULE, '        _previousEnd = end;\n    }\n}\n\n/// <summary>\n/// The SMEM rule', '        _previousEnd = 0;\n    }\n}\n\n/// <summary>\n/// The SMEM rule')

# ---------------------------------------------------------------------------------------------------------------- the SMEM rule
m('T01', 'a seed of exactly the minimum length is dropped', RULE, 'if (length >= state.MinLength && end > state.PreviousEnd)', 'if (length > state.MinLength && end > state.PreviousEnd)')
m('T02', 'a match contained in the one before is a seed (>= for >)', RULE, 'if (length >= state.MinLength && end > state.PreviousEnd)', 'if (length >= state.MinLength && end >= state.PreviousEnd)')
m('T03', 'every start of the minimum length is a seed (no containment rule)', RULE, 'if (length >= state.MinLength && end > state.PreviousEnd)', 'if (length >= state.MinLength && end > 0)')
m('T04', 'the right end of the start before is taken as its start', RULE, 'state.PreviousEnd = end;', 'state.PreviousEnd = start;')
m('T05', 're-seeding does not record the seeds when it is on', RULE, 'if (state.Reseeds) Remember(', 'if (!state.Reseeds) Remember(')
m('T06', 'a middle is processed when the start is at or beyond it', RULE, '.Middle == start) Reseed(', '.Middle <= start) Reseed(')
m('T07', 'a middle is processed one start late', RULE, '.Middle == start) Reseed(', '.Middle == start - 1) Reseed(')
m('T08', 'at most one middle per start', RULE, 'while (state.PendingCount > 0 && Ring(ref state)', 'if (state.PendingCount > 0 && Ring(ref state)')

# ---------------------------------------------------------------------------------------------------------------- the emission
m('E01', 'the count is one short', RULE, 'long count = hi - lo + 1;\n        if (count > maxOccurrences)', 'long count = hi - lo;\n        if (count > maxOccurrences)')
m('E02', 'a seed of exactly the maximum is withheld', RULE, 'if (count > maxOccurrences)', 'if (count >= maxOccurrences)')
m('E03', 'the withheld interval starts at 1', RULE, '            lo = 0;\n            hi = -1;', '            lo = 1;\n            hi = -1;')
m('E04', 'the withheld interval ends at 0 (one position)', RULE, '            lo = 0;\n            hi = -1;', '            lo = 0;\n            hi = 0;')
m('E05', 'every seed is flagged as of the first pass', RULE, 'sink.Add(new Seed(strand, start, length, count, lo, hi, reseed));', 'sink.Add(new Seed(strand, start, length, count, lo, hi, reseed && start < 0));')
m('E06', 'the strand of a seed is always forward', RULE, 'sink.Add(new Seed(strand, start, length, count, lo, hi, reseed));', 'sink.Add(new Seed(strand - (int)strand, start, length, count, lo, hi, reseed));')
m('E07', 'the length of a seed is one short', RULE, 'sink.Add(new Seed(strand, start, length, count, lo, hi, reseed));', 'sink.Add(new Seed(strand, start, length - 1, count, lo, hi, reseed));')

# ---------------------------------------------------------------------------------------------------------------- the cover and the pending middles
m('C01', 'the occurrence of a seed is read at the last rank (any occurrence reads the same letters)', RULE, 'long position = index.Sa[lo];', 'long position = index.Sa[hi];')
m('C02', 'the rank is taken as the position of the occurrence', RULE, 'long position = index.Sa[lo];', 'long position = lo;')
m('C03', 'a position at the end of the text is accepted', RULE, '(ulong)position >= (ulong)index.TextLength', '(ulong)position > (ulong)index.TextLength')
m('C04', 'the check of a damaged position is dropped', RULE, 'if (index.IsMapped && (ulong)position >= (ulong)index.TextLength)', 'if (index.IsMapped && position < 0)')
m('C05', 'a seed is never replaced while there are fewer than three kept', RULE, 'if (covered >= 2 && start <= state.Cover[covered - 2].End)', 'if (covered >= 3 && start <= state.Cover[covered - 2].End)')
m('C06', 'a seed that starts exactly at the end of the one before the last does not replace the last', RULE, 'start <= state.Cover[covered - 2].End', 'start < state.Cover[covered - 2].End')
m('C07', 'a seed replaces the last whenever it overlaps it', RULE, 'start <= state.Cover[covered - 2].End', 'start <= state.Cover[covered - 1].End')
m('C08', 'the replacement writes over the one before the last', RULE, 'state.Cover[covered - 1] = span;', 'state.Cover[covered - 2] = span;')
m('C09', 'an added seed is not counted', RULE, 'else state.Cover[state.Covered++] = span;', 'else state.Cover[state.Covered] = span;')
m('C10', 'the least middle that can come is a whole split length on (drops what is needed)', RULE, 'long floor = start + (state.SplitLength >> 1);', 'long floor = start + state.SplitLength;')
m('C11', 'the least middle that can come is the start (keeps more than needed)', RULE, 'long floor = start + (state.SplitLength >> 1);', 'long floor = start;')
m('C12', 'a seed that ends at the floor is not dropped', RULE, 'state.Cover[1].End <= floor', 'state.Cover[1].End < floor')
m('C13', 'the first kept seed is dropped when it alone ends at or before the floor', RULE, 'state.Cover[1].End <= floor', 'state.Cover[0].End <= floor')
m('C14', 'the shift of the kept seeds skips one', RULE, 'for (int i = 1; i < state.Covered; i++) state.Cover[i - 1] = state.Cover[i];', 'for (int i = 2; i < state.Covered; i++) state.Cover[i - 1] = state.Cover[i];')
m('C15', 'the dropped seed stays counted', RULE, '            state.Covered--;\n        }', '        }')
m('C16', 'a seed of exactly the split length is not re-seeded', RULE, 'if (end - start < state.SplitLength ||', 'if (end - start <= state.SplitLength ||')
m('C17', 'a seed of exactly the split width is not re-seeded', RULE, 'count > SeedFinder.ReseedSplitWidth) return;', 'count >= SeedFinder.ReseedSplitWidth) return;')
m('C18', 'the split width is not applied', RULE, ' || count > SeedFinder.ReseedSplitWidth) return;', ') return;')
m('C19', 'the middle is rounded up', RULE, 'long middle = start + ((end - start) >> 1);', 'long middle = start + ((end - start + 1) >> 1);')
m('C20', 'the middle is a quarter of the seed', RULE, 'long middle = start + ((end - start) >> 1);', 'long middle = start + ((end - start) >> 2);')
m('C21', 'a seed that ends at the middle is taken as covering it', RULE, 'while (state.Cover[at].End <= middle) at++;', 'while (state.Cover[at].End < middle) at++;')
m('C22', 'the seed before the covering one is not used when it is the only one before', RULE, 'at > 0 && second.Start <= state.Cover[at - 1].End', 'at > 1 && second.Start <= state.Cover[at - 1].End')
m('C23', 'a seed that touches the covering one is not used', RULE, 'second.Start <= state.Cover[at - 1].End', 'second.Start < state.Cover[at - 1].End')
m('C24', 'the window starts at the covering seed (the one before is not used)', RULE, 'SeedSpan first = at > 0 && second.Start <= state.Cover[at - 1].End ? state.Cover[at - 1] : second;', 'SeedSpan first = second;')
m('C25', 'the second pass needs no more occurrences than the seed has', RULE, 'new SeedPending(middle, count + 1, first, second)', 'new SeedPending(middle, count, first, second)')
m('C26', 'the second pass needs two more occurrences', RULE, 'new SeedPending(middle, count + 1, first, second)', 'new SeedPending(middle, count + 2, first, second)')
m('C27', 'the two seeds of the window are swapped', RULE, 'new SeedPending(middle, count + 1, first, second)', 'new SeedPending(middle, count + 1, second, first)')
m('C28', 'the window has the first seed twice', RULE, 'new SeedPending(middle, count + 1, first, second)', 'new SeedPending(middle, count + 1, first, first)')

# ---------------------------------------------------------------------------------------------------------------- the ring
m('P01', 'the ring grows one entry late (the newest overwrites the oldest)', RULE, 'if (state.PendingCount == ring.Length)', 'if (state.PendingCount > ring.Length)')
m('P02', 'the cap of the pending middles is twice as high', RULE, 'if (ring.Length >= SeedFinder.MaxPendingReseeds)', 'if (ring.Length > SeedFinder.MaxPendingReseeds)')
m('P03', 'a grown ring copies from 0, not from the head', RULE, 'larger[i] = ring[(state.PendingHead + i) % ring.Length];', 'larger[i] = ring[i];')
m('P04', 'a grown ring keeps the old head', RULE, '            state.PendingHead = 0;\n', '')
m('P05', 'an entry is written without the head', RULE, 'ring[(state.PendingHead + state.PendingCount) % ring.Length] = pending;', 'ring[state.PendingCount % ring.Length] = pending;')
m('P06', 'an added entry is not counted', RULE, '        state.PendingCount++;\n', '')
m('P07', 'the grown ring is never used', RULE, 'if (state.Pending is { } grown) return grown;', 'if (state.PendingCount < 0) return state.Pending;')
m('P08', 'the processed middle stays at the head', RULE, 'state.PendingHead = (state.PendingHead + 1) % ring.Length;', 'state.PendingHead %= ring.Length;')
m('P09', 'the processed middle stays counted', RULE, '        state.PendingCount--;\n', '')

# ---------------------------------------------------------------------------------------------------------------- the second pass
m('Q01', 'the second pass needs one occurrence less', RULE, 'new MinOccurrenceNavigator<TNav>(navigator, pending.MinOccurrences)', 'new MinOccurrenceNavigator<TNav>(navigator, pending.MinOccurrences - 1)')
m('Q02', 'the second pass needs one occurrence more', RULE, 'new MinOccurrenceNavigator<TNav>(navigator, pending.MinOccurrences)', 'new MinOccurrenceNavigator<TNav>(navigator, pending.MinOccurrences + 1)')
m('Q03', 'the window ends at the oldest kept seed', RULE, 'pending.Second, state.Cover[state.Covered - 1]);', 'pending.Second, state.Cover[0]);')
m('Q04', 'the second pass starts at the covering seed, not at the window start', RULE, 'from.Start = pending.First.Start;', 'from.Start = pending.Second.Start;')
m('Q05', 'the second pass starts at 0', RULE, 'from.Start = pending.First.Start;', 'from.Start = 0;')
m('Q06', 'the second pass leaves the last starts undecided', RULE, 'MsEngine.Run(ref walk, ref from, ref window, true, ref filter);', 'MsEngine.Run(ref walk, ref from, ref window, false, ref filter);')
m('Q07', 'the second pass reports matches of one letter', RULE, 'new ReseedSink<TSink>(pending.Middle, state.MinLength,', 'new ReseedSink<TSink>(pending.Middle, 1,')
m('Q08', 'a sink that holds values does not get the re-seeds back', RULE, '        sink = filter.User;\n    }\n}', '    }\n}')

# ---------------------------------------------------------------------------------------------------------------- the finder
m('A01', 'the split width is 11', FIND, 'public const long ReseedSplitWidth = 10;', 'public const long ReseedSplitWidth = 11;')
m('A02', 'the split width is 9', FIND, 'public const long ReseedSplitWidth = 10;', 'public const long ReseedSplitWidth = 9;')
m('A03', 'the cap of pending middles is 2^15', FIND, 'public const int MaxPendingReseeds = 1 << 16;', 'public const int MaxPendingReseeds = 1 << 15;')
m('A04', 'a null tree is not refused by the finder', FIND, '        ArgumentNullException.ThrowIfNull(tree);\n', '')
m('A05', 'null options are not refused by the finder', FIND, '        ArgumentNullException.ThrowIfNull(options);\n', '')
m('A06', 'the finder does not check the limits of a container', FIND, '        MsLimits.Ensure(_index);\n', '', cells='limit')
m('A07', 'the finder walks every index over the long views (same answers)', FIND, '_narrow = MsNavigators.UsesNarrow(_index);', '_narrow = false;')
m('A08', 'the constructor does not register with the reader gate', FIND, '        Options = options;\n        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();', '        Options = options;')
m('A09', 'the forward call does not register with the reader gate', FIND, '        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();\n        RunStrand(new SpanQuery(query), Strand.Forward, ref sink);', '        RunStrand(new SpanQuery(query), Strand.Forward, ref sink);')
m('A10', 'the strand call does not register with the reader gate', FIND, '        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();\n        if (mode != StrandMode.Reverse)', '        if (mode != StrandMode.Reverse)')
m('A11', 'the forward call reports the reverse strand', FIND, '        RunStrand(new SpanQuery(query), Strand.Forward, ref sink);\n    }', '        RunStrand(new SpanQuery(query), Strand.Reverse, ref sink);\n    }')
m('A12', 'a null alphabet is not refused', FIND, '        ArgumentNullException.ThrowIfNull(alphabet);\n', '')
m('A13', 'an undefined mode is not refused', FIND, '        MatchingStatistics.ValidateMode(mode);\n', '')
m('A14', 'the complement is checked for Both only', FIND, 'if (mode != StrandMode.Forward) MatchingStatistics.RequireComplements(query, alphabet);', 'if (mode == StrandMode.Both) MatchingStatistics.RequireComplements(query, alphabet);')
m('A15', 'Both loses the forward strand', FIND, 'if (mode != StrandMode.Reverse) RunStrand(new SpanQuery(query), Strand.Forward, ref sink);', 'if (mode == StrandMode.Forward) RunStrand(new SpanQuery(query), Strand.Forward, ref sink);')
m('A16', 'Both loses the reverse strand', FIND, 'if (mode != StrandMode.Forward) RunStrand(new ReverseComplementQuery', 'if (mode == StrandMode.Reverse) RunStrand(new ReverseComplementQuery')
m('A17', 'the reverse strand is reported as forward', FIND, 'RunStrand(new ReverseComplementQuery(query, alphabet), Strand.Reverse, ref sink);', 'RunStrand(new ReverseComplementQuery(query, alphabet), Strand.Forward, ref sink);')
m('A18', 'the reverse strand walks the query as it is', FIND, 'RunStrand(new ReverseComplementQuery(query, alphabet), Strand.Reverse, ref sink);', 'RunStrand(new SpanQuery(query), Strand.Reverse, ref sink);')
m('A19', 'the finder ignores the minimum of occurrences', FIND, 'new MinOccurrenceNavigator<TNav>(navigator, options.MinOccurrences)', 'new MinOccurrenceNavigator<TNav>(navigator, 1)')
m('A20', 'a sink that holds values is not given back', FIND, '        sink = rule.User;\n    }', '    }')

# ---------------------------------------------------------------------------------------------------------------- the stream
m('B01', 'a null tree is not refused by the stream', STR, '        ArgumentNullException.ThrowIfNull(tree);\n', '')
m('B02', 'null options are not refused by the stream', STR, '        ArgumentNullException.ThrowIfNull(options);\n', '')
m('B03', 'the stream is created without the reader gate', STR, '        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();\n        EsaIndex index = tree.Index;', '        EsaIndex index = tree.Index;')
m('B04', 'the stream does not check the limits of a container', STR, '        MsLimits.Ensure(index);\n', '', cells='limit')
m('B05', 'the stream drops the query offset', STR, 'return new SeedStream(new Core<NarrowMsNavigator>(tree, MsNavigators.Narrow(index), options, strand, alphabet, queryOffset));', 'return new SeedStream(new Core<NarrowMsNavigator>(tree, MsNavigators.Narrow(index), options, strand, alphabet, 0));')
m('B06', 'the stream reports the forward strand for both', STR, '_state = new SeedState(options, strand);', '_state = new SeedState(options, Strand.Forward);')
m('B07', 'the stream ignores the minimum of occurrences', STR, 'new MinOccurrenceNavigator<TNav>(navigator, options.MinOccurrences)', 'new MinOccurrenceNavigator<TNav>(navigator, 1)')
m('B08', 'the walk of the stream does not register with the tree', STR, 'CreateOver(new MinOccurrenceNavigator<TNav>(navigator, options.MinOccurrences), tree, strand', 'CreateOver(new MinOccurrenceNavigator<TNav>(navigator, options.MinOccurrences), null, strand')
m('B09', 'Feed does not give a sink that holds values back', STR, '            Walk.Feed(chunk, ref rule);\n            sink = rule.User;', '            Walk.Feed(chunk, ref rule);')
m('B10', 'Finish does not give a sink that holds values back', STR, '            Walk.Finish(ref rule);\n            sink = rule.User;', '            Walk.Finish(ref rule);')
m('B11', 'Dispose does nothing', STR, 'public void Dispose() => _core.Walk.Dispose();', 'public void Dispose() => GC.KeepAlive(_core);')
m('B12', 'Consumed is one too high', STR, 'public long Consumed => _core.Walk.Consumed;', 'public long Consumed => _core.Walk.Consumed + 1;')

# the arguments of the mutants that cannot be told apart from the product by any answer
EQUIVALENT = {
    'R06': 'the split length is read only by Remember, which runs only when re-seeding is on; its value with re-seeding off changes nothing',
    'T06': 'every start has exactly one event, in ascending order, and a middle is at or after the start whose seed recorded it: the start equals the middle before it can exceed it, so <= and == pick the same event',
    'T08': 'the middles of two seeds are different numbers (starts and ends both increase by at least 1, so the sum of the two grows by at least 2): at most one pending middle per start',
    'C01': 'every rank of the interval is an occurrence of the seed, and the window reads the letters of the seed only: any occurrence reads the same letters',
    'C05': 'the cover keeps one more seed in some states; the four slots still suffice (a new seed starts at or before the start of the event, which lies before the end of every kept seed that holds the floor, so from the third on it replaces the last) and the window starts at or before where it started, which only adds work to the second pass',
    'C06': 'a seed that starts exactly where the one before the last ends shares no point with it (half-open intervals): keeping the last one too keeps the property that at most two kept seeds hold any one point, so four slots suffice; the window is the same or starts earlier',
    'C11': 'the start of the event is also a lower bound of every middle that can still come, a weaker one: more seeds are kept (still within the four slots, by the same property of the greedy cover), and the window starts at the same seed or an earlier one',
    'C12': 'a seed that ends exactly at the floor is kept one event longer; it cannot share a point with two later kept seeds (greedy property), so the slots suffice, and every match that covers a later middle still starts after it',
    'C21': 'a covering seed that ends exactly at the middle is taken as the second seed of the window: the window then starts at it or earlier (never later than needed) and the latest seed, which starts at or before the middle, still covers the letters from the middle on',
    'A07': 'the long views answer as the 32-bit views on every index that both serve (the walk is one loop; S3.4 compares the two): only speed differs',
}
# survivors that no answer can tell apart but that are not equivalent in the code: the reason why no test reaches the difference
ARGUED_SURVIVORS = {
    'C03': 'a second line of defence that the walk does not reach: the seed exists only if the walk has read the suffix-array entry of its first rank (the child key or an edge symbol of that node) and matched a letter there; a position at or beyond the end reads as no letter, so the walk itself loses the seed before re-seeding reads the entry (SeedDamageTests: no wrong answer in 531 damaged containers)',
    'C04': 'the same as C03',
}
