#!/usr/bin/env python3
"""S3.4, row R9: the hand-made single-site mutants of the new code (the locus walk of the matching statistics: the loop, the two navigators, the stream, the strands, the anchors as a sink, the limits), and the arguments of
the equivalent ones. A mutant is (id, what, file, old, new, nth, count, cells): `old` occurs exactly `count` times in `file` (default 1) and its `nth` occurrence (default 1) is replaced by `new`; `cells` names the group of
cells that judges a mutant that survives the default stage (stage 3: `Large` cells over generated sections or over the chain navigator, seconds to minutes; `limit`: the sparse container above the stated n).
Every `long` that holds a position, a length, a depth, a rank or an offset and that the walk passes around has a mutant that narrows it with an `(int)` cast (ids N..), and so has every comparison of the loop that decides
a start (off-by-one at a chunk border, the threshold l - 1 of the suffix link, the interval of an empty match, the strand mapping, the sink arguments, the anchor peak rule)."""
SRC = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
ENG, NAV, MS, ANC, STR, LIM = (SRC + f for f in ('MsEngine.cs', 'MsNavigators.cs', 'MatchingStatistics.cs', 'MatchingStatisticsAnchorSink.cs', 'MatchingStatisticsStream.cs', 'MsLimits.cs'))

M = []


def m(mid, what, path, old, new, nth=1, count=1, cells=''):
    M.append((mid, what, path, old, new, nth, count, cells))


# ---------------------------------------------------------------------------------------------------------------- MsEngine: the one loop
m('E01', 'the extension loop reads one symbol too far (<= for <)', ENG, 'while (s + length < n)', 'while (s + length <= n)')
m('E02', 'inside an edge at the node depth (<= for <): a child lookup is replaced by an edge read', ENG, 'if (length < node.Depth)', 'if (length <= node.Depth)')
m('E03', 'the edge symbol is read one position on', ENG, 'nav.TextAt(node.Pos + length) != symbol', 'nav.TextAt(node.Pos + length + 1) != symbol')
m('E04', 'the edge symbol must differ (inverted)', ENG, 'nav.TextAt(node.Pos + length) != symbol', 'nav.TextAt(node.Pos + length) == symbol')
m('E06', 'the match grows by two', ENG, '                length++;\n            }', '                length += 2;\n            }')
m('E07', 'a start is left undecided when the call is final (the stall rule inverted)', ENG, 'if (!final && s + length == n) break;', 'if (final && s + length == n) break;')
m('E08', 'a start is left undecided one symbol before the end of the chunk', ENG, 'if (!final && s + length == n) break;', 'if (!final && s + length == n - 1) break;')
m('E09', 'a start is never left undecided: it is decided at the border (the match could still grow)', ENG, 'if (!final && s + length == n) break;', 'if (!final && s + length == n + 1) break;')
m('E10', 'the interval of an empty match ends at 0 (count 1)', ENG, 'sink.Add(offset + s, 0, 0, -1);', 'sink.Add(offset + s, 0, 0, 0);')
m('E11', 'the interval of an empty match starts at 1', ENG, 'sink.Add(offset + s, 0, 0, -1);', 'sink.Add(offset + s, 0, 1, -1);')
m('E12', 'the query start of an empty match drops the offset of the stream', ENG, 'sink.Add(offset + s, 0, 0, -1);', 'sink.Add(s, 0, 0, -1);')
m('E13', 'the query start of a match drops the offset of the stream', ENG, 'sink.Add(offset + s, length, node.Lo, node.Hi);', 'sink.Add(s, length, node.Lo, node.Hi);')
m('E14', 'the interval is handed over with its bounds swapped', ENG, 'sink.Add(offset + s, length, node.Lo, node.Hi);', 'sink.Add(offset + s, length, node.Hi, node.Lo);')
m('E15', 'the length of the match is handed over one short', ENG, 'sink.Add(offset + s, length, node.Lo, node.Hi);', 'sink.Add(offset + s, length - 1, node.Lo, node.Hi);')
m('E16', 'the match shortens by two at the link', ENG, '            length--;\n            if (length == 0)', '            length -= 2;\n            if (length == 0)')
m('E17', 'the match does not shorten at the link', ENG, '            length--;\n            if (length == 0)', '            if (length == 0)')
m('E19', 'the threshold of the link is l (the match before the shortening), not l - 1', ENG, 'nav.Link(in node, length, out MsLocus target);', 'nav.Link(in node, length + 1, out MsLocus target);')
m('E20', 'the threshold of the link is l - 2', ENG, 'nav.Link(in node, length, out MsLocus target);', 'nav.Link(in node, length - 1, out MsLocus target);')
m('E21', 'the locus after the link is not taken', ENG, '                node = target;', '                _ = target;')
m('E23', 'the next start is skipped (s += 2)', ENG, '            s++;\n        }\n\n        state.Start = s;', '            s += 2;\n        }\n\n        state.Start = s;')
m('E24', 'the start under decision is not kept in the state', ENG, 'state.Start = s;', 'state.Start = 0;')
m('E25', 'the match length is not kept in the state', ENG, 'state.Length = length;', 'state.Length = 0;')
m('E26', 'the locus is not kept in the state', ENG, 'state.Locus = node;', 'state.Locus = MsLocus.Root(nav.TextLength);')
m('E27', 'the state is read with a match length of 1', ENG, 'long length = state.Length;', 'long length = 1;')
m('E28', 'the state is read without the offset of the stream', ENG, 'long offset = state.Offset;', 'long offset = 0;')
m('E29', 'the start is read from 0 in every call', ENG, 'long s = state.Start;', 'long s = 0;')
m('E30', 'the one call is not final (the last start is left undecided)', ENG, 'Run(ref nav, ref state, ref q, true, ref sink);', 'Run(ref nav, ref state, ref q, false, ref sink);')
m('E31', 'the state of a stream begins with the offset 1', ENG, 'internal static MsState Begin(long textLength, long offset) => new() { Locus = MsLocus.Root(textLength), Offset = offset };', 'internal static MsState Begin(long textLength, long offset) => new() { Locus = MsLocus.Root(textLength), Offset = offset + 1 };')
m('E33', 'the outer loop runs one start too far (<= for <)', ENG, '        while (s < n)\n        {', '        while (s <= n)\n        {')

# ---------------------------------------------------------------------------------------------------------------- the locus
m('V01', 'the root of a text of n symbols has no last-child flag', NAV, 'internal static MsLocus Root(long n) => new(0, n, 0, n, true);', 'internal static MsLocus Root(long n) => new(0, n, 0, n, false);')
m('V02', 'the root interval ends at n - 1', NAV, 'internal static MsLocus Root(long n) => new(0, n, 0, n, true);', 'internal static MsLocus Root(long n) => new(0, n - 1, 0, n, true);')

# ---------------------------------------------------------------------------------------------------------------- the 32-bit views
m('V10', 'narrow TextAt: the position n is a symbol (<= for <)', NAV, 'public int TextAt(long position) => (ulong)position < (ulong)_n ? _text[(int)position] : -1;', 'public int TextAt(long position) => (ulong)position <= (ulong)_n ? _text[(int)position] : -1;')
m('V11', 'narrow TextAt: no terminator beyond the end', NAV, 'public int TextAt(long position) => (ulong)position < (ulong)_n ? _text[(int)position] : -1;', 'public int TextAt(long position) => (ulong)position < (ulong)_n ? _text[(int)position] : 0;')
m('V12', 'narrow TryChild: the child interval is read with its bounds swapped', NAV, 'child = new MsLocus(c.Lb, c.Rb, c.Depth, c.Pos, c.LastChild);', 'child = new MsLocus(c.Rb, c.Lb, c.Depth, c.Pos, c.LastChild);', nth=1, count=2)
m('V13', 'narrow TryChild: the child depth is its parent depth', NAV, 'child = new MsLocus(c.Lb, c.Rb, c.Depth, c.Pos, c.LastChild);', 'child = new MsLocus(c.Lb, c.Rb, c.ParentDepth, c.Pos, c.LastChild);', nth=1, count=2)
m('V15', 'narrow TryChild: the child is the last child when it is not', NAV, 'child = new MsLocus(c.Lb, c.Rb, c.Depth, c.Pos, c.LastChild);', 'child = new MsLocus(c.Lb, c.Rb, c.Depth, c.Pos, !c.LastChild);', nth=1, count=2)
m('V16', 'narrow TryChild: the node is handed to the navigator without its last-child flag', NAV, 'new EsaNode((int)node.Lo, (int)node.Hi, (int)node.Depth, 0, (int)node.Pos, node.LastChild)', 'new EsaNode((int)node.Lo, (int)node.Hi, (int)node.Depth, 0, (int)node.Pos, true)')
m('V17', 'narrow TryChild: the node is handed to the navigator one symbol too deep', NAV, 'new EsaNode((int)node.Lo, (int)node.Hi, (int)node.Depth, 0, (int)node.Pos, node.LastChild)', 'new EsaNode((int)node.Lo, (int)node.Hi, (int)node.Depth + 1, 0, (int)node.Pos, node.LastChild)')
m('V20', 'narrow Link: the second bound reads PSI of the first rank', NAV, 'int b = lo == hi ? a : (int)_pack.Psi(hi, Member);', 'int b = lo == hi ? a : (int)_pack.Psi(lo, Member);')
m('V22', 'narrow Link: the first bound reads PSI of the last rank', NAV, 'int a = (int)_pack.Psi(lo, Member);', 'int a = (int)_pack.Psi(hi, Member);')
m('V23', 'narrow Link: the verification of PSI compares with the position, not the position plus one', NAV, '_sa[a] != (int)node.Pos + 1', '_sa[a] != (int)node.Pos')
m('V24', 'narrow Link: the verification of the second bound is dropped', NAV, ' || _sa[b] != _sa[hi] + 1))', '))')
m('V26', 'narrow Link: the pyramid is asked for the threshold plus one', NAV, '_pyramid.Borders(a, b, (int)t, out int left', '_pyramid.Borders(a, b, (int)t + 1, out int left')
m('V27', 'narrow Link: the pyramid is asked for the threshold minus one', NAV, '_pyramid.Borders(a, b, (int)t, out int left', '_pyramid.Borders(a, b, (int)t - 1, out int left')
m('V29', 'narrow Link: the parent depth is the smaller of the two borders', NAV, 'int parentDepth = Math.Max(leftValue, rightValue);', 'int parentDepth = Math.Min(leftValue, rightValue);')
m('V30', 'narrow Link: the position is read at the right border', NAV, 'int pos = _sa[left];', 'int pos = _sa[Math.Min(right, _n)];')
m('V31', 'narrow Link: the last-child flag is the other way', NAV, 'bool lastChild = leftValue > rightValue;', 'bool lastChild = leftValue < rightValue;', nth=1, count=2)
m('V33', 'narrow Link: the last rank of the interval is the right border', NAV, 'int last = right - 1;', 'int last = right;')
m('V34', 'narrow Link: a leaf has the depth of its suffix without the terminator', NAV, 'depth = _n - pos + 1;', 'depth = _n - pos;', nth=1, count=2)
m('V36', 'narrow Link: the first l-index is read with the other last-child flag', NAV, 'int first = _child.FirstLIndex(left, last, lastChild);', 'int first = _child.FirstLIndex(left, last, !lastChild);')
m('V37', 'narrow Link: the depth is the LCP value before the first l-index', NAV, 'depth = _lcp[first];', 'depth = _lcp[first - 1];')
m('V40', 'narrow Link: the check of a damaged parent depth is dropped (a container whose pyramid is damaged is walked)', NAV, 'if (_mapped && (parentDepth >= t || (uint)left > (uint)_n)) throw Damaged();', 'if (_mapped && ((uint)left > (uint)_n)) throw Damaged();')
m('V43', 'narrow Link: the check of the PSI values against the text length is dropped', NAV, 'if (_mapped && ((uint)a > (uint)_n || (uint)b > (uint)_n || b < a)) throw Damaged();', '')

# ---------------------------------------------------------------------------------------------------------------- the long views
m('W10', 'long TextAt: the position n is a symbol (<= for <)', NAV, 'public int TextAt(long position) => (ulong)position < (ulong)_n ? _text.At(position) : -1;', 'public int TextAt(long position) => (ulong)position <= (ulong)_n ? _text.At(position) : -1;')
m('W11', 'long TextAt: a negative position is a symbol (the unsigned comparison dropped)', NAV, 'public int TextAt(long position) => (ulong)position < (ulong)_n ? _text.At(position) : -1;', 'public int TextAt(long position) => position < _n ? _text.At(position) : -1;')
m('W12', 'long TryChild: the child interval is read with its bounds swapped', NAV, 'child = new MsLocus(c.Lb, c.Rb, c.Depth, c.Pos, c.LastChild);', 'child = new MsLocus(c.Rb, c.Lb, c.Depth, c.Pos, c.LastChild);', nth=2, count=2)
m('W15', 'long TryChild: the node is handed to the navigator without its last-child flag', NAV, 'new EsaNode64(node.Lo, node.Hi, node.Depth, 0, node.Pos, node.LastChild)', 'new EsaNode64(node.Lo, node.Hi, node.Depth, 0, node.Pos, true)')
m('W20', 'long Link: the second bound reads PSI of the first rank', NAV, 'long b = node.Lo == node.Hi ? a : _pack.Psi(node.Hi, Member);', 'long b = node.Lo == node.Hi ? a : _pack.Psi(node.Lo, Member);')
m('W22', 'long Link: the verification of PSI compares with the position, not the position plus one', NAV, '_sa[a] != node.Pos + 1', '_sa[a] != node.Pos')
m('W24', 'long Link: the ranges are asked for the threshold plus one', NAV, '_ranges.Borders(a, b, t, out long left', '_ranges.Borders(a, b, t + 1, out long left')
m('W26', 'long Link: the parent depth is the smaller of the two borders', NAV, 'long parentDepth = Math.Max(leftValue, rightValue);', 'long parentDepth = Math.Min(leftValue, rightValue);')
m('W28', 'long Link: the last rank of the interval is the right border', NAV, 'long last = right - 1;', 'long last = right;')
m('W30', 'long Link: the first l-index is read with the other last-child flag', NAV, 'long first = _cells.First(left, last, lastChild);', 'long first = _cells.First(left, last, !lastChild);')
m('W33', 'long Link: the check of the parent depth is dropped', NAV, 'if (_mapped && (parentDepth >= t || left < 0 || left > _n)) throw Damaged();', 'if (_mapped && (left < 0 || left > _n)) throw Damaged();')
m('W36', 'long navigator of an index: PSI is not verified', NAV, 'bool verify = index.IsMapped && pack.UsesPsi && index.NavigationSections().IsChecked;', 'bool verify = false;')

# ---------------------------------------------------------------------------------------------------------------- the narrowings of the walk (every long that holds a position, a length, a depth, a rank or an offset)
m('N01', 'narrowing: the match length in the loop', ENG, 'long length = state.Length;', 'long length = (int)state.Length;', cells='deep')
m('N02', 'narrowing: the query start in the loop', ENG, 'long s = state.Start;', 'long s = (int)state.Start;', cells='far')
m('N03', 'narrowing: the offset of the stream', ENG, 'long offset = state.Offset;', 'long offset = (int)state.Offset;', cells='far')
m('N04', 'narrowing: the query start handed to the sink', ENG, 'sink.Add(offset + s, length, node.Lo, node.Hi);', 'sink.Add((int)(offset + s), length, node.Lo, node.Hi);', cells='far')
m('N05', 'narrowing: the length handed to the sink', ENG, 'sink.Add(offset + s, length, node.Lo, node.Hi);', 'sink.Add(offset + s, (int)length, node.Lo, node.Hi);', cells='deep')
m('N06', 'narrowing: the interval handed to the sink (first rank)', ENG, 'sink.Add(offset + s, length, node.Lo, node.Hi);', 'sink.Add(offset + s, length, (int)node.Lo, node.Hi);', cells='gen')
m('N08', 'narrowing: the position of the edge symbol', ENG, 'nav.TextAt(node.Pos + length) != symbol', 'nav.TextAt((int)(node.Pos + length)) != symbol', cells='gen')
m('N09', 'narrowing: the query position of the symbol read', ENG, 'int symbol = query.At(s + length);', 'int symbol = query.At((int)(s + length));', cells='far')
m('N10', 'narrowing: the length of the link', ENG, 'nav.Link(in node, length, out MsLocus target);', 'nav.Link(in node, (int)length, out MsLocus target);', cells='deep')
m('N11', 'narrowing: the query length in the loop', ENG, 'long n = query.Length;', 'long n = (int)query.Length;', cells='far')
m('N13', 'narrowing: the locus after a link (the depth)', ENG, '                node = target;', '                node = new MsLocus(target.Lo, target.Hi, (int)target.Depth, target.Pos, target.LastChild);', cells='deep')
m('N15', 'narrowing: the locus after a child step (the depth)', ENG, '                    node = child;', '                    node = new MsLocus(child.Lo, child.Hi, (int)child.Depth, child.Pos, child.LastChild);', cells='deep')
m('N20', 'narrowing: PSI of the first rank (long navigator)', NAV, 'long a = _pack.Psi(node.Lo, Member);', 'long a = (int)_pack.Psi(node.Lo, Member);', cells='gen')
m('N22', 'narrowing: the left border (long navigator)', NAV, 'if (_mapped && (parentDepth >= t || left < 0 || left > _n)) throw Damaged();\n        long pos = _sa[left];', 'if (_mapped && (parentDepth >= t || left < 0 || left > _n)) throw Damaged();\n        long pos = _sa[(int)left];', cells='gen')
m('N25', 'narrowing: the depth of a leaf (long navigator)', NAV, 'depth = _n - pos + 1;', 'depth = (int)(_n - pos + 1);', nth=2, count=2, cells='deep')
m('N28', 'narrowing: the threshold of the link (long navigator)', NAV, '_ranges.Borders(a, b, t, out long left', '_ranges.Borders(a, b, (int)t, out long left', cells='deep')
m('N40', 'narrowing: the query offset of the stream', STR, '_state = MsState.Begin(nav.TextLength, queryOffset);', '_state = MsState.Begin(nav.TextLength, (int)queryOffset);', cells='far')
m('N46', 'narrowing: the first position of a Locate page', MS, 'long first = lo + skip;', 'long first = (int)(lo + skip);', cells='gen')

# ---------------------------------------------------------------------------------------------------------------- MatchingStatistics: the public members
m('S01', 'Stream with strands: the forward events are walked for the reverse mode', MS, 'if (mode != StrandMode.Reverse)\n        {\n            adapter.Strand = Strand.Forward;\n            Walk(index, new SpanQuery(query), ref adapter);', 'if (mode != StrandMode.Forward)\n        {\n            adapter.Strand = Strand.Forward;\n            Walk(index, new SpanQuery(query), ref adapter);')
m('S02', 'Stream with strands: the reverse strand is walked for the forward mode', MS, 'if (mode != StrandMode.Forward)\n        {\n            adapter.Strand = Strand.Reverse;\n            Walk(index, new ReverseComplementQuery(query, alphabet), ref adapter);', 'if (mode != StrandMode.Reverse)\n        {\n            adapter.Strand = Strand.Reverse;\n            Walk(index, new ReverseComplementQuery(query, alphabet), ref adapter);')
m('S03', 'Stream with strands: the reverse events are walked over the query as it is', MS, 'Walk(index, new ReverseComplementQuery(query, alphabet), ref adapter);', 'Walk(index, new SpanQuery(query), ref adapter);')
m('S05', 'Stream with strands: the sink is not given back', MS, '        sink = adapter.Inner;\n    }\n\n    // ------------------------------------------------------------------------------------------------------------------------ the array form', '    }\n\n    // ------------------------------------------------------------------------------------------------------------------------ the array form')
m('S07', 'Stream with strands: the complement is not needed for the reverse mode', MS, 'if (mode != StrandMode.Forward) RequireComplements(query, alphabet);\n        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();\n        EsaIndex index = tree.Index;', 'if (mode == StrandMode.Both) RequireComplements(query, alphabet);\n        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();\n        EsaIndex index = tree.Index;')
m('S09', 'the adapter maps the reverse start to L - start (the length of the match dropped)', MS, 'queryLength - (queryStart + length)', 'queryLength - queryStart', nth=1, count=1)
m('S11', 'the adapter hands the forward start as the strand start of the reverse strand', MS, 'Strand == Strand.Forward ? queryStart : queryLength - (queryStart + length), length, lo, hi)', 'queryStart, length, lo, hi)')
m('S13', 'the adapter is built with the wrong query length', MS, 'var adapter = new StrandAdapter<TSink>(sink, query.Length);', 'var adapter = new StrandAdapter<TSink>(sink, query.Length - 1);')
m('S14', 'Fill: a span that is exactly as long as the query is refused (<= for <)', MS, 'if (spanLength < queryLength) throw', 'if (spanLength <= queryLength) throw')
m('S16', 'Fill: the lengths are not checked', MS, 'RequireRoom(query.Length, lengths.Length, nameof(lengths));\n        RequireRoom(query.Length, counts.Length, nameof(counts));', 'RequireRoom(query.Length, counts.Length, nameof(counts));')
m('S17', 'Fill with counts: the count of a match is hi - lo', MS, '_counts[(int)queryStart] = length == 0 ? 0 : hi - lo + 1;', '_counts[(int)queryStart] = length == 0 ? 0 : hi - lo;')
m('S18', 'Fill with counts: the counts are written into the lengths', MS, '_counts[(int)queryStart] = length == 0 ? 0 : hi - lo + 1;', '_lengths[(int)queryStart] = length == 0 ? 0 : hi - lo + 1;')
m('S20', 'Fill (int): the length is written one short', MS, '_target[(int)queryStart] = (int)length;', '_target[(int)queryStart] = (int)length - 1;')
m('S23', 'Fill with strand: the complement is not required for the reverse strand', MS, '            ArgumentNullException.ThrowIfNull(alphabet);\n            RequireComplements(query, alphabet);\n        }\n\n        var sink = new LengthAndCountSink', '            ArgumentNullException.ThrowIfNull(alphabet);\n        }\n\n        var sink = new LengthAndCountSink')
m('S24', 'Fill with strand: the reverse strand is walked over the query as it is', MS, 'else Walk(tree.Index, new ReverseComplementQuery(query, alphabet!), ref sink);', 'else Walk(tree.Index, new SpanQuery(query), ref sink);')
m('S26', 'Locate: rank 0 is a position (lo < 0 for lo < 1)', MS, 'if (lo < 1 || hi > n) throw', 'if (lo < 0 || hi > n) throw')
m('S29', 'Locate: the skip is not applied', MS, 'long first = lo + skip;', 'long first = lo;')
m('S31', 'Locate: one position too many is written', MS, 'int count = (int)Math.Min(positions.Length, hi - first + 1);', 'int count = (int)Math.Min(positions.Length, hi - first + 2);')
m('S33', 'Locate: the page is read from the first rank of the interval, not from the skip', MS, 'long position = sa[first + i];', 'long position = sa[lo + i];')
m('S36', 'RequireComplements: the first letter is not looked at', MS, 'for (int i = 0; i < query.Length; i++)\n        {\n            if (!alphabet.TryComplement(query[i], out _)) throw', 'for (int i = 1; i < query.Length; i++)\n        {\n            if (!alphabet.TryComplement(query[i], out _)) throw')
m('S39', 'the anchors: a minimum of 0 is walked (< 0 for <= 0)', MS, 'if (minLength <= 0 || query.Length == 0) return;\n        var anchors', 'if (minLength < 0 || query.Length == 0) return;\n        var anchors')
m('S40', 'the anchors: the last run is not handed over', MS, '        Walk(tree.Index, new SpanQuery(query), ref anchors);\n        anchors.Flush();', '        Walk(tree.Index, new SpanQuery(query), ref anchors);')
m('S44', 'the anchors with strands: the forward anchors are lost (the adapter is not taken back)', MS, '            anchors.Flush();\n            adapter = anchors.Inner;\n        }\n\n        if (mode != StrandMode.Forward)', '            anchors.Flush();\n        }\n\n        if (mode != StrandMode.Forward)')
m('S46', 'the walk: the limits are not checked', MS, '        MsLimits.Ensure(index);\n        if (MsNavigators.UsesNarrow(index))', '        if (MsNavigators.UsesNarrow(index))', cells='limit')

# ---------------------------------------------------------------------------------------------------------------- the anchors as a sink
m('A01', 'a minimum below 1 is walked', ANC, 'if (_minLength <= 0) return;', 'if (_minLength < 0) return;')
m('A02', 'the right end before the first event is 0 (a stream with an offset: the first run begins early)', ANC, '            _previousEnd = queryStart;\n        }', '            _previousEnd = 0;\n        }')
m('A03', 'a start that does not advance the right end is a new segment (< for <=)', ANC, 'if (end <= _previousEnd) return;', 'if (end < _previousEnd) return;')
m('A04', 'a run is closed one value late (<= for <)', ANC, 'if (_inRun && _previousEnd + 1 - queryStart < _minLength) EmitPeak();', 'if (_inRun && _previousEnd + 1 - queryStart <= _minLength) EmitPeak();')
m('A05', 'a run is closed one value early', ANC, 'if (_inRun && _previousEnd + 1 - queryStart < _minLength) EmitPeak();', 'if (_inRun && _previousEnd - queryStart < _minLength) EmitPeak();')
m('A07', 'a run is closed by every segment', ANC, 'if (_inRun && _previousEnd + 1 - queryStart < _minLength) EmitPeak();', 'if (_inRun) EmitPeak();')
m('A08', 'a match of exactly the minimum length is not a run (> for >=)', ANC, 'if (length >= _minLength)', 'if (length > _minLength)')
m('A09', 'the peak is the last of equal values (>= for >)', ANC, 'if (length > _peakLength)', 'if (length >= _peakLength)')
m('A11', 'a new run keeps the peak of the old one', ANC, '                _inRun = true;\n                _peakLength = 0;', '                _inRun = true;')
m('A15', 'the right end is not advanced', ANC, '        _previousEnd = end;\n    }', '    }')
m('A17', 'Complete does nothing when no run is in progress and nothing otherwise (the guard dropped: equivalent)', ANC, '        if (!_inRun) return;\n        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();\n        Flush();', '        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();\n        Flush();')
m('A20', 'the text position is the last rank of the peak interval, not the first (the first is what the production code reports)', ANC, 'long position = index.Sa[_peakLo];', 'long position = index.Sa[_peakLo + 1];')
m('A23', 'the anchor is handed over with the end of the peak as its start', ANC, '_inner.Add(position, _peakStart, _peakLength);', '_inner.Add(position, _peakStart + _peakLength, _peakLength);')

# ---------------------------------------------------------------------------------------------------------------- the stream
m('T01', 'Create: a negative offset is accepted', STR, '        ArgumentOutOfRangeException.ThrowIfNegative(queryOffset);\n        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();', '        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();')
m('T03', 'Create: the alphabet of the reverse strand is not required', STR, 'if (strand == Strand.Reverse) ArgumentNullException.ThrowIfNull(alphabet);\n        ArgumentOutOfRangeException.ThrowIfNegative(queryOffset);\n        using', 'ArgumentOutOfRangeException.ThrowIfNegative(queryOffset);\n        using')
m('T06', 'Feed: a finished stream is fed', STR, 'if (_finished) throw new InvalidOperationException("the stream is finished");\n        using EsaSuffixTree.WideReadScope? scope = _tree?.EnterReaders();\n        if (chunk.IsEmpty) return;', 'using EsaSuffixTree.WideReadScope? scope = _tree?.EnterReaders();\n        if (chunk.IsEmpty) return;')
m('T08', 'Feed: a disposed stream is fed', STR, 'ObjectDisposedException.ThrowIf(_disposed, this);\n        if (_finished) throw new InvalidOperationException("the stream is finished");\n        using EsaSuffixTree.WideReadScope? scope = _tree?.EnterReaders();\n        if (chunk.IsEmpty) return;', 'if (_finished) throw new InvalidOperationException("the stream is finished");\n        using EsaSuffixTree.WideReadScope? scope = _tree?.EnterReaders();\n        if (chunk.IsEmpty) return;')
m('T09', 'Finish: the stream is not marked finished', STR, '        _core.Finish(ref sink);\n        _finished = true;', '        _core.Finish(ref sink);')
m('T12', 'Feed: the reverse buffer is one symbol short', STR, '_buffer = new char[Math.Max(chunk.Length, _buffer.Length * 2)];', '_buffer = new char[Math.Max(chunk.Length - 1, _buffer.Length * 2)];')
m('T14', 'Feed: the reverse chunk is walked as it is', STR, '            _core.Feed(rc, ref sink);', '            _core.Feed(chunk, ref sink);')
m('T17', 'the core: a chunk is fed as a final call', STR, 'MsEngine.Run(ref _nav, ref _state, ref query, false, ref sink);', 'MsEngine.Run(ref _nav, ref _state, ref query, true, ref sink);')
m('T18', 'the core: Finish is not a final call', STR, 'MsEngine.Run(ref _nav, ref _state, ref query, true, ref sink);', 'MsEngine.Run(ref _nav, ref _state, ref query, false, ref sink);')
m('T19', 'the core: the chunk starts at 0', STR, 'var query = new ChunkQuery(chunk, _consumed);', 'var query = new ChunkQuery(chunk, 0);')
m('T21', 'the core: the final call starts at 0', STR, 'var query = new ChunkQuery(default, _consumed);', 'var query = new ChunkQuery(default, 0);')
m('T23', 'Feed: an empty chunk is walked (the guard dropped: equivalent)', STR, 'if (chunk.IsEmpty) return;', '')

# ---------------------------------------------------------------------------------------------------------------- the limits
m('L01', 'the container without PSI is refused at PackHeapLimit (>= for >)', LIM, 'if (!hasPsi && n > EsaNavigationPack.PackHeapLimit)', 'if (!hasPsi && n >= EsaNavigationPack.PackHeapLimit)')
m('L03', 'the container without PSI is not refused', LIM, 'if (!hasPsi && n > EsaNavigationPack.PackHeapLimit)', 'if (false && n > EsaNavigationPack.PackHeapLimit)')
m('L04', 'the container without the RMQ section is refused at the limit (>= for >)', LIM, 'if (!hasRmq && n > limit)', 'if (!hasRmq && n >= limit)')
m('L05', 'the container with the RMQ section is refused', LIM, 'if (!hasRmq && n > limit)', 'if (n > limit)')
m('L07', 'the limit of the wide form is the limit of the 32-bit form', LIM, 'long limit = wideForm ? MatchingStatistics.MaxHeapPyramidSymbolsWide : MatchingStatistics.MaxHeapPyramidSymbols;', 'long limit = MatchingStatistics.MaxHeapPyramidSymbols;')
m('L11', 'the check of an index reads a container only when it is not mapped', LIM, 'if (!index.IsMapped) return;', 'if (index.IsMapped) return;', cells='limit')
m('L14', 'the message does not name the n', LIM, 'over a container of {Number(n)} symbols without the RMQ section', 'over a container of N symbols without the RMQ section')
m('L16', 'the message does not name the remedy', LIM, 'Build the container with the RMQ section (EsaBuildOptions.IncludeRmq = true', 'Build the container with the section (')

MUTANTS = M

# The mutants that no test can kill, and why (an argument for each: a survivor that is not listed here is a finding).
EQUIVALENT = {
    'E09': 'a start is left undecided only when s + length == n; s + length can never exceed n, so == n + 1 is never true and a start is never held back: the chunked test fails (it is NOT equivalent for a stream); listed here only if the chunk test did not kill it',
    'E31': 'the offset of a stream starts at 0 in the tests of the default stage only through Create; Begin(…, offset + 1) with the offset 0 changes every start by one: not equivalent (it is killed); listed only if it survives',
    'A17': 'the guard `if (!_inRun) return;` of Complete only avoids registering with the gate when no run is in progress: Flush does nothing then; the observable behaviour is the same',
    'T23': 'the guard `if (chunk.IsEmpty) return;` only avoids a call of the walk that has no symbol to read: the walk of an empty chunk decides nothing and changes no state, so the result is the same (an empty chunk of the reverse strand reverse-complements nothing)',
    'S25': 'a Locate over an interval with hi = lo: `hi <= lo` returns 0 where the correct code returns the one position; not equivalent (listed only if it survives)',
}
