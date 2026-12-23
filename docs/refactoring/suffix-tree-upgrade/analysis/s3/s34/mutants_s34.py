#!/usr/bin/env python3
"""S3.4, row R9: the hand-made single-site mutants of the new code (the locus walk of the matching statistics: the loop, the two navigators, the stream, the strands, the anchors as a sink, the limits), and the arguments of
the equivalent ones. A mutant is (id, what, file, old, new, nth, count, cells): `old` occurs exactly `count` times in `file` (default 1) and its `nth` occurrence (default 1) is replaced by `new`; `cells` names the group of
cells that judges a mutant that survives the default stage (stage 3: `Large` cells over generated sections or over the chain navigator, seconds to minutes; `limit`: the sparse container above the stated n).
Every `long` that holds a position, a length, a depth, a rank or an offset and that the walk passes around has a mutant that narrows it with an `(int)` cast (ids N..), and so has every comparison of the loop that decides
a start (off-by-one at a chunk border, the threshold l - 1 of the suffix link, the interval of an empty match, the strand mapping, the sink arguments, the anchor peak rule)."""
SRC = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
ENG, NAV, MS, ANC, STR, LIM = (SRC + f for f in ('MsEngine.cs', 'MsNavigators.cs', 'MatchingStatistics.cs', 'MatchingStatisticsAnchorSink.cs', 'MatchingStatisticsStream.cs', 'MsLimits.cs'))
RMQ = SRC + 'EsaRmqWriter.cs'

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
m('V40', 'narrow Link: the check of a damaged parent depth is dropped (a container whose pyramid is damaged is walked)', NAV, 'if (_mapped && (parentDepth >= t || (uint)left > (uint)_n)) throw Damaged();', 'if (_mapped && (parentDepth < 0 || (uint)left > (uint)_n)) throw Damaged();')
m('V43', 'narrow Link: the check of the PSI pair against its order is dropped', NAV, 'if (_mapped && ((uint)a > (uint)_n || (uint)b > (uint)_n || b < a)) throw Damaged();', 'if (_mapped && ((uint)a > (uint)_n || (uint)b > (uint)_n)) throw Damaged();')
m('V45', 'narrow Link: the check of the PSI values against the text length is dropped', NAV, 'if (_mapped && ((uint)a > (uint)_n || (uint)b > (uint)_n || b < a)) throw Damaged();', 'if (_mapped && b < a) throw Damaged();')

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
m('W33', 'long Link: the check of the parent depth is dropped', NAV, 'if (_mapped && (parentDepth >= t || left < 0 || left > _n)) throw Damaged();', 'if (_mapped && (parentDepth < 0 || left < 0 || left > _n)) throw Damaged();')
m('W36', 'long navigator of an index: PSI is not verified', NAV, 'bool verify = index.IsMapped && pack.UsesPsi && index.NavigationSections().IsChecked;', 'bool verify = false;')

# ---------------------------------------------------------------------------------------------------------------- the narrowings of the walk (every long that holds a position, a length, a depth, a rank or an offset)
m('N01', 'narrowing: the match length in the loop', ENG, 'long length = state.Length;', 'long length = (int)state.Length;', cells='gen+deep+far+rigdeep')
m('N02', 'narrowing: the query start in the loop', ENG, 'long s = state.Start;', 'long s = (int)state.Start;', cells='gen+deep+far+rigdeep')
m('N03', 'narrowing: the offset of the stream', ENG, 'long offset = state.Offset;', 'long offset = (int)state.Offset;', cells='gen+deep+far+rigdeep')
m('N04', 'narrowing: the query start handed to the sink', ENG, 'sink.Add(offset + s, length, node.Lo, node.Hi);', 'sink.Add((int)(offset + s), length, node.Lo, node.Hi);', cells='gen+deep+far+rigdeep')
m('N05', 'narrowing: the length handed to the sink', ENG, 'sink.Add(offset + s, length, node.Lo, node.Hi);', 'sink.Add(offset + s, (int)length, node.Lo, node.Hi);', cells='gen+deep+far+rigdeep')
m('N06', 'narrowing: the interval handed to the sink (first rank)', ENG, 'sink.Add(offset + s, length, node.Lo, node.Hi);', 'sink.Add(offset + s, length, (int)node.Lo, node.Hi);', cells='gen+deep+far+rigdeep')
m('N08', 'narrowing: the position of the edge symbol', ENG, 'nav.TextAt(node.Pos + length) != symbol', 'nav.TextAt((int)(node.Pos + length)) != symbol', cells='gen+deep+far+rigdeep')
m('N09', 'narrowing: the query position of the symbol read', ENG, 'int symbol = query.At(s + length);', 'int symbol = query.At((int)(s + length));', cells='gen+deep+far+rigdeep')
m('N10', 'narrowing: the length of the link', ENG, 'nav.Link(in node, length, out MsLocus target);', 'nav.Link(in node, (int)length, out MsLocus target);', cells='gen+deep+far+rigdeep')
m('N11', 'narrowing: the query length in the loop', ENG, 'long n = query.Length;', 'long n = (int)query.Length;', cells='gen+deep+far+rigdeep')
m('N13', 'narrowing: the locus after a link (the depth)', ENG, '                node = target;', '                node = new MsLocus(target.Lo, target.Hi, (int)target.Depth, target.Pos, target.LastChild);', cells='gen+deep+far+rigdeep')
m('N15', 'narrowing: the locus after a child step (the depth)', ENG, '                    node = child;', '                    node = new MsLocus(child.Lo, child.Hi, (int)child.Depth, child.Pos, child.LastChild);', cells='gen+deep+far+rigdeep')
m('N20', 'narrowing: PSI of the first rank (long navigator)', NAV, 'long a = _pack.Psi(node.Lo, Member);', 'long a = (int)_pack.Psi(node.Lo, Member);', cells='gen+rigdeep')
m('N22', 'narrowing: the left border (long navigator)', NAV, 'if (_mapped && (parentDepth >= t || left < 0 || left > _n)) throw Damaged();\n        long pos = _sa[left];', 'if (_mapped && (parentDepth >= t || left < 0 || left > _n)) throw Damaged();\n        long pos = _sa[(int)left];', cells='gen+rigdeep')
m('N25', 'narrowing: the depth of a leaf (long navigator)', NAV, 'depth = _n - pos + 1;', 'depth = (int)(_n - pos + 1);', nth=2, count=2, cells='gen+rigdeep')
m('N28', 'narrowing: the threshold of the link (long navigator)', NAV, '_ranges.Borders(a, b, t, out long left', '_ranges.Borders(a, b, (int)t, out long left', cells='gen+rigdeep')
m('N40', 'narrowing: the query offset of the stream', STR, '_state = MsState.Begin(nav.TextLength, queryOffset);', '_state = MsState.Begin(nav.TextLength, (int)queryOffset);', cells='far')
m('N46', 'narrowing: the first position of a Locate page', MS, 'long first = lo + skip;', 'long first = (int)(lo + skip);', cells='locate')

# ---------------------------------------------------------------------------------------------------------------- MatchingStatistics: the public members
m('S01', 'Stream with strands: the forward events are walked for the reverse mode', MS, 'if (mode != StrandMode.Reverse)\n        {\n            adapter.Strand = Strand.Forward;\n            Walk(index, new SpanQuery(query), ref adapter);', 'if (mode != StrandMode.Forward)\n        {\n            adapter.Strand = Strand.Forward;\n            Walk(index, new SpanQuery(query), ref adapter);')
m('S02', 'Stream with strands: the reverse strand is walked for the forward mode', MS, 'if (mode != StrandMode.Forward)\n        {\n            adapter.Strand = Strand.Reverse;\n            Walk(index, new ReverseComplementQuery(query, alphabet), ref adapter);', 'if (mode != StrandMode.Reverse)\n        {\n            adapter.Strand = Strand.Reverse;\n            Walk(index, new ReverseComplementQuery(query, alphabet), ref adapter);')
m('S03', 'Stream with strands: the reverse events are walked over the query as it is', MS, 'Walk(index, new ReverseComplementQuery(query, alphabet), ref adapter);', 'Walk(index, new SpanQuery(query), ref adapter);')
m('S05', 'Stream with strands: the sink is not given back', MS, '        sink = adapter.Inner;\n    }\n\n    // ------------------------------------------------------------------------------------------------------------------------ the array form', '    }\n\n    // ------------------------------------------------------------------------------------------------------------------------ the array form')
m('S07', 'Stream with strands: the complement is not needed for the reverse mode', MS, 'if (mode != StrandMode.Forward) RequireComplements(query, alphabet);\n        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();\n        EsaIndex index = tree.Index;', 'if (mode == StrandMode.Both) RequireComplements(query, alphabet);\n        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();\n        EsaIndex index = tree.Index;')
m('S09', 'the adapter maps the reverse start to L - start (the length of the match dropped)', MS, 'queryLength - (queryStart + length)', 'queryLength - queryStart', nth=1, count=1)
m('S11', 'the forward start of a reverse-strand match forgets the length of the match', MS, 'Strand == Strand.Forward ? queryStart : queryLength - (queryStart + length), length, lo, hi)', 'Strand == Strand.Forward ? queryStart : queryLength - queryStart, length, lo, hi)')
m('S13', 'the adapter is built with the wrong query length', MS, 'var adapter = new StrandAdapter<TSink>(sink, query.Length);', 'var adapter = new StrandAdapter<TSink>(sink, query.Length - 1);')
m('S14', 'Fill: a span that is exactly as long as the query is refused (<= for <)', MS, 'if (spanLength < queryLength) throw', 'if (spanLength <= queryLength) throw')
m('S16', 'Fill: the lengths are not checked', MS, 'RequireRoom(query.Length, lengths.Length, nameof(lengths));\n        RequireRoom(query.Length, counts.Length, nameof(counts));', 'RequireRoom(query.Length, counts.Length, nameof(counts));')
m('S17', 'Fill with counts: the count of a match is hi - lo', MS, '_counts[(int)queryStart] = length == 0 ? 0 : hi - lo + 1;', '_counts[(int)queryStart] = length == 0 ? 0 : hi - lo;')
m('S18', 'Fill with counts: the count written is the length of the match', MS, '_counts[(int)queryStart] = length == 0 ? 0 : hi - lo + 1;', '_counts[(int)queryStart] = length;')
m('S20', 'Fill (int): the length is written one short', MS, '_target[(int)queryStart] = (int)length;', '_target[(int)queryStart] = (int)length - 1;')
m('S23', 'Fill with strand: the complement is not required for the reverse strand', MS, '            ArgumentNullException.ThrowIfNull(alphabet);\n            RequireComplements(query, alphabet);\n        }\n\n        var sink = new LengthAndCountSink', '            ArgumentNullException.ThrowIfNull(alphabet);\n        }\n\n        var sink = new LengthAndCountSink')
m('S24', 'Fill with strand: the reverse strand is walked with the DNA alphabet whatever the alphabet given', MS, 'else Walk(tree.Index, new ReverseComplementQuery(query, alphabet!), ref sink);', 'else Walk(tree.Index, new ReverseComplementQuery(query, StrandAlphabet.Dna), ref sink);')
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
m('T09', 'Finish: the stream is not marked finished', STR, '        _core.Finish(ref sink);\n        _finished = true;', '        _core.Finish(ref sink);\n        _finished = false;')
m('T12', 'Feed: the reverse buffer is one symbol short', STR, '_buffer = new char[Math.Max(chunk.Length, _buffer.Length * 2)];', '_buffer = new char[Math.Max(chunk.Length - 1, _buffer.Length * 2)];')
m('T14', 'Feed: the reverse chunk is walked as it is', STR, '            _core.Feed(rc, ref sink);', '            _core.Feed(chunk, ref sink);')
m('T17', 'the core: a chunk is fed as a final call', STR, 'MsEngine.Run(ref _nav, ref _state, ref query, false, ref sink);', 'MsEngine.Run(ref _nav, ref _state, ref query, true, ref sink);')
m('T18', 'the core: Finish is not a final call', STR, 'MsEngine.Run(ref _nav, ref _state, ref query, true, ref sink);', 'MsEngine.Run(ref _nav, ref _state, ref query, false, ref sink);')
m('T19', 'the core: the chunk starts at 0', STR, 'var query = new ChunkQuery(chunk, _consumed);', 'var query = new ChunkQuery(chunk, 0);')
m('T21', 'the core: the final call starts at 0', STR, 'var query = new ChunkQuery(default, _consumed);', 'var query = new ChunkQuery(default, 0);')
m('T23', 'Feed: an empty chunk is walked (the guard dropped: equivalent)', STR, 'if (chunk.IsEmpty) return;', 'if (chunk.Length == -1) return;')

# ---------------------------------------------------------------------------------------------------------------- the limits
m('L01', 'the container without PSI is refused at PackHeapLimit (>= for >)', LIM, 'if (!hasPsi && n > EsaNavigationPack.PackHeapLimit)', 'if (!hasPsi && n >= EsaNavigationPack.PackHeapLimit)')
m('L03', 'the container without PSI is not refused', LIM, 'if (!hasPsi && n > EsaNavigationPack.PackHeapLimit)', 'if (!hasPsi && n > EsaNavigationPack.PackHeapLimit && n < 0)')
m('L04', 'the container without the RMQ section is refused at the limit (>= for >)', LIM, 'if (!hasRmq && n > limit)', 'if (!hasRmq && n >= limit)')
m('L05', 'the limit applies to the container that has the RMQ section, not to the one without (inverted)', LIM, 'if (!hasRmq && n > limit)', 'if (hasRmq && n > limit)')
m('L07', 'the limit of the wide form is the limit of the 32-bit form', LIM, 'long limit = wideForm ? MatchingStatistics.MaxHeapPyramidSymbolsWide : MatchingStatistics.MaxHeapPyramidSymbols;', 'long limit = MatchingStatistics.MaxHeapPyramidSymbols;')
m('L11', 'the check of an index reads a container only when it is not mapped', LIM, 'if (!index.IsMapped) return;', 'if (index.IsMapped) return;', cells='limit')
m('L14', 'the message does not name the n', LIM, 'over a container of {Number(n)} symbols without the RMQ section', 'over a container of N symbols without the RMQ section')
m('L16', 'the message does not name the remedy', LIM, 'Build the container with the RMQ section (EsaBuildOptions.IncludeRmq = true', 'Build the container with the section (')

# ---------------------------------------------------------------------------------------------------------------- the post-build RMQ writer (EsaRmqWriter)
m('R01', 'a container that has the section is given a second one', RMQ, 'if (sections.Exists(s => s.Kind == SesaFormat.KindRmq)) return 0;', 'if (sections.Exists(s => s.Kind == SesaFormat.KindRmq + 1000)) return 0;')
m('R02', 'the width of the positions that is refused is 5 for 4', RMQ, 'if (header.PosWidth != 4) throw', 'if (header.PosWidth != 5) throw')
m('R03', 'a table of 62 sections is given a 63rd (> for >=)', RMQ, 'if (sections.Count >= SesaFormat.MaxSections) throw', 'if (sections.Count > SesaFormat.MaxSections) throw')
m('R04', 'a container with more LCP entries than rows is accepted', RMQ, 'if (lcp.Count != rows) throw', 'if (lcp.Count < rows) throw')
m('R05', 'the empty text is not recognised (no level to write)', RMQ, 'if (RmqWriter.CountFor(rows) == 0) return 0;', 'if (RmqWriter.CountFor(rows) < 0) return 0;')
m('R06', 'LCP codec 1 is read as 16-bit entries', RMQ, '1 => LcpKind.U8,', '1 => LcpKind.U16,')
m('R07', 'LCP codec 4 (64-bit entries) is read as 32-bit entries', RMQ, '4 => throw new NotSupportedException("the container has a 64-bit LCP array', '4 => LcpKind.U32, // "the container has a 64-bit LCP array')
m('R08', 'the width of an LCP entry is not checked against its codec', RMQ, 'if (lcp.ElemWidth != width || lcp.Length != lcp.Count * width) throw', 'if (lcp.Length != lcp.Count * width) throw')
m('R09', 'the length of the LCP entry is not checked against COUNT * ELEM_WIDTH', RMQ, 'if (lcp.ElemWidth != width || lcp.Length != lcp.Count * width) throw', 'if (lcp.ElemWidth != width) throw')
m('R10', 'the section is not aligned: it starts right after the last one', RMQ, 'long offset = SesaFormat.AlignedOffset(header.FileSize, sectionLength);', 'long offset = header.FileSize;')
m('R11', 'the data past FILE_SIZE (a crashed call) are not cut off', RMQ, '            RandomAccess.SetLength(file, header.FileSize);\n            length = header.FileSize;', '            length = header.FileSize;\n            _ = file;')
m('R12', 'a file that is longer than FILE_SIZE is cut off at >= (the same file size: equivalent)', RMQ, 'if (length > header.FileSize)', 'if (length >= header.FileSize)')
m('R13', 'a file shorter than FILE_SIZE is accepted when it has exactly that many bytes less than one', RMQ, 'if (length < header.FileSize) throw', 'if (length < header.FileSize - 1) throw')
m('R14', 'a failed call leaves its data in the file (no rollback)', RMQ, '            RandomAccess.SetLength(file, size);\n        }\n        catch (IOException)', '            RandomAccess.SetLength(file, Math.Max(size, RandomAccess.GetLength(file)));\n        }\n        catch (IOException)')
m('R15', 'the copy of the old page is not deleted after the new page is written', RMQ, '        if (fsync) RandomAccess.FlushToDisk(file);\n        File.Delete(backup);\n        return sectionLength;', '        if (fsync) RandomAccess.FlushToDisk(file);\n        return sectionLength;')
m('R16', 'the copy of the old page is the new page (unobservable without a crash between the copy and the write)', RMQ, 'WriteBackup(backup, page, fsync);', 'WriteBackup(backup, newPage, fsync);')
m('R17', 'the data are not forced to storage before the header is written (durability: unobservable without a crash)', RMQ, '            crc = WriteLevels(file, kind, lcp, rows, overflow, offset, cancellation);\n            if (fsync) RandomAccess.FlushToDisk(file);', '            crc = WriteLevels(file, kind, lcp, rows, overflow, offset, cancellation);')
m('R18', 'a header page that does not parse is not put back from the copy', RMQ, 'if (parsed is null)\n            {\n                parsed = Restore(', 'if (parsed is null && length < 0)\n            {\n                parsed = Restore(')
m('R19', 'the copy of the old page is not deleted after a restore', RMQ, '            File.Delete(backup);\n            length = RandomAccess.GetLength(file);', '            length = RandomAccess.GetLength(file);')
m('R20', 'a copy that is not one page long is used', RMQ, 'if (old.Length != SesaFormat.PageBytes) return null;', 'if (old.Length > SesaFormat.PageBytes) return null;')
m('R21', 'the restored page is not written back (the page that the call then rewrites is the same: observable only when the call stops after the restore)', RMQ, '        RandomAccess.Write(file, old, 0);', '        RandomAccess.Write(file, old.AsSpan(0, 0), 0);')
m('R22', 'a table that does not end at FILE_SIZE is accepted (> for !=)', RMQ, 'if (end != fileSize) throw', 'if (end > fileSize) throw')
m('R23', 'a section inside the header page is accepted', RMQ, 's.Offset < SesaFormat.PageBytes || s.Length < 0', 's.Offset < 0 || s.Length < 0')
m('R24', 'a section that ends past FILE_SIZE is accepted', RMQ, '|| s.Offset > fileSize - s.Length) throw', '|| s.Offset > fileSize) throw')
m('R25', 'the header page is accepted whatever its CRC-32C', RMQ, 'if (crc != stored)', 'if (crc != stored && count < 0)')
m('R26', 'the header page is accepted although the writer would not reproduce it', RMQ, 'if (!SesaFormat.EncodeHeaderPage(header, sections, withMagic: true).AsSpan().SequenceEqual(p))', 'if (header.TextLength < 0 && !SesaFormat.EncodeHeaderPage(header, sections, withMagic: true).AsSpan().SequenceEqual(p))')
m('R27', 'the magic is not checked', RMQ, 'if (!p[..8].SequenceEqual(SesaFormat.Magic))', 'if (page.Length > 5000 && !p[..8].SequenceEqual(SesaFormat.Magic))')
m('R28', 'a major version other than 1 is accepted', RMQ, 'if (major != SesaFormat.VersionMajor)', 'if (major != SesaFormat.VersionMajor && major > 1000)')
m('R29', 'a block starts every 31 entries', RMQ, '(first + i + 1) % Fanout) == 0', '(first + i + 1) % (Fanout - 1)) == 0')
m('R30', 'the last block is not closed at the end of the array', RMQ, '|| first + i + 1 == rows)', '|| first + i + 1 == rows + 1)')
m('R31', 'the minimum of a block starts at 0', RMQ, 'Array.Fill(accMin, uint.MaxValue);', 'Array.Fill(accMin, 0u);')
m('R32', 'a group of the upper level closes one value early', RMQ, 'if (++accCount[k] == Fanout)', 'if (++accCount[k] == Fanout - 1)')
m('R33', 'the partial group at the end of a level is not passed up', RMQ, '            if (accCount[k] == 0) continue;\n            uint m = accMin[k];', '            if (accCount[k] >= 0) continue;\n            uint m = accMin[k];')
m('R34', 'a 16-bit escape is not resolved through the overflow list', RMQ, 'if (kind != LcpKind.U32 && v == escape) v = pairs.ValueAt(first + i);', 'if (kind == LcpKind.U8 && v == escape) v = pairs.ValueAt(first + i);')
m('R35', 'an 8-bit escape is not resolved through the overflow list', RMQ, 'if (kind != LcpKind.U32 && v == escape) v = pairs.ValueAt(first + i);', 'if (kind == LcpKind.U16 && v == escape) v = pairs.ValueAt(first + i);')
m('R36', 'the overflow list of a 32-bit array is read (there is none: equivalent)', RMQ, 'kind == LcpKind.U32 ? 0 : overflow?.Count ?? 0', 'overflow?.Count ?? 0')
m('R37', 'a pair of the overflow list that no escape asks for is not noticed', RMQ, 'if (pairs.Remaining != 0) throw', 'if (pairs.Remaining < 0) throw')
m('R38', 'the number of unconsumed pairs counts the pairs loaded, not the ones consumed', RMQ, 'internal long Remaining => _count - (_loaded - _have + _at);', 'internal long Remaining => _count - _loaded;')
m('R39', 'a pair for a lower rank is accepted for the escape', RMQ, 'if (r != rank) throw', 'if (r > rank) throw')
m('R40', 'a pair for a higher rank is accepted for the escape', RMQ, 'if (r != rank) throw', 'if (r < rank) throw')
m('R41', 'the pairs are read from the start of the overflow section, not from the pairs loaded so far', RMQ, 'ReadExactly(_file, _block.AsSpan(0, 8 * take), _offset + (8 * _loaded));', 'ReadExactly(_file, _block.AsSpan(0, 8 * take), _offset);', cells='rmqscale')
m('R42', 'the buffer of level 0 is written at the start of the section whenever it is full', RMQ, 'RandomAccess.Write(file, output.AsSpan(0, outputUsed), offset + written);', 'RandomAccess.Write(file, output.AsSpan(0, outputUsed), offset);', cells='rmqscale')
m('R43', 'the buffer of level 0 is not flushed when it is full', RMQ, 'if (outputUsed == output.Length) FlushOutput();', 'if (outputUsed == output.Length + 1) FlushOutput();', cells='rmqscale')
m('R44', 'the CRC-32C is not advanced over the bytes of level 0', RMQ, 'crc = Crc32C.Append(crc, output.AsSpan(0, outputUsed));', 'crc = Crc32C.Append(crc, ReadOnlySpan<byte>.Empty);')
m('R45', 'the CRC-32C is not advanced over the upper levels', RMQ, 'crc = Crc32C.Append(crc, bytes);', 'crc = Crc32C.Append(crc, ReadOnlySpan<byte>.Empty);')
m('R46', 'the upper levels are written at the start of the section', RMQ, 'RandomAccess.Write(file, bytes, offset + written);', 'RandomAccess.Write(file, bytes, offset);')
m('R47', 'the table entry has the REQUIRED flag', RMQ, 'new(SesaFormat.KindRmq, SesaFormat.FlagHasCrc, offset,', 'new(SesaFormat.KindRmq, SesaFormat.FlagHasCrc | SesaFormat.FlagRequired, offset,')
m('R48', 'the table entry has the wrong fanout', RMQ, 'sectionLength / 4, 4, 1, Fanout, 0, crc);', 'sectionLength / 4, 4, 1, Fanout / 2, 0, crc);')
m('R49', 'FILE_SIZE of the new page is the start of the section', RMQ, 'header with { FileSize = offset + sectionLength }', 'header with { FileSize = offset }')
m('R50', 'the new section is put first in the table', RMQ, '[.. sections, added]', '[added, .. sections]')
m('R51', 'the read of the LCP section starts one entry late', RMQ, 'lcp.Offset + (first * width)', 'lcp.Offset + (first * width) + width')
m('R52', 'the gap before the section is not zeroed (the file system zero-fills a write past the end: equivalent)', RMQ, '            WriteZeros(file, header.FileSize, offset - header.FileSize);\n', '            WriteZeros(file, header.FileSize, 0);\n')
m('R53', 'the cancellation is not checked', RMQ, 'cancellation.ThrowIfCancellationRequested();', '_ = cancellation.IsCancellationRequested;')

MUTANTS = M

# The mutants that no test can kill, and why (an argument for each: a survivor that is not listed here is a finding).
EQUIVALENT = {
    'A17': 'the guard `if (!_inRun) return;` of Complete only avoids registering with the gate when no run is in progress: Flush does nothing then; the observable behaviour is the same',
    'T23': 'the guard `if (chunk.IsEmpty) return;` only avoids a call of the walk that has no symbol to read: the walk of an empty chunk decides nothing and changes no state, so the result is the same (an empty chunk of the reverse strand reverse-complements nothing)',
    'R12': 'SetLength to the size that the file has is a no-op: >= and > cut off the same bytes (none)',
    'R16': 'the copy that the call writes is read only by the next call after a crash between the copy and the header write, and is deleted by the end of every call that completes: no test without a fault between the two writes can see which page the copy holds (the tests of the recovery put the old page in the copy by hand and are killed by the mutants that read it differently: R18, R19, R20, R21)',
    'R17': 'durability only: the data are forced to storage before the header page is written; a test that does not lose power cannot see whether the flush ran',
    'R36': 'a 32-bit LCP array has no overflow section and PARAM0 0, so overflow is null and its count 0 either way',
    'R52': 'the write of the section past the end of the file zero-fills the gap in the file system (a hole): the bytes of the gap are zero either way (the builder test compares whole files)',
    'R20': 'the length of the copy is checked twice: TryParse accepts a page only if its re-encoding equals it byte for byte, and the re-encoding is one page long, so a copy of another length is refused there with the same result (null)',
    'R31': 'the LCP array starts with the entry of rank 0, which is 0: the first block of level 0 has the minimum 0, and so has the first group of every level above it (it contains that block); the initial value of an accumulator matters only for that first group, and 0 is its true minimum; every later group starts from the reset to uint.MaxValue',
    'V34': 'the depth of a leaf decides only whether the next symbol is read from the text (length < depth) or asked of the children (length == depth): at length = n - pos the text read gives -1 (the terminator) and the child lookup of a leaf finds no child, so both end the match at the same length',
    'N09': 'ChunkQuery.At computes the chunk index as (int)(index - start): a start narrowed to int first is the start minus 2^32 and the difference narrowed to int is the same number (two\'s complement); every other query type holds at most 2^31 - 1 symbols',
    'S39': 'the guard of the sink (_minLength <= 0) stops the walk at the first event: the guard of the entry point is the same test in front of it',
    'A02': 'the first event is at the query start that the right end is initialized with: for a start that does not extend (length 0) the original returns and the mutant sets the same end; for a match both are below the end',
    'A03': 'a start whose end is the previous end ends the run at the same event as the next advancing start does (the run test reads previousEnd + 1 - start, which only grows with the start), and it changes no peak (only advancing starts set one)',
    'A11': 'EmitPeak resets the peak length, as does the initialization: the reset at the start of a run is a second one',
}

# The mutants that survive every stage and are NOT equivalent: what would kill them, and why that cannot be built on this machine (a survivor that is not listed here or in EQUIVALENT is a finding).
ARGUED_SURVIVORS = {
    'N13': 'the depth of the locus after a link, narrowed to int, is observable only when the walk compares symbols INSIDE an edge whose node depth is at least 2^31 (length < depth with depth >= 2^31): at the nodes of the closed forms (a^n has a node at every depth, (ab)^m and (a^1000 b)* have edges of at most 1,000 symbols) the match length equals the node depth, `length < depth` is false for the original and for the narrowed (negative) depth alike, and the child lookup follows; a text with an internal edge of 2^31 symbols needs a real index with a repeat that long (S3.3 reached the same wall: N44), or a test double navigator with its own Link, which this package did not write',
    'N15': 'the same as N13 for the node reached by a child step',
    'N25': 'the depth of a leaf of 2^31 symbols or more (a unique suffix that long): its edge is compared symbol by symbol against the query; narrowed to a negative number the walk stops at the leaf. The closed forms have leaves of one symbol below their last node (a^n), so the comparison never starts; needs the same long edge as N13',
    'V29': 'the check `parentDepth >= t` re-asserts what the scan of `Borders` guarantees (it stops at the first LCP value below t read from the LCP array), so only a defect of `Borders` can make it fire, not the damage of a section: a pyramid entry changed to 0, to v + 7 or to 10^6 (three texts, 106 damaged containers) and a PSI entry changed to a wrong rank or out of the ranks (four texts, 708 damaged containers) were walked at the level Header, and the checks that meet them (at least 14, 7 and 0 containers, 42, 705 and 0 calls; pinned by `MsDamageTests`) are the other ones; the mutant takes the smaller of the two border values for the check, which only weakens an assertion that never fires',
    'V40': 'the same check dropped (kept as `parentDepth < 0`): see V29',
    'W26': 'V29 for the long navigator',
    'W33': 'V40 for the long navigator',
}
