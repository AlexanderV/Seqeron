"""Read-start arrays of Velvet 1.2.10 (graph.c ShortReadMarker arrays), transcribed as text for audit round 8 (F730).  Nothing was compiled or run.

  graph.c            activateReadStarts, addReadStart, blurLastShortReadMarker, createNodeReadStartArrays, orderNodeReadStartArrays, commonNodeReads,
                     extractFrontOfNodeReads, extractBackOfNodeReads, spreadReadIDs, injectShortReads, mergeNodeReads, foldSymmetricalNodeReads,
                     shareReadStarts, destroyNode (frees both arrays)
  concatenatedGraph.c  concatenateReadStarts
  correctedGraph.c   remapNodeMarkersOntoNeighbour / remapBackOfNodeMarkersOntoNeighbour / foldSymmetricalNode / remapEmptyPathMarkersOntoMiddlePathSimple /
                     concatenateNodesAndVaccinate (the read-start branches)
  graphReConstruction.c  threadSequenceThroughGraph (readTracking branch), fillUpGraph (ghost pass, arrays ordered by read id)

An array is a list of [read id, position, offset]; a node without array is absent from g.reads (Velvet: NULL, count 0).  Used by tourbus_explicit_oracle
and velvet_numbering_oracle when the graph carries `reads`.
"""


def tdiv(a, b):
    q = abs(a) // abs(b)
    return q if (a >= 0) == (b >= 0) else -q


def short(x):
    """C ShortLength (int16) store."""
    x &= 0xFFFF
    return x - 0x10000 if x >= 0x8000 else x


def get(g, node):
    a = g.reads.get(node.id)
    return a if a else None


def put(g, node, arr):
    if arr:
        g.reads[node.id] = arr
    else:
        g.reads.pop(node.id, None)


def add_read_start(g, node, seq_id, position, offset):
    g.reads.setdefault(node.id, []).append([seq_id, position, short(offset)])


def blur_last(g, node):
    arr = g.reads.get(node.id)
    if not arr:
        raise RuntimeError('blurLastShortReadMarker abort')
    arr[-1][1] = -1


def order_arrays(g):
    for key in list(g.reads):
        g.reads[key] = sorted(g.reads[key], key=lambda m: m[0])


def destroy_node_reads(g, node):
    g.reads.pop(abs(node.id), None)
    g.reads.pop(-abs(node.id), None)


def common(g, a, b):
    if a is None or b is None:
        return None
    t = get(g, a)
    s = get(g, b)
    if s is None or t is None:
        return None
    out = []
    si = ti = 0
    while si < len(s) and ti < len(t):
        sv, tv = s[si][0], t[ti][0]
        if sv < tv:
            out.append([sv, -1, -1]); si += 1
        elif sv == tv:
            out.append([sv, -1, -1]); si += 1; ti += 1
        else:
            out.append([tv, -1, -1]); ti += 1
    while si < len(s):
        out.append([s[si][0], -1, -1]); si += 1
    while ti < len(t):
        out.append([t[ti][0], -1, -1]); ti += 1
    return out


def extract_front(g, node, breakpoint, source_marker, prev_node):
    """Returns (array, length); prev_node = getNode(getPreviousInSequence(sourceMarker))."""
    if node is None:
        return None, 0
    if breakpoint == 0:
        arr = common(g, node, prev_node.twin if prev_node is not None else None)
        return arr, (len(arr) if arr else 0)
    src = get(g, node)
    if src is None:
        return None, 0
    rev = len(node.desc) - breakpoint
    merge = []
    new = []
    merge_len = 0
    for rid, pos, off in src:
        if pos == -1:
            merge.append([rid, -1, -1]); merge_len += 1
            new.append([rid, -1, -1])
        else:
            finish = pos - off + g.lengths[rid - 1]
            if pos < rev:
                new.append([rid, pos, off])
                if finish > rev:
                    merge.append([rid, 0, short(off + rev - pos)])      # saddle read: stored, but not counted
            elif finish > rev:
                merge.append([rid, pos - rev, off]); merge_len += 1
    put(g, node, new)
    return merge, merge_len


def extract_back(g, node, breakpoint, source_marker, prev_node):
    if node is None:
        return None, 0
    if breakpoint == 0:
        arr = common(g, prev_node, node)
        return arr, (len(arr) if arr else 0)
    src = get(g, node)
    if src is None:
        return None, 0
    merge = []
    new = []
    for rid, pos, off in src:
        if pos == -1:
            merge.append([rid, -1, -1])
            new.append([rid, -1, -1])
        else:
            finish = pos - off + g.lengths[rid - 1]
            if pos < breakpoint:
                merge.append([rid, pos, off])
                if finish > breakpoint:
                    new.append([rid, 0, short(off + breakpoint - pos)])
            elif finish > breakpoint:
                new.append([rid, pos - breakpoint, off])
    put(g, node, new)
    return merge, len(merge)


def spread(g, reads, count, node):
    if reads is None or node is None:
        return
    tgt = get(g, node)
    if tgt is None:
        put(g, node, [[reads[i][0], -1, -1] for i in range(count)])
        return
    out = []
    si = ti = 0
    while si < count and ti < len(tgt):
        sv, tv = reads[si][0], tgt[ti][0]
        if sv < tv:
            out.append([sv, -1, -1]); si += 1
        elif sv == tv:
            out.append([sv, -1, -1]); si += 1; ti += 1
        else:
            out.append(list(tgt[ti])); ti += 1
    while si < count:
        out.append([reads[si][0], -1, -1]); si += 1
    while ti < len(tgt):
        out.append(list(tgt[ti])); ti += 1
    put(g, node, out)


def inject(g, source, count, node):
    if count == 0:
        return
    tgt = get(g, node)
    if tgt is None:
        put(g, node, [list(m) for m in source[:count]])
        return
    out = []
    si = ti = 0
    while si < count and ti < len(tgt):
        s, t = source[si], tgt[ti]
        if s[0] < t[0]:
            out.append(list(s)); si += 1
        elif s[0] == t[0]:
            if s[1] == -1 and t[1] == -1:
                out.append([s[0], -1, -1])
            elif s[1] == -1:
                out.append(list(t))
            elif t[1] == -1:
                out.append(list(s))
            else:
                out.append([s[0], min(s[1], t[1]), min(s[2], t[2])])
            si += 1; ti += 1
        else:
            out.append(list(t)); ti += 1
    while si < count:
        out.append(list(source[si])); si += 1
    while ti < len(tgt):
        out.append(list(tgt[ti])); ti += 1
    put(g, node, out)


def merge_node_reads(g, target, source):
    if source is None or target is None:
        return
    arr = get(g, source)
    if arr is None:
        return
    g.reads.pop(source.id, None)
    inject(g, arr, len(arr), target)


def fold(g, node):
    if node is None:
        return
    s = get(g, node)
    t = get(g, node.twin)
    if s is None and t is None:
        return
    s = s or []
    t = t or []
    ids = []
    si = ti = 0
    while si < len(s) and ti < len(t):
        sv, tv = s[si][0], t[ti][0]
        if sv < tv:
            ids.append(sv); si += 1
        elif sv == tv:
            ids.append(sv); si += 1; ti += 1
        else:
            ids.append(tv); ti += 1
    ids += [m[0] for m in s[si:]]
    ids += [m[0] for m in t[ti:]]
    put(g, node.twin, [[i, -1, -1] for i in ids])
    put(g, node, [[i, -1, -1] for i in ids])


def concatenate_read_starts(g, target, source):
    if target is None or source is None:
        return
    arr = get(g, source)
    n = len(target.desc)
    if arr:
        for m in arr:
            if m[1] != -1:
                m[1] += n
    tarr = get(g, target.twin)
    n = len(source.desc)
    if tarr:
        for m in tarr:
            if m[1] != -1:
                m[1] += n
    merge_node_reads(g, target, source)
    merge_node_reads(g, target.twin, source.twin)


def dump(g):
    lines = []
    for i in range(1, g.n + 1):
        nd = g.nodes[i]
        if nd is None:
            continue
        for x in (nd, nd.twin):
            a = get(g, x)
            if a:
                lines.append('R %d %s' % (x.id, ' '.join('%d:%d:%d' % tuple(m) for m in a)))
    return lines
