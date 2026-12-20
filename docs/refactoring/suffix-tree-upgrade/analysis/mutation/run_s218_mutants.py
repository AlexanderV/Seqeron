#!/usr/bin/env python3
"""S2.18, row T12: single-site mutants of the production lines that the package added or changed (the 64-bit traversal `WideTraversal`, the bulk minimum of the suffix array `SaView.MinOf` / `PosSource.MinOf`, the wrapper of the index, the public member
and the adapter), each run against the tests of the package. The method of S2.17 (analysis/mutation/run_s217_mutants.py): a worktree of the commit under test (made by the caller: `git worktree add --detach DIR COMMIT`), built once; for every mutant the
text of one source file is replaced (the old text must occur exactly once), the test project is built (a build error is NOT a kill: the mutant is reported BUILD-FAIL and fixed), the tests run (`dotnet test --no-build --filter`), the file is restored.
A mutant is KILLED when a test fails (or the run hangs past the timeout); it SURVIVES when every test passes. The equivalent mutants are argued in EQUIVALENT below; a survivor that is not argued is NOT MET.
usage: python3 -I run_s218_mutants.py --worktree DIR --out table.tsv [--only W01,W02] [--timeout 180]
the table: id, what, file, result (killed / SURVIVED / equivalent-survived / BUILD-FAIL / APPLY-FAIL), the first failing test, seconds."""
import os
import re
import subprocess
import sys
import time

ESA = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
WT = ESA + 'WideTraversal.cs'
SAV = ESA + 'SaView.cs'
POS = ESA + 'PosSource.cs'
IDX = ESA + 'EsaIndex.TraverseLong.cs'
TREE = ESA + 'EsaSuffixTree.Diagnostics.cs'
PROJECT = 'tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj'
# stage 1: the classes of the package (about 25 s); stage 2, only for a mutant that survives stage 1: the wider set of the traversal and the views
FILTER = 'FullyQualifiedName~TraverseLong|FullyQualifiedName~TraverseGeneratedSelfTests|FullyQualifiedName~SaViewMinOfTests|FullyQualifiedName~TraverseGoldenTests'
FILTER2 = 'FullyQualifiedName~Esa.Tests.Views|FullyQualifiedName~WideIndexTests|FullyQualifiedName~EsaTraverseTests|FullyQualifiedName~SesaReaderIsolationTests|FullyQualifiedName~Esa.Tests.Api|FullyQualifiedName~Esa.Tests.Navigation'

MUTANTS = [
    # ---- the empty text and the root
    ('W01', 'the empty text reports the one root event with no leaf', WT, '            visitor.VisitNode(0, 0, 0, 0, 0);\n            return new WideTraversalReport(0, 1, 1, 0);', '            visitor.VisitNode(0, 0, 1, 0, 0);\n            return new WideTraversalReport(0, 1, 1, 0);'),
    ('W02', 'the empty text reports one internal node', WT, 'return new WideTraversalReport(0, 1, 1, 0);', 'return new WideTraversalReport(0, 0, 1, 0);'),
    ('W03', 'the root has n + 1 leaves', WT, 'visitor.VisitNode(0, 0, n + 1, CountChildren(cells, firstOfRoot, n, mapped), 0);', 'visitor.VisitNode(0, 0, n, CountChildren(cells, firstOfRoot, n, mapped), 0);'),
    ('W04', 'the first l-index of the root is checked', WT, '        if (mapped) CheckFirst(firstOfRoot, 0, n);\n', ''),
    ('W05', 'the root is the first frame: its first l-index', WT, 'NextBoundary = firstOfRoot, Rb = n, Ell = 0, Occ = -1, ArgMin = -1, Exits = 0', 'NextBoundary = firstOfRoot, Rb = n, Ell = 0, Occ = 0, ArgMin = 0, Exits = 0'),
    ('W06', 'the root owes no exit', WT, 'Ell = 0, Occ = -1, ArgMin = -1, Exits = 0 };', 'Ell = 0, Occ = -1, ArgMin = -1, Exits = 1 };'),
    ('W07', 'the root counts as an internal node', WT, 'long leaves = 0, internalNodes = 1, scanned = 0;', 'long leaves = 0, internalNodes = 0, scanned = 0;'),
    ('W08', 'the minimum of the root is not known (every child is scanned)', WT, 'Occ = -1, ArgMin = -1, Exits = 0 };', 'Occ = -1, ArgMin = 0, Exits = 0 };'),
    # ---- the walk
    ('W09', 'a frame whose next child is past its right bound is finished', WT, '            if (f.A > f.Rb)\n', '            if (f.A >= f.Rb)\n'),
    ('W10', 'a finished frame owes all its exits', WT, 'for (long exits = f.Exits; exits > 0; exits--) visitor.ExitBranch();', 'for (long exits = f.Exits; exits > 1; exits--) visitor.ExitBranch();'),
    ('W11', 'a finished frame is dropped', WT, '                count--;\n                continue;', '                continue;'),
    ('W12', 'the last child is the one without a later boundary', WT, 'bool lastChild = f.NextBoundary < 0;', 'bool lastChild = f.NextBoundary <= 0;'),
    ('W13', 'a child ends before the next boundary', WT, 'long b = lastChild ? f.Rb : f.NextBoundary - 1;', 'long b = lastChild ? f.Rb : f.NextBoundary;'),
    ('W14', 'the last child ends at the right bound', WT, 'long b = lastChild ? f.Rb : f.NextBoundary - 1;', 'long b = lastChild ? f.Rb - 1 : f.NextBoundary - 1;'),
    ('W15', 'the boundary after the next one is read from the child table', WT, 'long next = lastChild ? -1 : cells.Next(f.NextBoundary, f.Rb);', 'long next = lastChild ? -1 : cells.Next(f.NextBoundary + 1, f.Rb);'),
    ('W16', 'a child that ends before it starts is damage', WT, '(b < a || b > f.Rb ||', '(b > f.Rb ||'),
    ('W17', 'a child that ends after its parent is damage', WT, '(b < a || b > f.Rb ||', '(b < a ||'),
    ('W18', 'a boundary that does not advance is damage', WT, '(next <= f.NextBoundary || next > f.Rb)', '(next < f.NextBoundary || next > f.Rb)'),
    ('W19', 'a boundary outside the interval is damage', WT, '(next <= f.NextBoundary || next > f.Rb)', '(next <= f.NextBoundary)'),
    ('W20', 'the checks of the child table are made for a container only', WT, 'if (mapped && (b < a ||', 'if (!mapped && (b < a ||'),
    ('W21', 'a tree that needs more frames than the bound is refused', WT, 'if (!lastChild && a != b && count == maxOpenFrames) throw TooDeep(maxOpenFrames);', 'if (!lastChild && a != b && count > maxOpenFrames) throw TooDeep(maxOpenFrames);'),
    ('W22', 'a leaf needs no frame, so it is never refused for the bound', WT, 'if (!lastChild && a != b && count == maxOpenFrames)', 'if (!lastChild && count == maxOpenFrames)'),
    ('W23', 'the last child needs no new frame, so it is never refused for the bound', WT, 'if (!lastChild && a != b && count == maxOpenFrames)', 'if (a != b && count == maxOpenFrames)'),
    ('W24', 'the walk goes on to the next child', WT, '            f.A = b + 1;\n', '            f.A = b;\n'),
    ('W25', 'the walk remembers the boundary after it', WT, '            f.NextBoundary = next;\n', ''),
    ('W26', 'the edge starts at the parent depth', WT, 'long p = position + ell;', 'long p = position;'),
    ('W27', 'the key of a branch is the symbol at the start of the edge', WT, 'visitor.EnterBranch((ulong)p < (ulong)n ? text.At(p) : -1);', 'visitor.EnterBranch((ulong)p <= (ulong)n ? text.At(p) : -1);'),
    ('W28', 'the key of the terminator is -1', WT, '(ulong)p < (ulong)n ? text.At(p) : -1);', '(ulong)p < (ulong)n ? text.At(p) : 0);'),
    ('W29', 'a leaf is a child of one rank', WT, '            if (a == b)\n            {\n                if (mapped)', '            if (a == b + 1)\n            {\n                if (mapped)'),
    ('W30', 'a position above n is damage at its leaf', WT, 'if ((ulong)position > (ulong)n) throw new InvalidDataException("the suffix array holds a position outside the text', 'if ((ulong)position > (ulong)n + 1) throw new InvalidDataException("the suffix array holds a position outside the text'),
    ('W31', 'the positions of the leaves are summed', WT, '                    sum += (ulong)position;\n', ''),
    ('W32', 'the squares of the positions of the leaves are summed', WT, '                    squares += (UInt128)(ulong)position * (ulong)position;\n', ''),
    ('W33', 'the leaves are counted', WT, '                leaves++;\n', ''),
    ('W34', 'a leaf reports its start, no end, one leaf, no child and the parent depth', WT, 'visitor.VisitNode(p, -1, 1, 0, ell);', 'visitor.VisitNode(p, -1, 1, 0, ell + 1);'),
    ('W35', 'a leaf ends its branch', WT, '                visitor.VisitNode(p, -1, 1, 0, ell);\n                visitor.ExitBranch();', '                visitor.VisitNode(p, -1, 1, 0, ell);'),
    ('W36', 'the first l-index of a child is that of its side', WT, 'long first = cells.First(a, b, lastChild);', 'long first = cells.First(a, b, !lastChild);'),
    ('W37', 'the first l-index of a child is checked', WT, '            if (mapped) CheckFirst(first, a, b);\n', ''),
    ('W38', 'a child as deep as its parent is damage', WT, '(childEll <= ell || childEll > n)', '(childEll < ell || childEll > n)'),
    ('W39', 'a child deeper than the text is damage', WT, '(childEll <= ell || childEll > n)', '(childEll <= ell || childEll >= n)'),
    ('W40', 'the depth of a child is checked for a container only', WT, 'if (mapped && (childEll <= ell || childEll > n)) throw', 'if (!mapped && (childEll <= ell || childEll > n)) throw'),
    ('W41', 'the child that holds the minimum of its parent inherits it', WT, '            if ((ulong)(parentArg - a) <= (ulong)(b - a))\n', '            if (parentArg == long.MinValue)\n'),
    ('W42', 'the minimum of the parent is inherited by a child that lies after it', WT, '(ulong)(parentArg - a) <= (ulong)(b - a)', 'parentArg >= a'),
    ('W43', 'the minimum of the parent is inherited by a child that lies before it', WT, '(ulong)(parentArg - a) <= (ulong)(b - a)', 'parentArg <= b'),
    ('W44', 'the inherited minimum is the parent\'s', WT, '                occ = parentOcc;\n                arg = parentArg;', '                occ = parentOcc;\n                arg = a;'),
    ('W45', 'the inherited occurrence is the parent\'s', WT, '                occ = parentOcc;\n', '                occ = parentArg;\n'),
    ('W46', 'the other children are scanned over all their ranks', WT, 'occ = sa.MinOf(a, b, scanLimit, out arg);', 'occ = sa.MinOf(a, b - 1, scanLimit, out arg);'),
    ('W47', 'the scan of the children of a container is limited to the text', WT, 'long scanLimit = mapped ? n : long.MaxValue;', 'long scanLimit = long.MaxValue;'),
    ('W48', 'the scan of a text in memory is not limited', WT, 'long scanLimit = mapped ? n : long.MaxValue;', 'long scanLimit = n;'),
    ('W49', 'the ranks that the scans read are counted', WT, '                scanned += b - a + 1;\n', ''),
    ('W50', 'an internal node starts at its occurrence plus the parent depth', WT, 'visitor.VisitNode(occ + ell, occ + childEll, b - a + 1,', 'visitor.VisitNode(occ, occ + childEll, b - a + 1,'),
    ('W51', 'an internal node ends at its occurrence plus its depth', WT, 'visitor.VisitNode(occ + ell, occ + childEll, b - a + 1,', 'visitor.VisitNode(occ + ell, occ + ell, b - a + 1,'),
    ('W52', 'an internal node has the leaves of its ranks', WT, 'visitor.VisitNode(occ + ell, occ + childEll, b - a + 1,', 'visitor.VisitNode(occ + ell, occ + childEll, b - a,'),
    ('W53', 'an internal node counts its children', WT, 'CountChildren(cells, first, b, mapped), ell);', 'CountChildren(cells, first, b, mapped) - 1, ell);'),
    ('W54', 'an internal node reports the depth of its parent', WT, 'CountChildren(cells, first, b, mapped), ell);', 'CountChildren(cells, first, b, mapped), childEll);'),
    ('W55', 'the internal nodes are counted', WT, '            internalNodes++;\n', ''),
    ('W56', 'a child frame starts at its first rank', WT, 'var frame = new Frame { A = a, NextBoundary = first, Rb = b, Ell = childEll, Occ = occ, ArgMin = arg };', 'var frame = new Frame { A = a + 1, NextBoundary = first, Rb = b, Ell = childEll, Occ = occ, ArgMin = arg };'),
    ('W57', 'a child frame has its depth', WT, 'Rb = b, Ell = childEll, Occ = occ, ArgMin = arg };', 'Rb = b, Ell = ell, Occ = occ, ArgMin = arg };'),
    ('W58', 'a child frame carries its occurrence', WT, 'Rb = b, Ell = childEll, Occ = occ, ArgMin = arg };', 'Rb = b, Ell = childEll, Occ = parentOcc, ArgMin = arg };'),
    ('W59', 'a child frame carries the rank of its minimum', WT, 'Rb = b, Ell = childEll, Occ = occ, ArgMin = arg };', 'Rb = b, Ell = childEll, Occ = occ, ArgMin = parentArg };'),
    ('W60', 'the frame of the last child takes the place of its parent', WT, '                frames[count - 1] = frame;\n', '                frames[count++] = frame;\n'),
    ('W61', 'the frame of the last child owes the exits of its parent', WT, 'frame.Exits = parentExits + 1;', 'frame.Exits = 1;'),
    ('W62', 'the frame of the last child owes its own exit', WT, 'frame.Exits = parentExits + 1;', 'frame.Exits = parentExits;'),
    ('W63', 'the frame of another child owes its own exit', WT, '                frame.Exits = 1;\n', '                frame.Exits = 0;\n'),
    ('W64', 'the stack grows when it is full', WT, 'if (count == frames.Length) Array.Resize(', 'if (count == frames.Length + 1) Array.Resize('),
    ('W65', 'the stack doubles', WT, 'frames.Length > maxOpenFrames / 2 ? maxOpenFrames : frames.Length * 2', 'frames.Length > maxOpenFrames / 2 ? maxOpenFrames : frames.Length'),
    ('W66', 'the stack never grows past the bound', WT, 'frames.Length > maxOpenFrames / 2 ? maxOpenFrames : frames.Length * 2', 'frames.Length * 2'),
    ('W67', 'the peak of the stack is kept', WT, '                if (count > peak) peak = count;\n', ''),
    ('W68', 'the peak is the most frames at one time', WT, 'if (count > peak) peak = count;', 'if (count < peak) peak = count;'),
    # ---- the checks at the end and the counts of the children
    ('W69', 'the permutation is checked for a container only', WT, '        if (mapped) CheckPermutation(n, leaves, sum, squares);', '        if (!mapped) CheckPermutation(n, leaves, sum, squares);'),
    ('W70', 'the permutation is checked', WT, '        if (mapped) CheckPermutation(n, leaves, sum, squares);\n', ''),
    ('W71', 'the sum of the positions is that of a permutation of 0..n', WT, 'UInt128 expectedSum = m * (m + 1) / 2;', 'UInt128 expectedSum = m * (m + 1) / 3;'),
    ('W72', 'the sum of the squares of the positions is that of a permutation of 0..n', WT, 'UInt128 expectedSquares = m * (m + 1) * ((2 * m) + 1) / 6;', 'UInt128 expectedSquares = m * (m + 1) * ((2 * m) + 1) / 5;'),
    ('W73', 'the sum of the positions is compared', WT, 'if (leaves != n + 1 || sum != expectedSum || squares != expectedSquares) throw', 'if (leaves != n + 1 || squares != expectedSquares) throw'),
    ('W74', 'the sum of the squares is compared', WT, 'if (leaves != n + 1 || sum != expectedSum || squares != expectedSquares) throw', 'if (leaves != n + 1 || sum != expectedSum) throw'),
    ('W75', 'the number of the leaves is compared', WT, 'if (leaves != n + 1 || sum != expectedSum || squares != expectedSquares) throw', 'if (sum != expectedSum || squares != expectedSquares) throw'),
    ('W76', 'the number of the leaves is n + 1', WT, 'if (leaves != n + 1 || sum', 'if (leaves != n || sum'),
    ('W77', 'a node has the children that its l-indices make, plus the first', WT, '        long count = 1;\n        for (long k = first; k >= 0;)', '        long count = 0;\n        for (long k = first; k >= 0;)'),
    ('W78', 'every l-index is a child', WT, '            count++;\n            long next = cells.Next(k, rb);', '            count += 2;\n            long next = cells.Next(k, rb);'),
    ('W79', 'the l-indices of an interval must increase', WT, 'if (mapped && next >= 0 && (next <= k || next > rb)) throw DamagedChildTable();', 'if (mapped && next >= 0 && (next < k || next > rb)) throw DamagedChildTable();'),
    ('W80', 'the l-indices of an interval must stay inside it', WT, 'if (mapped && next >= 0 && (next <= k || next > rb)) throw DamagedChildTable();', 'if (mapped && next >= 0 && (next <= k)) throw DamagedChildTable();'),
    ('W81', 'the l-indices are checked for a container only', WT, 'if (mapped && next >= 0 && (next <= k ||', 'if (!mapped && next >= 0 && (next <= k ||'),
    ('W82', 'the first l-index is above the left bound', WT, 'if (first <= lb || first > rb) throw DamagedChildTable();', 'if (first < lb || first > rb) throw DamagedChildTable();'),
    ('W83', 'the first l-index is at most the right bound', WT, 'if (first <= lb || first > rb) throw DamagedChildTable();', 'if (first <= lb || first >= rb) throw DamagedChildTable();'),
    ('W84', 'the bound of the stack must be positive', WT, '        ArgumentOutOfRangeException.ThrowIfLessThan(maxOpenFrames, 1);\n', ''),
    ('W85', 'the bound of the stack is 2^24', WT, 'internal const int MaxOpenFrames = 1 << 24;', 'internal const int MaxOpenFrames = 1 << 23;'),
    ('W86', 'the adapter hands the leaf count on', WT, 'public void VisitNode(long startIndex, long endIndex, long leafCount, long childCount, long depth) => inner.VisitNode(startIndex, endIndex, leafCount, childCount, depth);', 'public void VisitNode(long startIndex, long endIndex, long leafCount, long childCount, long depth) => inner.VisitNode(startIndex, endIndex, childCount, leafCount, depth);'),
    ('W87', 'the adapter hands the key on', WT, 'public void EnterBranch(int key) => inner.EnterBranch(key);', 'public void EnterBranch(int key) => inner.EnterBranch(key + 1);'),
    ('W88', 'the adapter hands the exit on', WT, 'public void ExitBranch() => inner.ExitBranch();', 'public void ExitBranch() { }'),
    # ---- the bulk minimum of the suffix array
    ('M01', 'MinOf: a range that starts below the first rank is damage', SAV, 'if (lo < 0 || hi < lo || hi >= Count) ThrowOutside(hi < lo ? lo : hi);', 'if (hi < lo || hi >= Count) ThrowOutside(hi < lo ? lo : hi);'),
    ('M02', 'MinOf: a range that ends before it starts is damage', SAV, 'if (lo < 0 || hi < lo || hi >= Count) ThrowOutside(hi < lo ? lo : hi);', 'if (lo < 0 || hi >= Count) ThrowOutside(hi < lo ? lo : hi);'),
    ('M03', 'MinOf: a range that ends past the last rank is damage', SAV, 'if (lo < 0 || hi < lo || hi >= Count) ThrowOutside(hi < lo ? lo : hi);', 'if (lo < 0 || hi < lo || hi > Count) ThrowOutside(hi < lo ? lo : hi);'),
    ('M04', 'MinOf: the minimum of an array is the smallest entry', SAV, '                ulong v = (ulong)array[i]; // an entry of an array is a position (not negative: a negative one is a huge number here and damage)\n                if (v < min)', '                ulong v = (ulong)array[i]; // an entry of an array is a position (not negative: a negative one is a huge number here and damage)\n                if (v > min)'),
    ('M05', 'MinOf: the minimum of a 5-byte section is the smallest entry', SAV, '                ulong v = Load40(i);\n                if (v < min)', '                ulong v = Load40(i);\n                if (v > min)'),
    ('M06', 'MinOf: the minimum of a 4-byte section is the smallest entry', SAV, '                ulong v = entries[i];\n                if (v < min)', '                ulong v = entries[i];\n                if (v > min)'),
    ('M07', 'MinOf: the rank of the minimum of an array', SAV, '                if (v < min)\n                {\n                    min = v;\n                    at = i;\n                }\n\n                if (v > max) max = v;\n            }\n        }\n        else if', '                if (v < min)\n                {\n                    min = v;\n                }\n\n                if (v > max) max = v;\n            }\n        }\n        else if'),
    ('M08', 'MinOf: the first rank of a minimum that repeats', SAV, '                ulong v = Load40(i);\n                if (v < min)', '                ulong v = Load40(i);\n                if (v <= min)'),
    ('M09', 'MinOf: the largest entry is kept', SAV, '                ulong v = entries[i];\n                if (v < min)\n                {\n                    min = v;\n                    at = i;\n                }\n\n                if (v > max) max = v;', '                ulong v = entries[i];\n                if (v < min)\n                {\n                    min = v;\n                    at = i;\n                }\n\n                if (v < max) max = v;'),
    ('M10', 'MinOf: an entry above the limit is damage', SAV, 'if (max > (ulong)limit) SaViewErrors.OutsideText((long)max);', 'if (max >= (ulong)limit) SaViewErrors.OutsideText((long)max);'),
    ('M11', 'MinOf: the limit is checked', SAV, '        if (max > (ulong)limit) SaViewErrors.OutsideText((long)max);\n', ''),
    ('M12', 'MinOf: a 5-byte section is read as 5 bytes', SAV, '        else if ((Flags & FiveBytes) != 0)\n        {\n            for (long i = lo; i <= hi; i++)\n            {\n                ulong v = Load40(i);', '        else if ((Flags & FiveBytes) == 0)\n        {\n            for (long i = lo; i <= hi; i++)\n            {\n                ulong v = Load40(i);'),
    ('M13', 'MinOf: the rank is handed back', SAV, '        rank = at;\n        return (long)min;', '        rank = lo;\n        return (long)min;'),
    ('P01', 'PosSource.MinOf: the generic minimum is the smallest element', POS, '            if (v < min)\n            {\n                min = v;\n                rank = i;\n            }', '            if (v > min)\n            {\n                min = v;\n                rank = i;\n            }'),
    ('P02', 'PosSource.MinOf: the range includes its last rank', POS, '        for (long i = lo; i <= hi; i++)\n        {\n            long v = this[i];', '        for (long i = lo; i < hi; i++)\n        {\n            long v = this[i];'),
    ('P03', 'PosSource.MinOf: an element above the limit is damage', POS, 'if ((ulong)v > (ulong)limit) SaViewErrors.OutsideText(v);', 'if ((ulong)v >= (ulong)limit) SaViewErrors.OutsideText(v);'),
    ('P04', 'PosSource.MinOf: the limit is checked', POS, '            if ((ulong)v > (ulong)limit) SaViewErrors.OutsideText(v);\n', ''),
    ('P05', 'PosSource.MinOf: the rank is that of the minimum', POS, '                min = v;\n                rank = i;', '                min = v;\n                rank = lo;'),
    ('P06', 'ViewSource.MinOf: a view reads its entries in one loop', POS, '        internal override long MinOf(long lo, long hi, long limit, out long rank) => view.MinOf(lo, hi, limit, out rank);', '        internal override long MinOf(long lo, long hi, long limit, out long rank) => base.MinOf(lo, hi, limit, out rank);'),
    # ---- the index and the public member
    ('I01', 'TraverseLong of the index: a container is walked as a container', IDX, 'new EsaLetters(TextView), IsMapped, visitor, maxOpenFrames);', 'new EsaLetters(TextView), false, visitor, maxOpenFrames);'),
    ('I02', 'TraverseLong of the index: the bound is the caller\'s', IDX, 'new EsaLetters(TextView), IsMapped, visitor, maxOpenFrames);', 'new EsaLetters(TextView), IsMapped, visitor);'),
    ('I03', 'TraverseLong of the index: the text is the text of the index', IDX, 'WideTraversal.Run(_length,', 'WideTraversal.Run(_length - 1,'),
    ('T01', 'EsaSuffixTree.TraverseLong: a disposed tree is refused', TREE, '    public void TraverseLong(ISuffixTreeLongVisitor visitor)\n    {\n        using ReadScope scope = Enter();\n        ArgumentNullException.ThrowIfNull(visitor);', '    public void TraverseLong(ISuffixTreeLongVisitor visitor)\n    {\n        ArgumentNullException.ThrowIfNull(visitor);'),
    ('T02', 'EsaSuffixTree.TraverseLong: a null visitor is refused', TREE, '        using ReadScope scope = Enter();\n        ArgumentNullException.ThrowIfNull(visitor);\n        _index.TraverseLong(', '        using ReadScope scope = Enter();\n        _index.TraverseLong('),
    ('T03', 'EsaSuffixTree.TraverseLong: the walk has the bound of the stack of the default', TREE, '        _index.TraverseLong(new LongVisitorAdapter(visitor));', '        _index.TraverseLong(new LongVisitorAdapter(visitor), 1);'),
    # ---- the other executable lines (one mutant a line that the sections above do not reach)
    ('L01', 'the source of the suffix array is not null', WT, '        ArgumentNullException.ThrowIfNull(sa);\n', ''),
    ('L02', 'the source of the child table is not null', WT, '        ArgumentNullException.ThrowIfNull(cells);\n', ''),
    ('L03', 'the source of the text is not null', WT, '        ArgumentNullException.ThrowIfNull(text);\n', ''),
    ('L04', 'the empty text is the text of no symbol', WT, '        if (n == 0)\n', '        if (n == 1)\n'),
    ('L05', 'the first l-index of the root is read for the root (a first child of the whole interval)', WT, 'long firstOfRoot = cells.First(0, n, true);', 'long firstOfRoot = cells.First(0, n, false);'),
    ('L06', 'the stack starts with room for the root', WT, 'var frames = new Frame[64];', 'var frames = new Frame[0];'),
    ('L07', 'the stack holds the root at the start (the peak is 1)', WT, 'int count = 1, peak = 1;', 'int count = 1, peak = 0;'),
    ('L08', 'no leaf is counted before the walk', WT, 'long leaves = 0, internalNodes = 1, scanned = 0;', 'long leaves = 1, internalNodes = 1, scanned = 0;'),
    ('L09', 'no scan is counted before the walk', WT, 'long leaves = 0, internalNodes = 1, scanned = 0;', 'long leaves = 0, internalNodes = 1, scanned = 1;'),
    ('L10', 'the sum of the positions starts at 0', WT, 'UInt128 sum = 0, squares = 0;', 'UInt128 sum = 1, squares = 0;'),
    ('L11', 'the sum of the squares starts at 0', WT, 'UInt128 sum = 0, squares = 0;', 'UInt128 sum = 0, squares = 1;'),
    ('L12', 'the walk goes on while a frame is open', WT, '        while (count > 0)\n', '        while (count > 1)\n'),
    ('L13', 'the frame at the top is the one that is walked', WT, 'ref Frame f = ref frames[count - 1];', 'ref Frame f = ref frames[0];'),
    ('L14', 'the next child starts at the next rank of the frame', WT, '            long a = f.A;\n', '            long a = f.Rb;\n'),
    ('L15', 'the depth of the parent is the depth of the frame', WT, 'long ell = f.Ell, parentOcc', 'long ell = 0, parentOcc'),
    ('L16', 'the parent owes its exits to the last child', WT, 'parentArg = f.ArgMin, parentExits = f.Exits;', 'parentArg = f.ArgMin, parentExits = 0;'),
    ('L17', 'the minimum of the parent is the rank in its frame', WT, 'parentArg = f.ArgMin, parentExits', 'parentArg = -1, parentExits'),
    ('L18', 'the leaf is the suffix at the first rank of the child', WT, '            long position = sa[a];\n', '            long position = sa[b];\n'),
    ('L19', 'the depth of a child is the LCP value at its first l-index', WT, 'long childEll = cells.Depth(first);', 'long childEll = cells.Depth(a);'),
    ('L20', 'a child that is the last child takes the place of its parent', WT, '            if (lastChild)\n            {\n                // nothing', '            if (!lastChild)\n            {\n                // nothing'),
    ('L21', 'a child that is not the last is pushed above its parent', WT, '                frames[count++] = frame;\n', '                frames[count] = frame;\n'),
    ('L22', 'the report holds the leaves first', WT, 'return new WideTraversalReport(leaves, internalNodes, peak, scanned);', 'return new WideTraversalReport(internalNodes, leaves, peak, scanned);'),
    ('L23', 'the l-indices of a node are followed', WT, '            k = next;\n', '            k = -1;\n'),
    ('L24', 'a node has the children that its l-indices make, and the count is returned', WT, '        return count;\n', '        return count + 1;\n'),
    ('L25', 'the sum of the positions of a permutation is that of 0..n (the largest position is n)', WT, 'UInt128 m = (ulong)n;', 'UInt128 m = (ulong)n + 1;'),
    ('L26', 'the refusal of the bound says how many levels', WT, 'needs more than {bound} open levels', 'needs more than {bound + 1} open levels'),
    ('L27', 'the initial minimum of a generic scan is the largest long', POS, '        long min = long.MaxValue;\n', '        long min = 0;\n'),
    ('L28', 'the result of a generic scan is its minimum', POS, '        return min;\n', '        return min + 1;\n'),
    ('L29', 'the largest entry starts at 0 (a limit of 0 holds the position 0)', SAV, 'ulong min = ulong.MaxValue, max = 0;', 'ulong min = ulong.MaxValue, max = 1;'),
    ('L30', 'the smallest entry starts at the largest value', SAV, 'ulong min = ulong.MaxValue, max = 0;', 'ulong min = 0, max = 0;'),
    ('L31', 'an index with an array is read as an array', SAV, '        if (_array is not null)\n        {\n            int[] array = _array;\n            for (long i = lo; i <= hi; i++)\n            {\n                ulong v = (ulong)array[i];', '        if (_array is null)\n        {\n            int[] array = _array!;\n            for (long i = lo; i <= hi; i++)\n            {\n                ulong v = (ulong)array[i];'),
    ('L32', 'a 4-byte section is read from its first entry', SAV, 'uint* entries = (uint*)_pointer;\n            for (long i = lo; i <= hi; i++)\n            {\n                ulong v = entries[i];', 'uint* entries = (uint*)_pointer + 1;\n            for (long i = lo; i <= hi; i++)\n            {\n                ulong v = entries[i];'),
    ('L33', 'the refusal of an entry outside the text names the entry', SAV, 'the suffix array holds the position {value}, which is outside the text', 'the suffix array holds the position {0}, which is outside the text'),
    ('L34', 'the first rank of the range is where the minimum is looked for in an array', SAV, '        long at = lo;\n        if (_array is not null)', '        long at = hi;\n        if (_array is not null)'),
]

# survivors that no test can kill, with the reason (a survivor that is not argued here is NOT MET)
EQUIVALENT = {
    'W05': 'the inheritance test of a root child needs ArgMin inside the child; the only rank 0 is the empty suffix, a leaf child of its own (the l-index 1 is always the first boundary of the root), so no internal child of the root contains rank 0 and the value of the root frame is never compared',
    'W08': 'same as W05: the root frame holds ArgMin = -1 so that no child inherits; ArgMin = 0 is inherited by no internal child, because rank 0 is a leaf child of its own',
    'W12': 'NextBoundary is an l-index in (left, right], never 0: the first boundary is checked by CheckFirst (above its left bound), every later one is above the one before it; "< 0" and "<= 0" differ at 0 only',
    'W16': 'b < a cannot happen after the other checks: a is the previous boundary (the previous next, checked to be above the one before it) or the left bound, and the first boundary is above the left bound; for the last child b = Rb >= a because a finished frame is left first',
    'W17': 'b > Rb cannot happen after the other checks: a boundary is checked to be at most Rb (next > Rb is refused, CheckFirst bounds the first one) so b = boundary - 1 < Rb, and the last child ends at Rb',
    'W48': 'a text in memory has a suffix array that the library built: a permutation of 0..n, so no entry is above n and the limit n is never exceeded; a limit of long.MaxValue and one of n give the same answer on every input that the in-memory index can hold',
    'W75': 'the walk visits every rank of [0, n] exactly once by construction: the children of an interval are cut at strictly ascending boundaries inside it (every other case is refused earlier), so the count of leaves is n + 1 whenever the walk ends; the comparison is a guard that the other checks make unreachable',
    'L18': 'a leaf has one rank, so sa[a] and sa[b] are the same entry; for an internal child every suffix of [a, b] shares the first childEll > ell symbols, so the key text[position + ell] is the same for sa[a] and sa[b] (the key is read before the child is told apart from a leaf); the two reads differ only in a damaged suffix array, which the permutation check and the scan refuse where they read',
    'L34': 'the initial value of the rank is overwritten at the first entry of every range: every entry is below ulong.MaxValue (an entry above the limit makes the call fail whatever the rank is, and the largest of the three stored forms is 2^40 - 1), so v < min holds at the first entry',
    'P06': 'performance only: ViewSource.MinOf calls the loop of the view in place of the generic loop over the indexer of the source; both return the same minimum, rank and refusal on the same entries (the tests check the generic loop over the closed-form readers and the loop of the view, directly and through PosSource.Of, against the same expected values); the mutant changes the speed (a virtual call a rank) and no result',
}


def sh(cmd, cwd, timeout):
    """runs a command in a session of its own and, on a timeout, kills the whole session: a mutant that makes the walk loop forever leaves a test host that `dotnet test` does not stop, and it would go on burning a core for the rest of the audit"""
    p = subprocess.Popen(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, start_new_session=True)
    try:
        out, _ = p.communicate(timeout=timeout)
        return p.returncode, out
    except subprocess.TimeoutExpired:
        try:
            os.killpg(p.pid, 9)
        except ProcessLookupError:
            pass
        out, _ = p.communicate()
        return -9, out or ''


def main(argv):
    opt = dict(zip(argv[::2], argv[1::2]))
    if '--worktree' not in opt or '--out' not in opt:
        print(__doc__)
        return 2
    wt, out = opt['--worktree'], opt['--out']
    only = set(opt['--only'].split(',')) if '--only' in opt else None
    timeout = int(opt.get('--timeout', '180'))
    env_build = ['dotnet', 'build', PROJECT, '-c', 'Release', '--nologo', '-p:NuGetAudit=false', '-p:RunAnalyzers=false', '-p:EnforceCodeStyleInBuild=false']
    rc, text = sh(env_build, wt, 1800)
    if rc != 0:
        print('the unmutated worktree does not build:\n' + text[-1500:])
        return 2
    for flt in (FILTER, FILTER2):
        rc, text = sh(['dotnet', 'test', PROJECT, '-c', 'Release', '--no-build', '--nologo', '--filter', flt], wt, 1800)
        if rc != 0:
            print('the unmutated worktree does not pass its tests:\n' + text[-1500:])
            return 2
    print('baseline passes', flush=True)
    rows = []
    for mid, what, rel, old, new in MUTANTS:
        if only and mid not in only:
            continue
        path = os.path.join(wt, rel)
        original = open(path).read()
        if original.count(old) != 1 or old == new:
            rows.append((mid, what, rel, 'APPLY-FAIL', f'old text occurs {original.count(old)} time(s)', 0.0))
            print(rows[-1], flush=True)
            continue
        t0 = time.time()
        try:
            open(path, 'w').write(original.replace(old, new))
            rc, text = sh(env_build, wt, 1800)
            if rc != 0:
                rows.append((mid, what, rel, 'BUILD-FAIL', (re.findall(r'error [A-Z]+\d+: [^\[]*', text) or [''])[0][:120], time.time() - t0))
            else:
                rc, text = sh(['dotnet', 'test', PROJECT, '-c', 'Release', '--no-build', '--nologo', '--filter', FILTER], wt, timeout)
                first = (re.findall(r'^\s*Failed (\S+)', text, re.M) or [''])[0]
                if rc == 0:
                    rc2, text2 = sh(['dotnet', 'test', PROJECT, '-c', 'Release', '--no-build', '--nologo', '--filter', FILTER2], wt, timeout)
                    first2 = (re.findall(r'^\s*Failed (\S+)', text2, re.M) or [''])[0]
                    if rc2 != 0:
                        rows.append((mid, what, rel, 'killed', 'stage 2: ' + (first2 or ('timeout' if rc2 == -9 else f'exit code {rc2}')), time.time() - t0))
                    else:
                        rows.append((mid, what, rel, 'equivalent-survived' if mid in EQUIVALENT else 'SURVIVED', EQUIVALENT.get(mid, ''), time.time() - t0))
                else:
                    rows.append((mid, what, rel, 'killed', first or ('timeout' if rc == -9 else f'exit code {rc}'), time.time() - t0))
        finally:
            open(path, 'w').write(original)
        print(rows[-1], flush=True)
    with open(out, 'w') as fh:
        fh.write('id\twhat\tfile\tresult\tfirst failing test / reason\tseconds\n')
        for r in rows:
            fh.write('\t'.join(str(x) if not isinstance(x, float) else f'{x:.1f}' for x in r) + '\n')
    bad = [r for r in rows if r[3] in ('SURVIVED', 'BUILD-FAIL', 'APPLY-FAIL')]
    print(f'{len(rows)} mutants: {sum(r[3] == "killed" for r in rows)} killed, {sum(r[3] == "equivalent-survived" for r in rows)} equivalent, {len(bad)} to look at')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
