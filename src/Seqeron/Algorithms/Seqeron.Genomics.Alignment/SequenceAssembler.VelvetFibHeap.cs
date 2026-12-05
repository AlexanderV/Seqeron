namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// The Fibonacci heap of Velvet 1.2.10 (<c>dfib.c</c> / <c>dfibHeap.c</c> for the double-valued Tour Bus queue, <c>fib.c</c> /
    /// <c>fibHeap.c</c> for the integer-keyed starting-point queue; the two files differ only in the key type), ported statement by
    /// statement so that equal keys leave the heap in exactly Velvet's order (that order depends on the root-list /
    /// child-list structure after <c>dfh_consolidate</c>, <c>dfh_cut</c> and <c>dfh_cascading_cut</c>). Entries are circular doubly
    /// linked lists; <c>dfh_insertel</c> only replaces the minimum on a strictly smaller key, <c>dfh_extractminel</c> moves the
    /// children of the minimum to the root list and consolidates by degree, <c>dfh_delete</c> is <c>replacekey(INT_MIN)</c> followed by an
    /// extract. The payload is a node index.
    /// </summary>
    internal sealed class VelvetFibHeap
    {
        private const double IntMin = -2147483648.0;

        internal sealed class Entry
        {
            public double Key;
            public int Data;
            public int Degree;
            public bool Mark;
            public Entry? Parent, Child;
            public Entry Left, Right;

            public Entry(double key, int data)
            {
                Key = key;
                Data = data;
                Left = this;
                Right = this;
            }
        }

        private Entry? _min, _root;
        private int _count;

        public int Count => _count;

        public Entry Insert(double key, int data)
        {
            var x = new Entry(key, data);
            InsertRootList(x);
            if (_min == null || x.Key < _min.Key)
                _min = x;
            _count++;
            return x;
        }

        /// <summary><c>dfh_replacekey</c>; Velvet aborts when the key grows, so it never does.</summary>
        public void ReplaceKey(Entry x, double key)
        {
            if (key > x.Key)
                throw new InvalidOperationException("Velvet's Fibonacci heap never increases a key.");
            if (key == x.Key)
                return;
            x.Key = key;
            Entry? y = x.Parent;
            if (y != null && x.Key <= y.Key)
            {
                Cut(x, y);
                CascadingCut(y);
            }

            if (_min == null)
                throw new InvalidOperationException("Velvet's Fibonacci heap was given a handle that is no longer in the heap (a dangling DFibHeapNode: undefined behaviour in C).");
            if (x.Key <= _min.Key)
                _min = x;
        }

        /// <summary><c>dfh_extractmin</c>: the payload of the minimum, or -1 for an empty heap.</summary>
        public int ExtractMin()
        {
            if (_min == null)
                return -1;
            return ExtractMinEntry().Data;
        }

        /// <summary><c>dfh_delete</c>.</summary>
        public void Delete(Entry x)
        {
            ReplaceKey(x, IntMin);
            ExtractMin();
        }

        private Entry ExtractMinEntry()
        {
            Entry ret = _min!;
            Entry? orig = null;
            for (Entry? x = ret.Child; x != orig && x != null;)
            {
                orig ??= x;
                Entry y = x.Right;
                x.Parent = null;
                InsertRootList(x);
                x = y;
            }

            RemoveRootList(ret);
            _count--;
            if (_count == 0)
                _min = null;
            else
            {
                _min = ret.Right;
                Consolidate();
            }

            return ret;
        }

        private void Consolidate()
        {
            var a = new Entry?[160];
            while (_root != null)
            {
                Entry w = _root;
                Entry x = w;
                RemoveRootList(w);
                int d = x.Degree;
                while (a[d] != null)
                {
                    Entry y = a[d]!;
                    if (x.Key > y.Key)
                        (x, y) = (y, x);
                    HeapLink(y, x);
                    a[d] = null;
                    d++;
                }

                a[d] = x;
            }

            _min = null;
            foreach (Entry? e in a)
            {
                if (e == null)
                    continue;
                InsertRootList(e);
                if (_min == null || e.Key < _min.Key)
                    _min = e;
            }
        }

        private static void HeapLink(Entry y, Entry x)
        {
            if (x.Child == null)
                x.Child = y;
            else
                InsertBefore(x.Child, y);
            y.Parent = x;
            x.Degree++;
            y.Mark = false;
        }

        private void Cut(Entry x, Entry y)
        {
            Remove(x);
            y.Degree--;
            InsertRootList(x);
            x.Parent = null;
            x.Mark = false;
        }

        private void CascadingCut(Entry y)
        {
            Entry? z;
            while ((z = y.Parent) != null)
            {
                if (!y.Mark)
                {
                    y.Mark = true;
                    return;
                }

                Cut(y, z);
                y = z;
            }
        }

        private void InsertRootList(Entry x)
        {
            if (_root == null)
            {
                _root = x;
                x.Left = x;
                x.Right = x;
                return;
            }

            InsertAfter(_root, x);
        }

        private void RemoveRootList(Entry x)
        {
            if (x.Left == x)
                _root = null;
            else
                _root = Remove(x);
        }

        private static void InsertAfter(Entry a, Entry b)
        {
            if (a == a.Right)
            {
                a.Right = b;
                a.Left = b;
                b.Right = a;
                b.Left = a;
            }
            else
            {
                b.Right = a.Right;
                a.Right.Left = b;
                a.Right = b;
                b.Left = a;
            }
        }

        private static void InsertBefore(Entry a, Entry b) => InsertAfter(a.Left, b);

        private static Entry? Remove(Entry x)
        {
            Entry? ret = x == x.Left ? null : x.Left;
            if (x.Parent != null && x.Parent.Child == x)
                x.Parent.Child = ret;
            x.Right.Left = x.Left;
            x.Left.Right = x.Right;
            x.Parent = null;
            x.Left = x;
            x.Right = x;
            return ret;
        }
    }
}
