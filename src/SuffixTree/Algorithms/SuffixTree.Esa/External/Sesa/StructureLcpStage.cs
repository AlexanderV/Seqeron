using System.Runtime.CompilerServices;

namespace SuffixTree.Esa.External;

/// <summary>
/// The LCP array and the PSI array against the text, in one linear pass with scratch files (work package S2.8; the distribution of PH4, ADR-004 section 4.2, used to check what PH4 builds). The Phi pass of S1 found the predecessor of every
/// position of a chunk of the text by a scan of the whole suffix array per chunk: n^2 / chunk reads. Here the suffix array is read once, in rank order, and every entry becomes a tuple <c>(position, SA[r - 1], r)</c> in the scratch file of the chunk
/// of its position (B1); the chunks are then taken in text order, each is scattered into an array of R slots (Phi and the rank of every position of the chunk: the suffix array is a permutation, so every slot is written once), and Kasai's scan runs
/// over it in text order with the carry of the previous chunk (<c>LCP[rank(p)] = lce(p, Phi(p))</c>, <c>h(p + 1) &gt;= h(p) - 1</c>); the scan emits one tuple <c>(rank(p), h(p), rank(p + 1))</c> into the scratch file of the chunk of the rank (B2).
/// The chunks of ranks are then taken in order, scattered into slots, and compared with the stored LCP entry and the stored PSI entry of the rank, which are read in rank order (B3: <c>PSI[rank(p)] = rank(p + 1)</c>). Every read of a section is
/// sequential; the only random reads are those of the text, at Phi, and they are prefetched. The scratch is one tuple per position at any time (12 bytes at 4-byte positions, 14 at 5-byte positions): a chunk of tuples is removed when it has been
/// taken.
/// </summary>
internal static class StructureLcpStage
{
    /// <summary>The symbols of a carried common prefix that are compared again (the scan in text order trusts the carry only when the first 64 symbols agree, so that a damaged Phi cannot make the carry hide a mismatch).</summary>
    internal const int VerifiedCarry = 64;

    private const int PrefetchDistance = 16;
    /// <summary>The read buffer of a chunk file: 1 MiB (never more than a chunk holds).</summary>
    internal const int ReadBufferBytes = 1 << 20;

    /// <summary>Whether a text of <paramref name="symbols"/> symbols needs the tuple of 5-byte positions.</summary>
    internal static bool UsesWideTuple(long symbols) => symbols > PassTuple4.MaxText || SesaVerifierTuning.WideTuple;

    /// <summary>Checks the LCP array and the PSI array; returns the anonymous memory that the stage held besides the bitmap.</summary>
    /// <exception cref="InvalidDataException">The LCP or the PSI array does not match the text and the suffix array, or a scratch file is damaged.</exception>
    internal static long Run<TPos>(StructureInput<TPos> input, StructurePass.ScratchDirectory scratchDirectory, IoCounters counters, ref long saScans)
        where TPos : struct, IPosReader
        => UsesWideTuple(input.N)
            ? Run<TPos, PassTuple5>(input, scratchDirectory, counters, ref saScans)
            : Run<TPos, PassTuple4>(input, scratchDirectory, counters, ref saScans);

    private static long Run<TPos, TTuple>(StructureInput<TPos> input, StructurePass.ScratchDirectory scratchDirectory, IoCounters counters, ref long saScans)
        where TPos : struct, IPosReader
        where TTuple : unmanaged, IPassTuple<TTuple>
    {
        long n = input.N;
        long chunk = Math.Max(1, Math.Min(n, SesaVerifierTuning.ChunkSymbols));
        long textChunks = (n + chunk - 1) / chunk;
        long rankChunks = (n + chunk) / chunk; // ceil((n + 1) / chunk)
        var map = new ChunkMap(n, chunk);
        int tupleBytes = Unsafe.SizeOf<TTuple>();
        // the write buffer of a chunk holds the tuning's bytes, and never more than the chunk can receive plus one tuple: a chunk whose tuples all fit never fills it, stays in memory and has no file (a text of a few thousand symbols touches no disk)
        int bufferBytes = checked((int)Math.Min(SesaVerifierTuning.TupleBufferBytes, (chunk + 1) * tupleBytes));
        bool needsFiles = Math.Min(chunk, n) >= Math.Max(1, bufferBytes / tupleBytes);
        int readEntries = checked((int)Math.Max(1, Math.Min(ReadBufferBytes / tupleBytes, chunk))); // a chunk holds at most chunk tuples: a read buffer of a text of a few thousand symbols is a few kilobytes
        if (input.HasPsi && input.Psi.Get(0) != 0) throw new InvalidDataException($"PSI[0] is {input.Psi.Get(0)}: the empty suffix has no successor and the entry must be 0: the file is damaged");

        using var arena = new BudgetedArena(new ArenaBudget(long.MaxValue));
        string files = needsFiles ? scratchDirectory.Path : string.Empty;
        using var phiSpool = new DistScratch<TTuple>(files, "phi", textChunks, counters);
        using var rankSpool = new DistScratch<TTuple>(files, "rank", rankChunks, counters);
        var phiWriter = new DistWriter<TTuple>(phiSpool, arena, 0, textChunks, bufferBytes);
        var rankWriter = new DistWriter<TTuple>(rankSpool, arena, 0, rankChunks, bufferBytes);
        var slots = new TTuple[checked((int)Math.Min(chunk, n + 1))];
        var seen = new ulong[(slots.Length + 63) >> 6];
        var read = new TTuple[readEntries];
        long buffers = ((long)slots.Length * tupleBytes) + (seen.Length * sizeof(ulong)) + ((long)read.Length * tupleBytes) + ((textChunks + rankChunks) * bufferBytes);

        SesaVerifierTuning.Trace?.Invoke("b1");
        saScans++;
        Distribute(input.Sa, n, map, chunk, phiWriter);
        phiSpool.CloseWriters(); // the last append to the files of the Phi chunks: the next step only reads them

        SesaVerifierTuning.Trace?.Invoke("b2");
        PhiPass(input, map, chunk, textChunks, phiSpool, phiWriter, rankWriter, slots, seen, read);
        rankSpool.CloseWriters(); // the last append to the files of the rank chunks: the comparison only reads them

        SesaVerifierTuning.Trace?.Invoke("b3");
        CompareRanks(input, chunk, rankChunks, rankSpool, rankWriter, slots, seen, read);
        SesaVerifierTuning.Trace?.Invoke("end");
        return buffers;
    }

    /// <summary>B1: the suffix array in rank order, one tuple <c>(position, SA[r - 1], r)</c> into the chunk of its position. The entries are positions of the text: <c>CheckSuffixArray</c> has refused every other value.</summary>
    private static void Distribute<TPos, TTuple>(TPos sa, long n, ChunkMap map, long chunk, DistWriter<TTuple> writer)
        where TPos : struct, IPosReader
        where TTuple : unmanaged, IPassTuple<TTuple>
    {
        long previous = n; // SA[0], the empty suffix
        for (long r = 1; r <= n; r++)
        {
            long p = (long)sa.Get(r);
            long c = map.ChunkOf(p);
            writer.Add(c, TTuple.Make(checked((uint)(p - (c * chunk))), (ulong)previous, (ulong)r));
            previous = p;
        }
    }

    /// <summary>B2: the chunks of the text in order; Phi and the rank of every position are scattered into the slots, Kasai's scan runs over them with the carry of the previous chunk, and the result of a position goes to the chunk of its rank.</summary>
    private static void PhiPass<TPos, TTuple>(StructureInput<TPos> input, ChunkMap map, long chunk, long textChunks, DistScratch<TTuple> spool, DistWriter<TTuple> phiWriter, DistWriter<TTuple> rankWriter, TTuple[] slots, ulong[] seen, TTuple[] read)
        where TPos : struct, IPosReader
        where TTuple : unmanaged, IPassTuple<TTuple>
    {
        long n = input.N;
        MappedTextReader text = input.Text;
        long steps = 0;
        long carry = 0;
        long previousRank = 0;
        long previousLcp = 0;
        for (long c = 0; c < textChunks; c++)
        {
            long start = c * chunk;
            int length = checked((int)Math.Min(chunk, n - start));
            Array.Clear(seen, 0, (length + 63) >> 6);
            long written = 0;
            using (DistReader<TTuple> reader = spool.OpenReader(c))
            {
                int got;
                while ((got = reader.Read(read)) > 0) written += Scatter(read.AsSpan(0, got), slots, length, seen, c);
            }
            written += Scatter(phiWriter.PendingSpan(c), slots, length, seen, c);
            if (written != length) throw new InvalidDataException($"text chunk {c} holds {written} tuples, expected {length}: the suffix array is not a permutation");
            spool.Delete(c); // the chunk is in memory now: its file is scratch no more
            for (int k = 0; k < length; k++)
            {
                if (k + PrefetchDistance < length) text.Prefetch((long)slots[k + PrefetchDistance].A);
                long p = start + k;
                long f = (long)slots[k].A;
                long r = (long)slots[k].B;
                long h;
                if (f == n)
                {
                    h = 0; // p is the smallest non-empty suffix: its predecessor is the empty suffix
                }
                else if (carry <= VerifiedCarry)
                {
                    h = text.Lce(p, f, long.MaxValue, ref steps);
                }
                else
                {
                    if (text.Lce(p, f, VerifiedCarry, ref steps) < VerifiedCarry) throw new InvalidDataException($"the suffixes at {f} and {p} (ranks {r - 1} and {r}) do not share the {VerifiedCarry} symbols that the scan in text order carries: the suffix array is damaged");
                    h = carry + text.Lce(p + carry, f + carry, long.MaxValue, ref steps);
                }
                carry = h > 0 ? h - 1 : 0;
                if (p == 0)
                {
                    if (input.HasPsi && input.PsiPrimaryRow != r) throw new InvalidDataException($"the PSI primary row is {input.PsiPrimaryRow} but the suffix 0 has rank {r}: the file is damaged");
                }
                else
                {
                    Emit(rankWriter, map, chunk, previousRank, previousLcp, r);
                }
                previousRank = r;
                previousLcp = h;
            }
        }
        Emit(rankWriter, map, chunk, previousRank, previousLcp, 0); // the successor of the last suffix is the empty suffix, rank 0
    }

    /// <summary>The result of the position whose rank is <paramref name="rank"/>: its LCP value and the rank of the next position go to the chunk of the rank.</summary>
    private static void Emit<TTuple>(DistWriter<TTuple> writer, ChunkMap map, long chunk, long rank, long lcp, long nextRank)
        where TTuple : unmanaged, IPassTuple<TTuple>
    {
        long c = map.ChunkOf(rank);
        writer.Add(c, TTuple.Make(checked((uint)(rank - (c * chunk))), (ulong)lcp, (ulong)nextRank));
    }

    /// <summary>B3: the chunks of the ranks in order, scattered into the slots (rank 0 has no tuple) and compared with the stored LCP entry and the stored PSI entry of every rank.</summary>
    private static void CompareRanks<TPos, TTuple>(StructureInput<TPos> input, long chunk, long rankChunks, DistScratch<TTuple> spool, DistWriter<TTuple> writer, TTuple[] slots, ulong[] seen, TTuple[] read)
        where TPos : struct, IPosReader
        where TTuple : unmanaged, IPassTuple<TTuple>
    {
        long n = input.N;
        CompactLcp.LongCursor cursor = input.Lcp.CreateLongCursor();
        for (long c = 0; c < rankChunks; c++)
        {
            long start = c * chunk;
            int length = checked((int)Math.Min(chunk, n + 1 - start));
            Array.Clear(seen, 0, (length + 63) >> 6);
            if (c == 0) seen[0] = 1; // the empty suffix has rank 0 and no tuple: a tuple that claims the place is a place written twice
            long expected = c == 0 ? length - 1 : length;
            long written = 0;
            using (DistReader<TTuple> reader = spool.OpenReader(c))
            {
                int got;
                while ((got = reader.Read(read)) > 0) written += Scatter(read.AsSpan(0, got), slots, length, seen, c);
            }
            written += Scatter(writer.PendingSpan(c), slots, length, seen, c);
            if (written != expected) throw new InvalidDataException($"rank chunk {c} holds {written} tuples, expected {expected}: the suffix array is not a permutation");
            spool.Delete(c);
            for (int j = c == 0 ? 1 : 0; j < length; j++)
            {
                long r = start + j;
                long stored = cursor.Get(r);
                long h = (long)slots[j].A;
                if (stored != h) throw new InvalidDataException($"LCP[{r}] is {stored}, but the suffixes at ranks {r - 1} and {r} that are adjacent in the suffix array have {h} symbols in common: the file is damaged");
                if (!input.HasPsi) continue;
                ulong psi = input.Psi.Get(r);
                if (psi != slots[j].B) throw new InvalidDataException($"PSI[{r}] is {psi}, but the suffix after the one of rank {r} has rank {slots[j].B}: the file is damaged");
            }
        }
    }

    /// <summary>Scatters tuples into the slots of the chunk <paramref name="chunk"/>; a place outside the chunk or written twice is a damaged scratch file (or a suffix array that is not a permutation). Returns the number of tuples.</summary>
    private static long Scatter<TTuple>(ReadOnlySpan<TTuple> tuples, TTuple[] slots, int length, ulong[] seen, long chunk)
        where TTuple : unmanaged, IPassTuple<TTuple>
    {
        foreach (TTuple t in tuples)
        {
            uint low = t.Low;
            if (low >= (ulong)length) throw new InvalidDataException($"a tuple belongs to the place {low} of chunk {chunk}, which has {length} places: the scratch file is damaged");
            ref ulong word = ref seen[low >> 6];
            ulong bit = StructureTuples.Bit(low);
            if ((word & bit) != 0) throw new InvalidDataException($"the place {low} of chunk {chunk} is written twice: the suffix array is not a permutation, or the scratch file is damaged");
            word |= bit;
            slots[low] = t;
        }
        return tuples.Length;
    }
}
