// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S1066, S3358, S107     // the functions keep the control flow of ensbaseadaptor.c, ensfeature.c, enssequence.c, ensexon.c, enstranscript.c and enstranslation.c

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

/// <summary>A feature (<c>AjSEnsFeature</c>): coordinates on a slice.</summary>
internal sealed class EnsFeature(EnsSlice slice, int start, int end, int strand)
{
    public EnsSlice Slice { get; set; } = slice;
    public int Start { get; set; } = start;
    public int End { get; set; } = end;
    public int Strand { get; set; } = strand;

    public EnsFeature Copy() => new(Slice, Start, End, Strand);

    public int Length => unchecked((int)Slice.Region(Start, End));

    // ensFeatureMatch
    public bool Matches(EnsFeature other) => Slice.Matches(other.Slice) && Start == other.Start && End == other.End && Strand == other.Strand;

    // ensFeatureMove
    public void Move(int start, int end, int strand)
    {
        if ((start != 0 && end != 0 && end < start) || strand is < -1 or > 1)
            return;
        (Start, End, Strand) = (start, end, strand);
    }

    /// <summary><c>ensBaseadaptorRetrieveFeature</c>: the coordinates of a row on the slice that asks, or on the whole sequence region; null when the row is not on it.</summary>
    public static EnsFeature? Retrieve(EnsDba dba, uint analysis, uint region, uint regionStart, uint regionEnd, int regionStrand, EnsAssemblyMapper? mapper, EnsSlice? slice)
    {
        // the adaptors are made in this order, each reading its tables when it is first made
        var mappers = dba.Mappers;
        var coordsystems = dba.Coordsystems;
        region = coordsystems.Internal(region);
        if (regionStart > int.MaxValue || regionEnd > int.MaxValue)
            throw new InvalidOperationException("The reference program ends here: a coordinate of a feature exceeds the largest integer.");
        int first = (int)regionStart, last = (int)regionEnd, strand = regionStrand;
        var whole = EnsSlice.Fetch(dba, region, 0, 0, 0);
        if (mapper is null && slice is not null && whole is not null && !slice.Coordsystem.Matches(whole.Coordsystem))
            mapper = mappers.Fetch(slice.Coordsystem, whole.Coordsystem);
        if (mapper is not null && whole is not null && slice is not null)
        {
            var mapped = mapper.Map(whole.Seqregion, first, last, strand, slice.Seqregion, true);
            if (mapped.Count == 0 || mapped[0].Gap)
                return null;
            (region, first, last, strand) = (mapped[0].Oid, mapped[0].Start, mapped[0].End, mapped[0].Strand);
            whole = EnsSlice.Fetch(dba, region, 0, 0, 0);
        }

        if (slice is not null)
        {
            int length = slice.Length;
            bool circular = slice.Circular;
            unchecked
            {
                if (slice.Strand >= 0)
                {
                    first = first - slice.Start + 1;
                    last = last - slice.Start + 1;
                    if ((last > slice.Start || last < 0 || (slice.Start > slice.End && last < 0)) && circular)
                    {
                        if (first > last)
                        {
                            if (last > slice.Start)
                                first -= length;
                            if (last < 0)
                                last += length;
                        }
                        else if (slice.Start > slice.End && last < 0)
                        {
                            first += length;
                            last += length;
                        }
                    }
                }
                else
                {
                    if (first > last && circular)
                    {
                        if (slice.Start > slice.End)
                        {
                            int held = first;
                            first = slice.End - last + 1;
                            last = slice.End + length - held + 1;
                        }
                        else if (last > slice.Start)
                        {
                            first = slice.End - last + 1;
                            last = last - length - first + 1;
                        }
                        else
                        {
                            int held = first;
                            first = slice.End - last - length + 1;
                            last = last - held + 1;
                        }
                    }
                    else
                    {
                        last = slice.End - first + 1;
                        first = slice.End - last + 1;
                    }

                    strand *= -1;
                }
            }

            if (last < 1 || first > length || region != slice.SeqregionId)
                return null;
            whole = slice;
        }

        dba.Analysis(analysis);
        if (whole is null || (first != 0 && last != 0 && first > unchecked(last + 1)) || strand is < -1 or > 1)
            return null;
        return new EnsFeature(whole, first, last, strand);
    }

    /// <summary><c>ensFeatureTransfer</c> to a slice of the same coordinate system; null for another sequence region.</summary>
    public EnsFeature? Transfer(EnsSlice slice)
    {
        if (!Slice.Coordsystem.Matches(slice.Coordsystem))
            throw new NotSupportedException("The transfer of a feature to a slice of another coordinate system is not reached by the sequence access of this port.");
        var feature = Copy();
        if (!feature.Slice.Seqregion.Matches(slice.Seqregion))
            return null;
        unchecked
        {
            int low = feature.Start, high = feature.End;
            if (feature.Slice.Strand >= 0)
            {
                low = low + feature.Slice.Start - 1;
                high = high + feature.Slice.Start - 1;
            }
            else
            {
                (low, high) = (feature.Slice.End - high + 1, feature.Slice.End - low + 1);
                feature.Strand *= -1;
            }

            if (slice.Strand >= 0)
            {
                feature.Start = low - slice.Start + 1;
                feature.End = high - slice.Start + 1;
            }
            else
            {
                feature.Start = slice.End - high + 1;
                feature.End = slice.End - low + 1;
                feature.Strand *= -1;
            }
        }

        feature.Slice = slice;
        return feature;
    }
}

/// <summary>A part of a slice and the slice it is a part of (<c>AjSEnsProjectionsegment</c>).</summary>
internal readonly record struct EnsSegment(int SourceStart, int SourceEnd, EnsSlice? Slice)
{
    public EnsSlice Target => Slice ?? throw new InvalidOperationException("The reference program dies by a fault here: a part of a slice has no sequence region.");
}

/// <summary>The projections of <c>ensslice.c</c>.</summary>
internal static class EnsProjection
{
    /// <summary><c>ensSliceadaptorRetrieveNormalisedprojection</c>: the slice with the parts its assembly exceptions take from other regions.</summary>
    public static List<EnsSegment> Normalised(EnsSlice slice)
    {
        var dba = slice.Dba;
        var exceptions = dba.Exceptions.Of(slice.SeqregionId);
        var pars = new List<EnsAssemblyException>();
        var haps = new List<EnsAssemblyException>();
        foreach (var e in exceptions)
        {
            if (!e.PseudoAutosomal)
                haps.Add(e);
            else if ((int)e.ReferenceStart <= slice.End && e.ReferenceEnd >= slice.Start)
                pars.Add(e);
        }

        if (haps.Count == 0 && pars.Count == 0)
            return [new EnsSegment(1, slice.Length, slice)];
        var parts = new List<EnsAssemblyException>();
        if (haps.Count > 0)
        {
            haps = [.. haps.OrderBy(e => e.ReferenceEnd)];
            var first = haps[0];
            var reference = EnsSlice.Fetch(dba, first.ReferenceRegion, 0, 0, 0);
            var other = EnsSlice.Fetch(dba, first.ExceptionRegion, 0, 0, 0);
            unchecked
            {
                uint otherStart = 1, referenceStart = 1;
                uint otherLength = (uint)(other?.Length ?? 0), referenceLength = (uint)(reference?.Length ?? 0);
                uint referenceEnd, otherEnd;
                foreach (var e in haps)
                {
                    // "excend" and "excstart" of the function count on the reference region, "refstart" and "refend" on the other
                    referenceEnd = e.ReferenceStart - 1;
                    otherEnd = e.ExceptionStart - 1;
                    if (referenceEnd > 0 && referenceStart < referenceLength)
                        parts.Add(new EnsAssemblyException(e.ReferenceRegion, referenceStart, referenceEnd, false, e.ExceptionRegion, otherStart, otherEnd));
                    otherStart = otherEnd + (e.ExceptionEnd - e.ExceptionStart + 1) + 1;
                    referenceStart = referenceEnd + (e.ReferenceEnd - e.ReferenceStart + 1) + 1;
                }

                referenceEnd = referenceLength;
                otherEnd = otherLength;
                int difference = (int)((referenceEnd - referenceStart) - (otherEnd - otherStart));
                if (difference > 0)
                    otherEnd += (uint)difference;
                else if (difference < 0)
                    referenceEnd -= (uint)difference;
                parts.Add(new EnsAssemblyException(slice.SeqregionId, referenceStart, referenceEnd, false, first.ExceptionRegion, otherStart, otherEnd));
            }
        }

        parts.AddRange(pars);
        var mapper = new EnsMapper(slice.Coordsystem, slice.Coordsystem);
        foreach (var p in parts)
            mapper.Add(p.ReferenceRegion, unchecked((int)p.ReferenceStart), unchecked((int)p.ReferenceEnd), 1, p.ExceptionRegion, unchecked((int)p.ExceptionStart), unchecked((int)p.ExceptionEnd));
        var segments = new List<EnsSegment>();
        int at = 1;
        foreach (var result in mapper.Map(slice.SeqregionId, slice.Start, slice.End, slice.Strand, true))
        {
            var target = result.Gap
                ? EnsSlice.New(dba, slice.Seqregion, result.Start, result.End, slice.Strand)
                : EnsSlice.Fetch(dba, result.Oid, result.Start, result.End, result.Strand);
            segments.Add(new EnsSegment(at, unchecked(at + result.Length - 1), target));
            at = unchecked(at + result.Length);
        }

        return segments;
    }

    /// <summary><c>ensSliceProject</c>: the parts of a slice on the regions of another coordinate system.</summary>
    public static List<EnsSegment> Project(EnsSlice slice, string name, string version)
    {
        var segments = new List<EnsSegment>();
        bool circular = slice.Circular;
        if (slice.Dba.Coordsystems.ByName(name, version) is not { } target)
            return segments;
        if (circular && slice.Start > slice.End)
        {
            if (EnsSlice.New(slice.Dba, slice.Seqregion, slice.Start, slice.SeqregionLength, slice.Strand) is { } head)
                Project(head, target, segments);
            if (EnsSlice.New(slice.Dba, slice.Seqregion, 1, slice.End, slice.Strand) is { } tail)
                Project(tail, target, segments);
        }
        else
        {
            Project(slice, target, segments);
        }

        return segments;
    }

    // sliceProject
    private static void Project(EnsSlice slice, EnsCoordsystem target, List<EnsSegment> segments)
    {
        if (slice.Coordsystem.Matches(target))
        {
            segments.Add(Constrain(slice));
            return;
        }

        var mappers = slice.Dba.Mappers;
        int at = 1;
        foreach (var segment in Normalised(slice))
        {
            var normal = segment.Target;
            var coordsystem = normal.Coordsystem;
            var mapper = mappers.Fetch(coordsystem, target);
            var results = mapper?.MapSlice(normal, false) ?? [EnsMapResult.Missing(normal.Start, normal.End)];
            foreach (var result in results)
            {
                int length = result.Start > result.End ? unchecked(normal.SeqregionLength + result.Start + result.End + 1) : unchecked(result.End - result.Start + 1);
                if (!result.Gap)
                {
                    if (result.Coordsystem!.Matches(coordsystem))
                    {
                        segments.Add(Constrain(slice));
                        return;
                    }

                    var found = EnsSlice.Fetch(slice.Dba, result.Oid, result.Start, result.End, result.Strand)
                        ?? throw new InvalidOperationException("The reference program dies by a fault here: a mapping names a sequence region that is not there.");
                    int end = unchecked(at + length - 1);
                    if (found.Circular && end > found.SeqregionLength)
                        end -= found.SeqregionLength;
                    segments.Add(new EnsSegment(at, end, found));
                }

                at = unchecked(at + length);
            }
        }
    }

    // sliceConstrain: the part of a slice that lies on its region
    private static EnsSegment Constrain(EnsSlice slice)
    {
        if (slice.Start > slice.SeqregionLength || slice.End < 1)
            return new EnsSegment(0, 0, null);
        int five = slice.Start < 1 ? slice.Start - 1 : 0;
        int three = slice.End > slice.SeqregionLength ? slice.SeqregionLength - slice.End : 0;
        var (before, after) = slice.Strand >= 0 ? (five, three) : (three, five);
        var constrained = five == 0 && three == 0 ? slice : slice.Expanded(before, after);
        return new EnsSegment(1 - five, unchecked(slice.Length + three), constrained);
    }
}

/// <summary>A sequence edit of an attribute <c>"start end sequence"</c> (<c>AjSEnsSequenceedit</c>).</summary>
internal sealed record EnsSequenceEdit(int Start, int End, string Sequence)
{
    private static readonly Regex Scan = new(@"^\s*([+-]?[0-9]+)(?:\s*([+-]?[0-9]+)(?:\s*(\S+))?)?", RegexOptions.CultureInvariant);

    /// <summary><c>ensSequenceeditNewAttribute</c>: null when the value gives no edit.</summary>
    public static EnsSequenceEdit? New(EnsAttribute attribute)
    {
        var m = Scan.Match(attribute.Value);
        int start = m.Groups[1].Success && CStr.ToInt(m.Groups[1].Value, out int s) ? s : 0;
        int end = m.Groups[2].Success && CStr.ToInt(m.Groups[2].Value, out int e) ? e : 0;
        return start > unchecked(end + 1) || start < 1 || end < 0 ? null : new EnsSequenceEdit(start, end, m.Groups[3].Value);
    }

    public int Difference => Sequence.Length - (End - Start + 1);

    /// <summary>The edits of the codes, those that start last first.</summary>
    public static List<EnsSequenceEdit> Of(IEnumerable<EnsAttribute> attributes, params string[] codes)
    {
        var all = attributes.ToList();
        return [.. codes.SelectMany(code => all.Where(a => a.Is(code))).Select(New).OfType<EnsSequenceEdit>().OrderByDescending(e => e.Start)];
    }

    /// <summary><c>ensSequenceeditApplyString</c>.</summary>
    public string Apply(int offset, string sequence)
    {
        // the coordinates of an edit are unsigned: the differences wrap, so that an edit that starts in front of the region is not applied
        long first = unchecked((uint)(Start - offset)), last = unchecked((uint)(End - offset));
        if (last < 1 || first > sequence.Length)
            return sequence;
        string cut = EnsText.CutRange(sequence, first - 1, last - 1);
        long at = first - 1 < 0 ? cut.Length + 1 + first - 1 : first - 1;
        return cut.Insert((int)Math.Clamp(at, 0, cut.Length), Sequence);
    }
}

/// <summary>The sequences of slices (<c>enssequence.c</c> and <c>ensSliceFetchSequenceSubStr</c>).</summary>
internal static class EnsSliceSequence
{
    /// <summary><c>ensSliceFetchSequenceSubStr</c>: null when the region gives none (the string of the caller stays as it was).</summary>
    public static string? Region(EnsSlice slice, int start, int end, int strand)
    {
        if (start == unchecked(end + 1))
            return null;
        bool circular = slice.Circular;
        if (!circular && start > unchecked(end + 1))
            return null;
        if (strand == 0)
            strand = 1;
        uint length = circular && start > end
            ? unchecked((uint)(slice.SeqregionLength - start + end + 1))
            : unchecked((uint)(end - start + 1));
        var sequence = new StringBuilder();
        if (circular && start > end)
        {
            sequence.Append(Sub(slice, start, slice.SeqregionLength, strand) ?? "");
            sequence.Append(Sub(slice, 1, end, strand) ?? "");
        }
        else
        {
            sequence.Append(Sub(slice, start, end, strand) ?? "");
        }

        if (unchecked((uint)sequence.Length) != length)
            slice.Dba.Warn($"ensSliceFetchSequenceSubStr got sequence of length {sequence.Length} for region of length {length}.\n");
        return sequence.ToString();
    }

    private static void Pad(StringBuilder b, uint count)
    {
        if (count > int.MaxValue / 4)
            throw new InvalidOperationException("The reference program dies here: a part of a sequence would be padded with more bases than a sequence holds.");
        b.Append('N', (int)count);
    }

    // ensSequenceadaptorFetchSliceSubStr: null when the region is refused
    private static string? Sub(EnsSlice slice, int start, int end, int strand)
    {
        if (slice.Circular)
        {
            if (start > end)
                return Circular(slice, start, end, strand);
            if (start < 0)
                start += slice.SeqregionLength;
            if (end < 0)
                end += slice.SeqregionLength;
            if (slice.Start > slice.End)
                return Circular(slice, slice.Start, slice.End, strand);
        }

        if (start > end)
            return null;
        if (strand == 0)
            strand = 1;
        int five = unchecked(1 - start), three = unchecked(end - slice.Length);
        var expanded = five != 0 || three != 0 ? slice.Expanded(five, three) : slice;
        return Assemble(slice, expanded, strand, "ensSequenceadaptorFetchSliceSubStr", 1277);
    }

    // sequenceadaptorFetchCircularsliceSubStr
    private static string Circular(EnsSlice slice, int start, int end, int strand)
    {
        bool circular = slice.Circular;
        if (start > end && circular)
        {
            int middle = slice.SeqregionLength - slice.Start + 1;
            _ = Circular(slice, 1, middle, 1);
            string second = Circular(slice, middle + 1, slice.Length, 1);
            // the second part is written over the first and the other string stays empty
            return slice.Strand >= 0 ? second : EmbossNuc.ReverseComplement(second);
        }

        int five = unchecked(1 - start), three = unchecked(end - slice.Length);
        var (before, after) = slice.Strand >= 0 ? (five, three) : (three, five);
        var expanded = five != 0 || three != 0 ? slice.Expanded(before, after) : null;
        return Assemble(slice, expanded, strand, "sequenceadaptorFetchCircularsliceSubStr", 1674);
    }

    private static string Assemble(EnsSlice slice, EnsSlice? expanded, int strand, string function, int line)
    {
        var segments = expanded is null ? [] : EnsProjection.Normalised(expanded);
        if (segments.Count == 0 || expanded is null)
            throw new EmbossFatalException(string.Create(CultureInfo.InvariantCulture, $"\n   EMBOSS An error in enssequence.c at line {line}:\n{function} could not retrieve normalised Slices. Database contains incorrect information in the 'assembly_exception' table.\n"));
        var sequence = new StringBuilder();
        string held = "";
        if (segments.Count != 1 || !segments[0].Target.Matches(slice))
        {
            foreach (var segment in segments)
            {
                held = Sub(segment.Target, 1, segment.Target.Length, 1) ?? held;
                sequence.Append(held);
            }

            return strand < 0 ? EmbossNuc.ReverseComplement(sequence.ToString()) : sequence.ToString();
        }

        var seqlevel = slice.Dba.Coordsystems.Seqlevel;
        var parts = seqlevel is null ? [] : EnsProjection.Project(slice, seqlevel.Name, seqlevel.Version);
        uint total = 0;
        foreach (var part in parts)
        {
            var target = part.Target;
            uint padding = unchecked((uint)part.SourceStart - total - 1);
            if (padding != 0)
                Pad(sequence, padding);
            string bases = slice.Dba.SeqregionSubstring(target.SeqregionId, unchecked((uint)target.Start), unchecked((uint)target.Length));
            sequence.Append(target.Strand < 0 ? EmbossNuc.ReverseComplement(bases) : bases);
            total = unchecked((uint)part.SourceEnd);
        }

        uint rest = unchecked((uint)slice.Length - total);
        if (rest != 0)
            Pad(sequence, rest);
        rest = unchecked((uint)slice.Length - (uint)sequence.Length);
        if (rest != 0)
            Pad(sequence, rest);
        string result = sequence.ToString();
        foreach (var edit in EnsSequenceEdit.Of(slice.Seqregion.Attributes("_rna_edit"), "_rna_edit"))
            result = edit.Apply(expanded.Start - 1, result);
        return strand < 0 ? EmbossNuc.ReverseComplement(result) : result;
    }
}

/// <summary>A row of the table <c>exon</c> (<c>AjSEnsExon</c>).</summary>
internal sealed class EnsExon
{
    public EnsDba Dba { get; init; } = null!;
    public uint Id { get; init; }
    public EnsFeature Feature { get; set; } = null!;
    public int Phase { get; init; }
    public int EndPhase { get; init; }
    public bool Current { get; init; }
    public bool Constitutive { get; init; }
    public string StableId { get; init; } = "";
    public uint Version { get; init; }
    public string Created { get; init; } = "";
    public string Modified { get; init; } = "";
    private string? _sequence;

    private const string Columns = "exon.exon_id, exon.seq_region_id, exon.seq_region_start, exon.seq_region_end, exon.seq_region_strand, exon.phase, exon.end_phase, exon.is_current, exon.is_constitutive, exon.stable_id, exon.version, exon.created_date, exon.modified_date";

    public static readonly EnsQuery Query = new(Columns, "(exon)");

    public static readonly EnsQuery OfTranscript = new(Columns, "(exon, exon_transcript)", "exon.exon_id = exon_transcript.exon_id", "ORDER BY exon_transcript.transcript_id, exon_transcript.rank");

    public string DisplayId => StableId.Length > 0 ? StableId : Id.ToString(CultureInfo.InvariantCulture);

    public bool Matches(EnsExon? other) =>
        other is not null && (ReferenceEquals(this, other)
            || (Id == other.Id && ReferenceEquals(Dba, other.Dba) && Feature.Matches(other.Feature) && Phase == other.Phase && EndPhase == other.EndPhase && Current == other.Current
                && Constitutive == other.Constitutive && StableId == other.StableId && Version == other.Version && Created == other.Created && Modified == other.Modified));

    /// <summary><c>exonadaptorFetchAllbyStatement</c>: a row off the slice gives nothing, a row with a phase that is none gives an empty element.</summary>
    public static List<EnsExon?> Fetch(EnsDba dba, string statement, EnsAssemblyMapper? mapper, EnsSlice? slice)
    {
        var exons = new List<EnsExon?>();
        foreach (var row in dba.Rows(statement))
        {
            var feature = EnsFeature.Retrieve(dba, 0, EnsColumn.Uint(row, 1), EnsColumn.Uint(row, 2), EnsColumn.Uint(row, 3), EnsColumn.Int(row, 4), mapper, slice);
            if (feature is null)
                continue;
            int phase = EnsColumn.Int(row, 5), endPhase = EnsColumn.Int(row, 6);
            exons.Add(phase is < -1 or > 2 || endPhase is < -1 or > 2 ? null : new EnsExon
            {
                Dba = dba,
                Id = EnsColumn.Uint(row, 0),
                Feature = feature,
                Phase = phase,
                EndPhase = endPhase,
                Current = EnsColumn.Bool(row, 7),
                Constitutive = EnsColumn.Bool(row, 8),
                StableId = EnsColumn.Str(row, 9),
                Version = EnsColumn.Uint(row, 10),
                Created = EnsColumn.Str(row, 11),
                Modified = EnsColumn.Str(row, 12),
            });
        }

        return exons;
    }

    public static EnsExon? ByStableId(EnsDba dba, string stableId)
    {
        string escaped = dba.Escape(stableId);
        var found = Fetch(dba, Query.For(dba, "exon").Statement($"exon.stable_id = '{escaped}' AND exon.is_current = 1"), null, null);
        return found.Count > 0 ? found[0] : null;
    }

    /// <summary><c>ensExonFetchSequenceSliceStr</c>.</summary>
    public string Sequence()
    {
        if (!string.IsNullOrEmpty(_sequence))
            return _sequence;
        var slice = Feature.Slice;
        var f = Feature;
        if (slice.Circular && (slice.Start > slice.End || f.Start < 0 || f.Start > f.End))
        {
            int middle = slice.Start > slice.End ? slice.SeqregionLength - slice.Start + 1 : slice.SeqregionLength;
            string first = EnsSliceSequence.Region(slice, f.Start, middle, f.Strand) ?? "";
            string second = EnsSliceSequence.Region(slice, slice.Start > slice.End ? middle + 1 : 1, f.End, f.Strand) ?? "";
            _sequence += f.Strand >= 0 ? first + second : second + first;
        }
        else
        {
            _sequence = EnsSliceSequence.Region(slice, f.Start, f.End, f.Strand) ?? _sequence;
        }

        return _sequence ?? "";
    }
}

/// <summary>The exon adaptor of a database as a feature adaptor (<c>ensfeature.c</c>): the exons of a transcript that lie on a slice.</summary>
internal static class EnsExonFeatures
{
    private const string Table = "exon";

    // ensExonadaptorFetchAllbyTranscript
    public static List<EnsExon?> OfTranscript(EnsTranscript transcript)
    {
        var tslice = transcript.Feature.Slice;
        var eslice = tslice.Circular
            ? tslice
            : FetchByFeature(tslice, transcript.Feature);
        var exons = eslice is null ? [] : AllBySlice(transcript.Dba, eslice, string.Create(CultureInfo.InvariantCulture, $"exon_transcript.transcript_id = {transcript.Id}"));
        if (eslice is null || !eslice.Matches(tslice))
        {
            foreach (var exon in exons)
            {
                if (exon is null)
                    throw Fault();
                if (exon.Feature.Transfer(tslice) is { } moved)
                    exon.Feature = moved;
            }
        }

        return exons;
    }

    private static InvalidOperationException Fault() => new("The reference program dies by a fault here: an exon row has a phase that is none.");

    // ensSliceadaptorFetchByFeature without a flank
    private static EnsSlice? FetchByFeature(EnsSlice slice, EnsFeature feature)
    {
        var (start, end) = slice.Strand >= 0
            ? (slice.Start + feature.Start - 1, slice.Start + feature.End - 1)
            : (slice.End - feature.End + 1, slice.End - feature.Start + 1);
        return EnsSlice.Fetch(slice.Dba, slice.SeqregionId, start, end, 1);
    }

    // ensFeatureadaptorFetchAllbySlice
    private static List<EnsExon?> AllBySlice(EnsDba dba, EnsSlice slice, string constraint)
    {
        var segments = EnsProjection.Normalised(slice);
        if (segments.Count == 0)
            throw new EmbossFatalException("\n   EMBOSS An error in ensfeature.c at line 3562:\nensFeatureadaptorFetchAllbySlice could not get normalised Slices. The Ensembl Core database seems to contain incorrect information in the 'assembly_exception' table.\n");
        uint region = slice.SeqregionId;
        segments.RemoveAll(s => s.Target.SeqregionId == region);
        segments.Add(new EnsSegment(1, slice.Length, slice));
        var whole = EnsSlice.Fetch(dba, region, 0, 0, slice.Strand)
            ?? throw new InvalidOperationException("The reference program dies by a fault here: the sequence region of a slice is not there.");
        var references = EnsProjection.Normalised(whole);
        if (references.Count > 0)
            references.RemoveAt(0);
        var objects = new List<EnsExon?>();
        foreach (var segment in segments)
        {
            var target = segment.Target;
            SliceFetch(dba, target, constraint, objects);
            if (slice.Matches(target))
                continue;
            objects.RemoveAll(o =>
            {
                var feature = (o ?? throw Fault()).Feature;
                feature.Start += segment.SourceStart - 1;
                feature.End += segment.SourceStart - 1;
                bool crosses = references.Any(r => r.SourceStart - slice.Start + 1 is var boundary && feature.Start < boundary && feature.End >= boundary);
                if (!crosses)
                    feature.Slice = slice;
                return crosses;
            });
        }

        return objects;
    }

    // featureadaptorSliceFetch
    private static void SliceFetch(EnsDba dba, EnsSlice slice, string constraint, List<EnsExon?> objects)
    {
        bool circular = slice.Circular;
        bool toplevel = slice.Seqregion.Attributes("toplevel").Any(a => a.Code == "toplevel");
        var mappers = dba.Mappers;
        var coordsystems = dba.Coordsystems;
        var meta = dba.Meta;
        var metacoordinates = dba.Metacoordinates;
        bool level = meta.Values(Table + "build.level").Any();
        var css = level && toplevel ? [slice.Coordsystem] : metacoordinates.Coordsystems(Table);
        foreach (var cs in css)
        {
            string and = constraint.Length > 0 ? constraint + " AND " : "";
            if (cs.Matches(slice.Coordsystem))
            {
                if (dba.ExonLength == 0)
                    dba.ExonLength = metacoordinates.MaximumLength(cs, Table);
                int maximum = dba.ExonLength;
                var regions = new List<uint> { slice.SeqregionId };
                var seen = new HashSet<uint> { slice.SeqregionId };
                for (uint id = slice.SeqregionId; ;)
                {
                    uint external = coordsystems.External(id);
                    if (external == id)
                        break;
                    if (!seen.Add(external))
                        throw new InvalidOperationException("The reference program does not end: the sequence region mapping of the database runs in a circle.");
                    regions.Add(external);
                    id = external;
                }

                var where = new StringBuilder(and).Append(CultureInfo.InvariantCulture, $"exon.seq_region_id IN ({string.Join(", ", regions.Select(r => r.ToString(CultureInfo.InvariantCulture)))}) AND ");
                if (!circular)
                {
                    where.Append(CultureInfo.InvariantCulture, $"exon.seq_region_start <= {slice.End} AND exon.seq_region_end >= {slice.Start}");
                    if (maximum != 0)
                        where.Append(CultureInfo.InvariantCulture, $" AND exon.seq_region_start >= {unchecked(slice.Start - maximum)}");
                }
                else if (slice.Start > slice.End)
                {
                    where.Append(CultureInfo.InvariantCulture, $"(exon.seq_region_start >= {slice.Start} OR exon.seq_region_start <= {slice.End} OR exon.seq_region_end >= {slice.Start} OR exon.seq_region_end <= {slice.End} OR exon.seq_region_start > exon.seq_region_end)");
                }
                else
                {
                    where.Append(CultureInfo.InvariantCulture, $"((exon.seq_region_start <= {slice.End} AND exon.seq_region_end >= {slice.Start}) OR (exon.seq_region_start > exon.seq_region_end AND (exon.seq_region_start <= {slice.End} OR exon.seq_region_end >= {slice.Start})))");
                }

                var found = EnsExon.Fetch(dba, EnsExon.OfTranscript.For(dba, Table).Statement(where.ToString()), null, slice);
                Remap(found, null, slice);
                objects.InsertRange(0, found);          // ajListPushlist: in front of the features fetched before
            }
            else
            {
                if (mappers.Fetch(cs, slice.Coordsystem) is not { } mapper)
                    continue;
                var results = mapper.MapSlice(slice, false).Where(r => !r.Gap).ToList();
                if (results.Count == 0)
                    continue;
                if (results.Count > 3)
                {
                    string where = $"{and}exon.seq_region_id IN ({string.Join(", ", results.Select(r => r.Oid.ToString(CultureInfo.InvariantCulture)))})";
                    var found = EnsExon.Fetch(dba, EnsExon.OfTranscript.For(dba, Table).Statement(where), mapper, slice);
                    Remap(found, mapper, slice);
                    objects.InsertRange(0, found);
                }
                else
                {
                    if (dba.ExonLength == 0)
                        dba.ExonLength = metacoordinates.MaximumLength(cs, Table);
                    int maximum = dba.ExonLength;
                    foreach (var result in results)
                    {
                        string where = string.Create(CultureInfo.InvariantCulture, $"{and}exon.seq_region_id = {result.Oid} AND exon.seq_region_start <= {result.Start} AND exon.seq_region_end >= {result.End}");
                        if (maximum != 0)
                            where += string.Create(CultureInfo.InvariantCulture, $" AND exon.seq_region_start >= {unchecked(result.Start - maximum)}");
                        var found = EnsExon.Fetch(dba, EnsExon.OfTranscript.For(dba, Table).Statement(where), mapper, slice);
                        Remap(found, mapper, slice);
                        objects.InsertRange(0, found);
                    }
                }
            }
        }
    }

    // featureadaptorRemap: features whose slice is not the one that asks are moved onto it
    private static void Remap(List<EnsExon?> objects, EnsAssemblyMapper? mapper, EnsSlice slice)
    {
        if (objects.Count == 0 || (objects[0] is { } head && head.Feature.Slice.Matches(slice)))
            return;
        objects.RemoveAll(o =>
        {
            var feature = (o ?? throw Fault()).Feature;
            uint region;
            int start, end, strand;
            if (slice.Coordsystem.Matches(feature.Slice.Coordsystem))
            {
                (region, start, end, strand) = (feature.Slice.SeqregionId, feature.Start, feature.End, feature.Strand);
            }
            else
            {
                var results = mapper?.Map(feature.Slice.Seqregion, feature.Start, feature.End, feature.Strand, null, true)
                    ?? throw new InvalidOperationException("The reference program ends here: a feature of another coordinate system has no mapper.");
                if (results.Count == 0)
                    return true;
                (region, start, end, strand) = (results[0].Oid, results[0].Start, results[0].End, results[0].Strand);
            }

            if (region != slice.SeqregionId || start > slice.End || end < slice.Start)
                return true;
            if (slice.Strand > 0)
                feature.Move(start - slice.Start + 1, end - slice.Start + 1, strand);
            else
                feature.Move(slice.End - end + 1, slice.End - start + 1, -strand);
            feature.Slice = slice;
            return false;
        });
    }
}

/// <summary>A row of the table <c>transcript</c> (<c>AjSEnsTranscript</c>).</summary>
internal sealed class EnsTranscript
{
    private static readonly string[] States = ["KNOWN", "NOVEL", "PUTATIVE", "PREDICTED", "KNOWN_BY_PROJECTION", "UNKNOWN", "ANNOTATED"];

    private static readonly EnsQuery Query = new(
        "transcript.transcript_id, transcript.seq_region_id, transcript.seq_region_start, transcript.seq_region_end, transcript.seq_region_strand, transcript.analysis_id, transcript.display_xref_id, transcript.description, transcript.biotype, transcript.status, transcript.is_current, transcript.gene_id, transcript.stable_id, transcript.version, transcript.created_date, transcript.modified_date, xref.external_db_id, xref.dbprimary_acc, xref.display_label, xref.version, xref.description, xref.info_type, xref.info_text",
        "(((transcript) LEFT JOIN xref ON xref.xref_id = transcript.display_xref_id) LEFT JOIN external_db ON external_db.external_db_id = xref.external_db_id) ");

    private List<EnsExon?>? _exons;
    private List<EnsAttribute>? _attributes;

    public EnsDba Dba { get; private init; } = null!;
    public uint Id { get; private init; }
    public EnsFeature Feature { get; private init; } = null!;
    public string StableId { get; private init; } = "";

    public string DisplayId => StableId.Length > 0 ? StableId : Id.ToString(CultureInfo.InvariantCulture);

    private static List<EnsTranscript> Fetch(EnsDba dba, string statement)
    {
        var transcripts = new List<EnsTranscript>();
        foreach (var row in dba.Rows(statement))
        {
            var feature = EnsFeature.Retrieve(dba, EnsColumn.Uint(row, 5), EnsColumn.Uint(row, 1), EnsColumn.Uint(row, 2), EnsColumn.Uint(row, 3), EnsColumn.Int(row, 4), null, null);
            if (feature is null)
                continue;
            if (EnsColumn.Uint(row, 6) != 0)
                dba.ExternalDatabase(EnsColumn.Uint(row, 16));
            string status = EnsColumn.Str(row, 9);
            if (!States.Contains(status, StringComparer.Ordinal))
                throw new EmbossFatalException($"\n   EMBOSS An error in enstranscript.c at line 7953:\ntranscriptadaptorFetchAllbyStatement encountered unexpected string '{status}' in the 'transcript.status' field.\n");
            transcripts.Add(new EnsTranscript { Dba = dba, Id = EnsColumn.Uint(row, 0), Feature = feature, StableId = EnsColumn.Str(row, 12) });
        }

        return transcripts;
    }

    public static EnsTranscript? ByStableId(EnsDba dba, string stableId)
    {
        string escaped = dba.Escape(stableId);
        return Fetch(dba, Query.For(dba, "transcript").Statement($"transcript.stable_id = '{escaped}' AND transcript.is_current = 1")).FirstOrDefault();
    }

    public static EnsTranscript? ById(EnsDba dba, uint identifier) =>
        identifier == 0 ? null : EnsDba.Single(Fetch(dba, Query.For(dba, "transcript").Statement(EnsDba.IdentifierConstraint("transcript", identifier))), "transcript", identifier);

    public List<EnsExon?> Exons => _exons ??= EnsExonFeatures.OfTranscript(this);

    private List<EnsSequenceEdit> Edits() => EnsSequenceEdit.Of(_attributes ??= Dba.Attributes("transcript_attrib", "transcript_id", Id), "_rna_edit");

    /// <summary><c>ensTranscriptFetchSequenceTranscriptStr</c>: the exons one after the other, edited.</summary>
    public string Sequence()
    {
        var b = new StringBuilder();
        string held = "";
        foreach (var exon in Exons)
        {
            held = exon?.Sequence() ?? held;
            if (held.Length > 0)
            {
                b.Append(held);
            }
            else if (exon is not null)
            {
                int length = exon.Feature.Length;
                if (length < 0 || length > int.MaxValue / 4)
                    throw new InvalidOperationException("The reference program dies here: an exon without sequence has no length.");
                b.Append('N', length);
            }
        }

        string sequence = b.ToString();
        foreach (var edit in Edits())
            sequence = edit.Apply(0, sequence);
        return sequence;
    }

    // ensTranscriptCalculateTranscriptCodingStart / End: the position in the edited transcript of a position of an exon
    private uint CodingPosition(EnsExon? boundary, uint offset, bool end)
    {
        uint position = 0;
        foreach (var exon in Exons)
        {
            if (exon is not null && exon.Matches(boundary))
            {
                position += offset;
                break;
            }

            position += unchecked((uint)(exon?.Feature.Length ?? 0));
        }

        foreach (var edit in Edits())
        {
            if (unchecked((uint)edit.Start) < position + (end ? 1u : 0u) || (end && unchecked((uint)edit.Start) == position + 1))
                position = unchecked(position + (uint)edit.Difference);
        }

        return position;
    }

    /// <summary><c>ensTranscriptFetchSequenceTranslationStr</c>: the protein of the coding part.</summary>
    public string Protein(EnsTranslation translation)
    {
        string coding = Coding(translation);
        if (coding.Length < 1)
            return "";
        uint table = 0;
        foreach (var attribute in Feature.Slice.Seqregion.Attributes("codon_table"))
        {
            if (attribute.Value.Length == 0)
                continue;
            if (CStr.ToUint(attribute.Value, out uint value))
                table = value;
            else
                Dba.Warn($"ensSliceGetTranslation Could not parse Ensembl Attribute value '{attribute.Value}' into an unsigned integer value.");
        }

        var peptide = new StringBuilder();
        EmbossTrn.New(unchecked((int)table)).SeqC(coding, 0, coding.Length, peptide);
        if (peptide.Length > 0 && peptide[^1] == '*')
            peptide.Length--;
        string protein = peptide.ToString();
        foreach (var edit in translation.Edits())
            protein = edit.Apply(0, protein);
        return protein;
    }

    // ensTranscriptFetchSequenceCodingStr
    private string Coding(EnsTranslation translation)
    {
        uint start = CodingPosition(translation.StartExon, translation.Start, false);
        if (start == 0)
            return "";
        uint end = CodingPosition(translation.EndExon, translation.End, true);
        if (end == 0)
            return "";
        var b = new StringBuilder();
        int phase = translation.StartExon?.Phase ?? 0;
        if (phase > 0)
            b.Append('N', phase);
        EnsText.AppendSub(b, Sequence(), unchecked((int)(start - 1)), unchecked((int)(end - 1)));
        return b.ToString();
    }
}

/// <summary>A row of the table <c>translation</c> (<c>AjSEnsTranslation</c>).</summary>
internal sealed class EnsTranslation
{
    private static readonly EnsQuery Query = new(
        "translation.translation_id, translation.transcript_id, translation.seq_start, translation.start_exon_id, translation.seq_end, translation.end_exon_id, translation.stable_id, translation.version, translation.created_date, translation.modified_date",
        "(translation)");

    public EnsDba Dba { get; private init; } = null!;
    public uint Id { get; private init; }
    public EnsExon? StartExon { get; private init; }
    public EnsExon? EndExon { get; private init; }
    public uint Start { get; private init; }
    public uint End { get; private init; }
    public string StableId { get; private init; } = "";

    public string DisplayId => StableId.Length > 0 ? StableId : Id.ToString(CultureInfo.InvariantCulture);

    public List<EnsSequenceEdit> Edits() => EnsSequenceEdit.Of(Dba.Attributes("translation_attrib", "translation_id", Id), "initial_met", "_selenocysteine", "amino_acid_sub");

    // translationadaptorFetchAllbyStatement
    private static List<EnsTranslation> Fetch(EnsDba dba, string statement)
    {
        var translations = new List<EnsTranslation>();
        foreach (var row in dba.Rows(statement))
        {
            uint transcriptId = EnsColumn.Uint(row, 1), startExon = EnsColumn.Uint(row, 3), endExon = EnsColumn.Uint(row, 5);
            var transcript = EnsTranscript.ById(dba, transcriptId)
                ?? throw new EmbossFatalException(string.Create(CultureInfo.InvariantCulture, $"\n   EMBOSS An error in enstranslation.c at line 3126:\ntranslationadaptorFetchAllbyStatement could not get Ensembl Transcript for identifier {transcriptId}.\n"));
            EnsExon? start = null, end = null;
            foreach (var exon in transcript.Exons)
            {
                if ((exon?.Id ?? 0) == startExon)
                    start = exon;
                if ((exon?.Id ?? 0) == endExon)
                    end = exon;
            }

            if (start is null)
                throw new EmbossFatalException(string.Create(CultureInfo.InvariantCulture, $"\n   EMBOSS An error in enstranslation.c at line 3147:\ntranslationadaptorFetchAllbyStatement could not get start Exon for transcript_id {transcript.Id}"));
            if (end is null)
                throw new EmbossFatalException(string.Create(CultureInfo.InvariantCulture, $"\n   EMBOSS An error in enstranslation.c at line 3152:\ntranslationadaptorFetchAllbyStatement could not get end Exon for transcript_id {transcript.Id}"));
            translations.Add(new EnsTranslation
            {
                Dba = dba,
                Id = EnsColumn.Uint(row, 0),
                StartExon = start,
                EndExon = end,
                Start = EnsColumn.Uint(row, 2),
                End = EnsColumn.Uint(row, 4),
                StableId = EnsColumn.Str(row, 6),
            });
        }

        return translations;
    }

    public static EnsTranslation? ByStableId(EnsDba dba, string stableId)
    {
        string escaped = dba.Escape(stableId);
        return Fetch(dba, Query.Statement($"translation.stable_id = '{escaped}'")).FirstOrDefault();
    }

    /// <summary><c>ensTranslationFetchSequenceStr</c>: null when no transcript has the translation.</summary>
    public string? Sequence()
    {
        uint transcriptId = 0;
        foreach (var row in Dba.Rows(string.Create(CultureInfo.InvariantCulture, $"SELECT translation.transcript_id FROM translation WHERE translation.translation_id = {Id}")))
            transcriptId = EnsColumn.Uint(row, 0);
        return EnsTranscript.ById(Dba, transcriptId)?.Protein(this);
    }
}
