using System.Globalization;
using System.Text;
using static Seqeron.Genomics.Alignment.SequenceAssembler.PeCore;

namespace Seqeron.Genomics.Alignment;

/// <summary>One record of a SPAdes FASTA output file.</summary>
/// <param name="Name">The record name, <c>NODE_&lt;n&gt;_length_&lt;l&gt;_cov_&lt;c&gt;</c> (plus <c>_component_&lt;m&gt;</c> with <c>--plasmid</c>, <c>_g&lt;gene&gt;_i&lt;isoform&gt;</c> with <c>--rna</c>).</param>
/// <param name="Sequence">The sequence in the orientation of the file; with the mismatch corrector, the corrected one.</param>
/// <param name="Coverage">The coverage of the name.</param>
public sealed record SpadesOutputRecord(string Name, string Sequence, double Coverage);

/// <summary>
/// The output files of a <c>spades.py</c> 3.15.5 run (<see cref="SequenceAssembler.AssemblyResult.SpadesFiles"/>).
/// </summary>
/// <param name="Contigs">The records of <c>contigs.fasta</c> (<c>--rna</c>: of <c>transcripts.fasta</c>), in file order.</param>
/// <param name="Scaffolds">The records of <c>scaffolds.fasta</c>; empty when <c>spades.py</c> writes no such file (<c>--disable-rr</c>, no repeat resolution, <c>--rna</c>).</param>
/// <param name="Files">File name -> content: <c>contigs.fasta</c>, <c>scaffolds.fasta</c>, <c>before_rr.fasta</c>, <c>assembly_graph.fastg</c>, <c>assembly_graph_with_scaffolds.gfa</c>,
/// <c>assembly_graph_after_simplification.gfa</c> (the graph after the simplification stages of the last k, without paths), <c>contigs.paths</c>,
/// <c>scaffolds.paths</c> (<c>--meta</c> also <c>first_pe_contigs.fasta</c>, <c>strain_graph.gfa</c>; <c>--metaplasmid</c> / <c>--metaviral</c> only the record files and <c>before_rr.fasta</c>; <c>--rna</c>: <c>transcripts.fasta</c>, <c>transcripts.paths</c>, <c>soft_filtered_transcripts.fasta</c>, <c>hard_filtered_transcripts.fasta</c>); a file <c>spades.py</c> does not write is absent.</param>
public sealed record SpadesOutputFiles(
    IReadOnlyList<SpadesOutputRecord> Contigs, IReadOnlyList<SpadesOutputRecord> Scaffolds, IReadOnlyDictionary<string, string> Files);

public static partial class SequenceAssembler
{
    #region SPAdes output files (contig_output_stage.cpp, gfa_writer.cpp, fastg_writer.cpp, correction_stage.py)

    /// <summary><c>WriteWrapped</c>: FASTA records with 60 bases per line.</summary>
    private static string SpadesFasta(IEnumerable<SpadesOutputRecord> records)
    {
        var text = new StringBuilder();
        foreach (var r in records) SpadesFastaRecord(text, r.Name, r.Sequence);
        return text.ToString();
    }

    private static void SpadesFastaRecord(StringBuilder text, string name, string sequence)
    {
        text.Append('>').Append(name).Append('\n');
        for (int i = 0; i < sequence.Length; i += 60)
            text.Append(sequence, i, Math.Min(60, sequence.Length - i)).Append('\n');
    }

    /// <summary><c>std::to_string(double)</c> (<c>%f</c>).</summary>
    /// <summary><c>ContigProcessor</c>: the corrected record keeps its name with the value after <c>length</c> replaced by the new length.</summary>
    private static string SpadesCorrectedName(string name, int length)
    {
        var parts = name.Split('_');
        int i = Array.IndexOf(parts, "length");
        if (i >= 0 && i + 1 < parts.Length) parts[i + 1] = length.ToString(CultureInfo.InvariantCulture);
        return string.Join('_', parts);
    }

    private static string SpadesCoverageText(double coverage) => coverage.ToString("F6", CultureInfo.InvariantCulture);

    /// <summary>
    /// The files of <c>spades.py</c> from a path-extension result: <c>ContigOutput::run</c> of the final stage, then <c>correction_stage.py</c> on <c>contigs.fasta</c> and <c>scaffolds.fasta</c> (<paramref name="correct"/>; names, coverage, the graph and the <c>.paths</c> files are those of <c>spades-core</c>).
    /// </summary>
    private static SpadesOutputFiles SpadesOutput(SpadesPathExtendResult assembly, SpadesAssemblyMode mode, bool correct,
        IReadOnlyList<string> correctorReads, IReadOnlyList<SpadesPairedLibrary> correctorLibraries)
    {
        var info = assembly.Distances.PairInfo;
        var files = new SortedDictionary<string, string>(StringComparer.Ordinal);
        bool rna = mode == SpadesAssemblyMode.Rna;

        List<SpadesOutputRecord> Records(IReadOnlyList<SpadesPathExtendPath> paths) => paths.Select((p, i) => new SpadesOutputRecord(
            p.Name ?? $"NODE_{i + 1}_length_{p.Sequence.Length}_cov_{SpadesCoverageText(p.Coverage)}" + (p.ComponentId is { } c ? "_component_" + c.ToString(CultureInfo.InvariantCulture) : ""),
            p.Sequence, p.Coverage)).ToList();

        // correction_stage.py: each FASTA is corrected against the input dataset
        List<SpadesOutputRecord> Corrected(List<SpadesOutputRecord> records)
        {
            if (!correct || records.Count == 0) return records;
            var sequences = CorrectSpadesContigMismatches(records.Select(r => r.Sequence).ToList(), correctorReads, correctorLibraries);
            return records.Select((r, i) => new SpadesOutputRecord(SpadesCorrectedName(r.Name, sequences[i].Length), sequences[i], r.Coverage)).ToList();
        }

        // the final ContigOutput stage writes before_rr.fasta again, from the final graph (after ChromosomeRemoval and the gap closing of HybridLibrariesAligning)
        if (!(info.AssemblyGraphInput && IsSpadesMetaPlasmid(mode)))
            files["before_rr.fasta"] = SpadesFasta(info.Edges.Where(e => e.Id <= e.Conjugate).OrderBy(e => e.Id)
            .Select((e, i) => new SpadesOutputRecord($"NODE_{i + 1}_length_{e.Sequence.Length}_cov_{SpadesCoverageText(e.Coverage)}", e.Sequence, e.Coverage)));

        var scaffolds = new List<SpadesOutputRecord>();
        var contigs = new List<SpadesOutputRecord>();
        if (rna)
        {
            // written by RepeatResolution only (no filtered path sets = the stage did not run); an empty transcripts.fasta is not written
            if (info.Edges.Count > 0 && assembly.FilteredPaths.Count > 0)
            {
                var g = new PeGraph(new SpadesDeGraph(info.Edges), info.VertexPositions);
                var paths = assembly.Scaffolds.Count > 0 ? assembly.Scaffolds : assembly.Contigs;
                contigs = SpadesTranscriptNames(g, paths).Select(t => new SpadesOutputRecord(t.Name, t.Sequence, t.Coverage)).ToList();
                if (contigs.Count > 0) files["transcripts.fasta"] = SpadesFasta(contigs);
                foreach (string filter in new[] { "soft", "hard" })
                    if (assembly.FilteredPaths.TryGetValue(filter, out var kept))
                        files[filter + "_filtered_transcripts.fasta"] = SpadesFasta(SpadesTranscriptNames(g, kept).Select(t => new SpadesOutputRecord(t.Name, t.Sequence, t.Coverage)));
            }
        }
        else
        {
            // without contig paths contigs.fasta is OutputEdgeSequences(graph)
            contigs = Corrected(Records(assembly.Contigs));
            scaffolds = Corrected(Records(assembly.Scaffolds));
            // no file: an empty one handed to the corrector, and --metaplasmid / --metaviral without a sequence
            if (contigs.Count > 0 || (!correct && !IsSpadesMetaPlasmid(mode))) files["contigs.fasta"] = SpadesFasta(contigs);
            if (scaffolds.Count > 0) files["scaffolds.fasta"] = SpadesFasta(scaffolds);
        }

        if (info.SimplifiedGraph is { } simplified)
            files["assembly_graph_after_simplification.gfa"] = new SpadesOutputGraph(info with { Edges = simplified.Edges, VertexPositions = simplified.VertexPositions })
                .Gfa(Array.Empty<SpadesOutputRecord>(), Array.Empty<SpadesPathExtendPath>());

        if (!IsSpadesMetaPlasmid(mode))
        {
            var graph = new SpadesOutputGraph(info);
            files["assembly_graph.fastg"] = graph.Fastg();
            bool paths = assembly.Scaffolds.Count > 0;
            var scaffoldPaths = paths ? assembly.Scaffolds : Array.Empty<SpadesPathExtendPath>();
            var names = rna ? contigs : Records(scaffoldPaths);        // the names of the paths are those spades-core wrote
            files["assembly_graph_with_scaffolds.gfa"] = graph.Gfa(names, scaffoldPaths);
            if (paths)
            {
                files[rna ? "transcripts.paths" : "scaffolds.paths"] = graph.Paths(names, scaffoldPaths);
                if (!rna) files["contigs.paths"] = graph.Paths(Records(assembly.Contigs), assembly.Contigs);
            }
        }

        // GetPreliminaryStageOutput of --meta (two_step_rr)
        if (info.FirstPhaseAssembly is { } first)
        {
            files["first_pe_contigs.fasta"] = SpadesFasta(Records(first.Contigs));
            files["strain_graph.gfa"] = new SpadesOutputGraph(first.Distances.PairInfo).Gfa(Array.Empty<SpadesOutputRecord>(), Array.Empty<SpadesPathExtendPath>());
        }

        return new SpadesOutputFiles(contigs, scaffolds, files);
    }

    /// <summary>The graph as the SPAdes writers iterate it: vertices in id order, outgoing edges by id, incoming edges by the id of their conjugate. Edge names carry no <c>_component_</c> with <c>--plasmid</c>:
    /// <c>ConnectedComponentCounter</c> is filled only later, when the first contig is named.</summary>
    private sealed class SpadesOutputGraph
    {
        private readonly SpadesDeGraph _g;
        private readonly List<string> _vertices;
        private readonly Dictionary<string, int> _order = new(StringComparer.Ordinal);
        private readonly Dictionary<int, SpadesGraphEdge> _edges;

        public SpadesOutputGraph(SpadesPairInfoResult info)
        {
            _g = info.Edges.Count == 0 ? null! : new SpadesDeGraph(info.Edges);        // every writer iterates the (then empty) edge list only
            _edges = info.Edges.ToDictionary(e => e.Id);
            var positions = info.VertexPositions;
            _vertices = info.Edges.Count == 0 ? new List<string>() : _g.EdgeIds.SelectMany(e => new[] { _g.Start(e), _g.End(e) }).Distinct(StringComparer.Ordinal)
                .OrderBy(v => positions?.GetValueOrDefault(v, int.MaxValue) ?? 0).ThenBy(v => v, StringComparer.Ordinal).ToList();
            for (int i = 0; i < _vertices.Count; i++) _order[_vertices[i]] = i;
        }

        /// <summary><c>ReclaimingIdDistributor</c> counts element ids from <c>ID_BIAS</c> 3 (<c>graph_core.hpp</c>); this port's edge ids are the slots, counted from 0.</summary>
        private const int IdBias = 3;

        private static string Id(int e) => (e + IdBias).ToString(CultureInfo.InvariantCulture);

        private int Canonical(int e) => e <= _g.Conj(e) ? e : _g.Conj(e);

        private bool IsCanonical(int e) => e <= _g.Conj(e);

        /// <summary><c>IdNamingF</c>: the edge id.</summary>
        private string Segment(int e) => Id(Canonical(e));

        private string Oriented(int e) => Segment(e) + (IsCanonical(e) ? "+" : "-");

        /// <summary><c>BasicNamingF</c> + orientation <c>""</c> / <c>'</c>.</summary>
        private string FastgName(int e)
        {
            int c = Canonical(e);
            return $"EDGE_{Id(c)}_length_{_edges[c].Sequence.Length}_cov_{SpadesCoverageText(_edges[c].Coverage)}" + (IsCanonical(e) ? "" : "'");
        }

        public string Fastg()
        {
            var text = new StringBuilder();
            foreach (string v in _vertices)
                foreach (int e in _g.Outgoing(v))
                {
                    var next = new SortedSet<string>(_g.Outgoing(_g.End(e)).Select(FastgName), StringComparer.Ordinal);
                    string header = FastgName(e) + (next.Count > 0 ? ":" + string.Join(",", next) : "") + ";";
                    SpadesFastaRecord(text, header, _g.Sequence(e));
                }

            return text.ToString();
        }

        /// <summary>The path split where consecutive edges are not adjacent or a gap separates them (<c>PathWriter</c>, <c>GFAPathWriter</c>).</summary>
        private List<List<int>> Segments(IReadOnlyList<int> edges, IReadOnlyList<int> gaps)
        {
            var parts = new List<List<int>>();
            for (int i = 0; i < edges.Count; i++)
            {
                if (i == 0 || _g.End(edges[i - 1]) != _g.Start(edges[i]) || gaps[i] > 0) parts.Add(new List<int>());
                parts[^1].Add(edges[i]);
            }

            return parts;
        }

        /// <summary><c>GFAWriter::WriteSegmentsAndLinks</c> and <c>GFAPathWriter::WritePaths</c>.</summary>
        public string Gfa(IReadOnlyList<SpadesOutputRecord> names, IReadOnlyList<SpadesPathExtendPath> scaffolds)
        {
            var text = new StringBuilder();
            foreach (int e in _edges.Keys.Where(IsCanonical).OrderBy(x => x))
            {
                var edge = _edges[e];
                text.Append("S\t").Append(Segment(e)).Append('\t').Append(edge.Sequence).Append('\t')
                    .Append("DP:f:").Append(CppDouble((float)edge.Coverage)).Append('\t')
                    .Append("KC:i:").Append(((long)Math.Round(edge.Coverage * edge.Length)).ToString(CultureInfo.InvariantCulture)).Append('\n');
            }

            foreach (string v in _vertices)
            {
                if (_order.TryGetValue(SpadesConjugateVertex(v), out int conjugate) && conjugate < _order[v]) continue;        // canonical vertices
                foreach (int inc in _g.Incoming(v))
                    foreach (int next in _g.Outgoing(v))
                        text.Append("L\t").Append(Segment(inc)).Append('\t').Append(IsCanonical(inc) ? '+' : '-').Append('\t')
                            .Append(Segment(next)).Append('\t').Append(IsCanonical(next) ? '+' : '-').Append('\t')
                            .Append(_g.K.ToString(CultureInfo.InvariantCulture)).Append("M\n");
            }

            for (int i = 0; i < scaffolds.Count; i++)
            {
                var parts = Segments(scaffolds[i].Edges, scaffolds[i].Gaps);
                for (int s = 0; s < parts.Count; s++)
                    text.Append("P\t").Append(names[i].Name).Append('_').Append((s + 1).ToString(CultureInfo.InvariantCulture)).Append('\t')
                        .Append(string.Join(",", parts[s].Select(Oriented))).Append("\t*\n");
            }

            return text.ToString();
        }

        /// <summary><c>FastgPathWriter::WritePaths</c>: every path and its conjugate.</summary>
        public string Paths(IReadOnlyList<SpadesOutputRecord> names, IReadOnlyList<SpadesPathExtendPath> paths)
        {
            var text = new StringBuilder();
            for (int i = 0; i < paths.Count; i++)
            {
                var parts = Segments(paths[i].Edges, paths[i].Gaps);
                text.Append(names[i].Name).Append('\n')
                    .Append(string.Join(";\n", parts.Select(p => string.Join(",", p.Select(Oriented))))).Append('\n')
                    .Append(names[i].Name).Append("'\n")
                    .Append(string.Join(";\n", parts.AsEnumerable().Reverse().Select(p => string.Join(",", p.AsEnumerable().Reverse().Select(e => Oriented(_g.Conj(e))))))).Append('\n');
            }

            return text.ToString();
        }
    }

    #endregion
}
