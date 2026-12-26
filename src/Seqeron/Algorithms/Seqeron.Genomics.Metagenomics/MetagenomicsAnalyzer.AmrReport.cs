// Port of the classification of NCBI AMRFinderPlus 4.2.22 amr_report.cpp (BlastAlignment, HmmAlignment, Batch::process,
// BlastAlignment::report) including the --organism handling (point mutations, susceptible proteins, suppression), and of the sorting of amrfinder.cpp postprocessOutput.
// Public domain, National Center for Biotechnology Information.
namespace Seqeron.Genomics.Metagenomics;

public static partial class MetagenomicsAnalyzer
{
    private const string AmrDisruptionDelimiter = "_@"; // columns.hpp disruption_delim
    private const double AmrFracDelta = 1e-5;
    private const double AmrDefaultIdentity = 0.9;
    private const double AmrCompleteCoverage = 0.9;
    private const int AmrMismatchTailAa = 10;
    private const int AmrContigEndDelta = 3; // Locus::end_delta

    private readonly record struct AmrRule(double Identity, double ReferenceCoverage);

    private sealed class AmrLocus
    {
        public required string Contig;
        public int Start, Stop; // 0-based, end exclusive
        public bool Forward;
        public int ContigLength; // 0: unknown

        public bool AtContigStart => Start <= AmrContigEndDelta;
        public bool AtContigStop => ContigLength > 0 && ContigLength - Stop <= AmrContigEndDelta;
    }

    private sealed class AmrContext
    {
        public required AmrFinderDatabase Database;
        public required AmrFinderOptions Options;
        public AmrRule DefaultComplete, DefaultPartial;
        public AmrOrganismState? Organism;

        public AmrRule Rule(AmrFamily family, bool partial)
        {
            var basis = partial ? DefaultPartial : DefaultComplete;
            double? curated = partial ? family.PartialIdentity : family.CompleteIdentity;
            return Options.MinIdentity is null && curated is { } identity ? basis with { Identity = identity } : basis;
        }
    }

    private sealed class AmrBlast
    {
        public required AmrContext Context;
        public required AmrHsp Hsp;
        public string QueryId = string.Empty;
        public string TargetId = string.Empty;
        public AmrReferenceProtein? Reference;
        public bool FromHmm;
        public string Accession = string.Empty;
        public int Part = 1, Parts = 1;
        public string FamilyId = string.Empty, Gene = string.Empty, Resistance = string.Empty;
        public int ReportableFlag;
        public string Class = string.Empty, Subclass = string.Empty, Product = string.Empty;
        public AmrFamily? RuleFamily;
        public bool PartialDna;
        public List<AmrLocus> Loci = [];
        public AmrHmm? Hmm;
        public List<AmrBlast> Fusions = [];
        public bool FusionRedundant;
        public AmrMutation? RefMutation;       // declarative mutation of the reference
        public List<AmrSeqChange> SeqChanges = [];
        public AmrSusceptible? Susceptible;    // only for the organism of the run

        public bool SProt => Hsp.SProt;
        public bool IsMutationProt => Resistance == "mutation";
        public bool IsSusceptibleProt => Resistance == "susceptible";
        public bool IsStrongSusceptible => Susceptible is { Cutoff: 0 };
        public bool InFam => !IsMutationProt && !IsSusceptibleProt;
        public bool HasMutation => SeqChanges.Any(c => c.HasMutation);
        public bool Allele => FamilyId != Gene && Parts == 1;
        public int ReferenceEffectiveLength => PartialDna ? Hsp.QStop - Hsp.QStart : Hsp.QLen;
        public bool Partial => Hsp.QRelCoverage < Context.DefaultComplete.ReferenceCoverage - AmrFracDelta;

        public AmrBlast Borrow(AmrHsp hsp)
        {
            var copy = (AmrBlast)MemberwiseClone();
            copy.Hsp = hsp;
            copy.Loci = [];
            copy.Fusions = [];
            copy.SeqChanges = [.. SeqChanges.Select(c => c.Clone())];
            return copy;
        }

        public bool Passes(AmrRule rule)
            => Hsp.RelIdentity >= rule.Identity - AmrFracDelta && Hsp.QRelCoverage >= rule.ReferenceCoverage - AmrFracDelta;

        public AmrFamily Family()
            => Context.Database.Families.TryGetValue(FamilyId, out var f) || Context.Database.Families.TryGetValue(Gene, out f)
                ? f
                : throw new ArgumentException($"Cannot find the hierarchy node of '{FamilyId}' (gene '{Gene}') in fam.tsv.");

        public AmrFamily? MatchFamily => FromHmm ? Family() : RuleFamily;

        /// <summary>BlastAlignment::finish: the BLAST rule of the family or of its nearest passing ancestor.</summary>
        public void Finish()
        {
            if (InFam)
            {
                RuleFamily = Family();
                while (RuleFamily is not null && !Passes(Context.Rule(RuleFamily, Partial)))
                    RuleFamily = RuleFamily.Parent;
            }

            PartialDna = false;
            const int mismatchTailDna = 10;
            if (!SProt && Hsp.SAbsCoverage >= 30
                && ((Hsp.QStart > 0 && Hsp.STail(true) <= mismatchTailDna)
                    || (Hsp.QStop < Hsp.QLen && Hsp.STail(false) <= mismatchTailDna)))
                PartialDna = true;
            if (!SProt)
                Loci = [new AmrLocus { Contig = TargetId, Start = Hsp.SStart, Stop = Hsp.SStop, Forward = Hsp.Strand == 1 }];
        }

        private bool TargetStrand(AmrLocus? locus) => SProt ? locus?.Forward ?? true : Hsp.Strand == 1;

        public bool Truncated(AmrLocus? locus)
        {
            int missedStart = 3 * (TargetStrand(locus) ? Hsp.QStart : Hsp.QLen - Hsp.QStop);
            int missedStop = 3 * (TargetStrand(locus) ? Hsp.QLen - Hsp.QStop : Hsp.QStart);
            return (missedStart > 0 && (SProt ? locus?.AtContigStart == true : Hsp.SStart <= AmrContigEndDelta))
                || (missedStop > 0 && (SProt ? locus?.AtContigStop == true : Hsp.SLen - Hsp.SStop <= AmrContigEndDelta));
        }

        private bool TruncatedCds => Loci.Any(l => Truncated(l));

        public bool ExactlyMatched(bool targetComplete)
            => Hsp.QLen > 0
                && Hsp.NIdent == Hsp.QLen
                && Hsp.NIdent == Hsp.SSeq.Length
                && Hsp.CComplete != false
                && (!SProt || !targetComplete || Hsp.QLen + (Hsp.CComplete == true ? 1 : 0) == Hsp.SLen)
                && Hsp.Disruptions.Count == 0;

        public bool AlleleMatch => ExactlyMatched(true) && Allele;

        public int Reportable => AlleleMatch ? ReportableFlag : MatchFamily?.Reportable ?? 0;
        public int FusionReportable
        {
            get
            {
                if (Susceptible is not null)
                    return 2;
                return Fusions.Count == 0 ? Reportable : Fusions.Max(f => f.Reportable);
            }
        }

        private string GeneSymbol
        {
            get
            {
                if (Susceptible is not null)
                    return Susceptible.GeneSymbol;
                return AlleleMatch ? FamilyId : NotEmpty(MatchFamily!.GeneSymbol);
            }
        }

        public string FusionGeneSymbols => Fusions.Count == 0 ? GeneSymbol : string.Join('/', Fusions.Select(f => f.GeneSymbol));
        public string FusionFamilyIds => Fusions.Count == 0 ? FamilyId : string.Join("::", Fusions.Select(f => f.FamilyId));

        private static string NotEmpty(string s) => s.Length == 0 ? "NA" : s;

        private string FamilyColumn(Func<AmrBlast, string> get)
        {
            if (Fusions.Count == 0)
                return get(this);
            var values = new SortedSet<string>(Fusions.Select(get), StringComparer.Ordinal);
            return string.Join('/', values);
        }

        private string SplitColumn(Func<AmrBlast, string> get)
        {
            if (Fusions.Count == 0)
                return get(this);
            var values = new SortedSet<string>(Fusions.SelectMany(f => get(f).Split('/', StringSplitOptions.RemoveEmptyEntries)),
                StringComparer.Ordinal);
            return string.Join('/', values);
        }

        public string FusionType => FamilyColumn(f => f.Susceptible is not null ? "AMR" : f.MatchFamily!.Type);
        public string FusionSubtype => FamilyColumn(f => f.Susceptible is not null ? "AMR" : f.MatchFamily!.Subtype);
        public string FusionClass => SplitColumn(f => f.AlleleMatch && f.Subclass.Length > 0 ? f.Class : f.FallbackClass);
        public string FusionSubclass => SplitColumn(f => f.AlleleMatch && f.Subclass.Length > 0 ? f.Subclass : f.FallbackSubclass);

        private string FallbackClass => Susceptible?.Class ?? MatchFamily!.Class;
        private string FallbackSubclass => Susceptible?.Subclass ?? MatchFamily!.Subclass;
        public AmrHmm? FusionHmm => Fusions.Count == 0 ? Hmm : Fusions.FirstOrDefault(f => f.Hmm is not null)?.Hmm;

        public string Method(AmrLocus? locus)
        {
            if (FromHmm)
                return "HMM";
            if (IsMutationProt || IsStrongSusceptible)
                return SProt ? "POINTP" : "POINTX";
            string method = BaseMethod(locus);
            if (method == "BLAST" && !SProt && Hsp.Disruptions.Any(d => d.Type == AmrDisruptionType.Frameshift))
                return "FRAMESHIFT";
            if (method is "BLAST" or "PARTIAL" or "PARTIAL_CONTIG_END" && Hsp.SInternalStop)
                return "INTERNAL_STOP";
            return method + (SProt ? "P" : "X");
        }

        private string BaseMethod(AmrLocus? locus)
        {
            if (ExactlyMatched(true))
                return AlleleMatch ? "ALLELE" : "EXACT";
            if (!Partial)
                return "BLAST";
            return Truncated(locus) ? "PARTIAL_CONTIG_END" : "PARTIAL";
        }

        /// <summary>BlastAlignment::good.</summary>
        public bool Good()
        {
            if (Accession.Length == 0)
                return true;
            if (IsMutationProt && SeqChanges.Count == 0)
                return false; // PD-4981
            if (IsSusceptibleProt && Susceptible is null)
                return false; // alien organism
            if (Susceptible is { } susceptible)
            {
                if (susceptible.Cutoff != 0)
                {
                    if (Hsp.RelIdentity > susceptible.Cutoff + AmrFracDelta)
                        return false;
                }
                else if (Hsp.Disruptions.Count == 0)
                {
                    return false;
                }
            }

            if (Partial && (Parts > 1 || (!TruncatedCds && Hsp.QStop - Hsp.QStart <= 35)))
                return false; // PD-1032
            if (RuleFamily is not null)
                return true;
            if (InFam)
                return false;
            return Passes(Partial ? Context.DefaultPartial : Context.DefaultComplete);
        }

        private bool PartialPseudogene => Partial && Loci.Count > 0 && !TruncatedCds;

        private bool InsideOrEqual(AmrBlast other)
        {
            if (Hsp.Strand != other.Hsp.Strand)
                return false;
            if (Hsp.SStart + AmrMismatchTailAa * Hsp.A2S >= other.Hsp.SStart
                && Hsp.SStop <= other.Hsp.SStop + AmrMismatchTailAa * Hsp.A2S)
                return true;
            if (!PartialPseudogene || IsMutationProt || other.IsMutationProt || FusionGeneSymbols != other.FusionGeneSymbols)
                return false;
            int overlap = AmrMismatchTailAa * Hsp.A2S * 2; // a repeat protein
            return (Hsp.SStart < other.Hsp.SStart && Hsp.SStop >= other.Hsp.SStart + overlap)
                || (Hsp.SStop > other.Hsp.SStop && Hsp.SStart + overlap <= other.Hsp.SStop);
        }

        private bool FusionOverrides(AmrBlast other)
            => Parts > 1 && other.Parts == 1 && other.InsideOrEqual(this)
                && (other.Hsp.SInternalStop || !Hsp.SInternalStop) // other.sInternalStop >= sInternalStop
                && (Hsp.SStart + AmrPeptideSizeMin * Hsp.A2S <= other.Hsp.SStart
                    || Hsp.SStop >= other.Hsp.SStop + AmrPeptideSizeMin * Hsp.A2S);

        /// <summary>BlastAlignment::matchesCds: this is a protein hit with loci, <paramref name="other"/> a translated hit.</summary>
        public bool MatchesCds(AmrBlast other)
        {
            foreach (var locus in Loci)
            {
                if (locus.Contig != other.TargetId || locus.Forward != (other.Hsp.Strand == 1))
                    continue;
                long protStart = locus.Start, protStop = locus.Stop;
                if (locus.Forward)
                    protStop -= 3;
                else
                    protStart += 3;
                long dnaStart = other.Hsp.SStart, dnaStop = other.Hsp.SStop;
                long interStart = Math.Max(protStart, dnaStart), interStop = Math.Min(protStop, dnaStop);
                long unionStart = Math.Min(protStart, dnaStart), unionStop = Math.Max(protStop, dnaStop);
                if ((interStart < interStop && (double)(interStop - interStart) / (protStop - protStart) > 0.75)
                    || (interStart - unionStart) + (unionStop - interStop) <= 60 * 3
                    || (protStart <= dnaStart + AmrMismatchTailAa * 3 && dnaStop <= protStop + AmrMismatchTailAa * 3 && other.Partial)
                    || (dnaStart <= protStart + AmrMismatchTailAa * 3 && protStop <= dnaStop + AmrMismatchTailAa * 3 && Partial))
                    return true;
            }

            return false;
        }

        // LESS_PART(other, this, value): a larger value of this is better.
        private static bool? Larger(long mine, long theirs) => mine == theirs ? null : mine > theirs;
        private static bool? Larger(bool mine, bool theirs) => Larger(mine ? 1L : 0L, theirs ? 1L : 0L);

        private bool BetterEq(AmrBlast other)
        {
            if (ReferenceEquals(this, other))
                return true;
            // PD-4981
            if (IsMutationProt != other.IsMutationProt || (RefMutation is null) != (other.RefMutation is null)
                || IsSusceptibleProt != other.IsSusceptibleProt)
                return false;
            if (SProt == other.SProt)
            {
                if (TargetId != other.TargetId)
                    return false;
                if (!other.InsideOrEqual(this) && !InsideOrEqual(other)
                    && (!SProt || (InFam && other.InFam && FusionGeneSymbols != other.FusionGeneSymbols)))
                    return false;
                if (InFam && Accession.Length > 0 && Accession == other.Accession)
                {
                    if (Larger(Hsp.NIdent, other.Hsp.NIdent) is { } a) return a;
                    if (Larger(other.Hsp.SStart, Hsp.SStart) is { } b) return b;
                    if (Larger(Hsp.SStop, other.Hsp.SStop) is { } c) return c;
                    if (Larger(other.Hsp.QStart, Hsp.QStart) is { } d) return d;
                    if (Larger(Hsp.QStop, other.Hsp.QStop) is { } e) return e;
                }
                else
                {
                    if (Larger(HasMutation, other.HasMutation) is { } m) return m;
                    if (FusionOverrides(other))
                        return true;
                    if (other.FusionOverrides(this))
                        return false;
                    if (Larger(ExactlyMatched(false), other.ExactlyMatched(false)) is { } a) return a;
                    if (Larger(Hsp.NIdent, other.Hsp.NIdent) is { } b) return b;
                    if (Larger(other.ReferenceEffectiveLength, ReferenceEffectiveLength) is { } c) return c;
                }
            }
            else
            {
                if (IsMutationProt)
                    return false; // identical point mutations are deredundified afterwards (PD-5393)
                if (SProt && !MatchesCds(other))
                    return false;
                if (!SProt && !other.MatchesCds(this))
                    return false;
                if (Larger(ExactlyMatched(false), other.ExactlyMatched(false)) is { } a) return a;
                if (Larger(AlleleMatch, other.AlleleMatch) is { } b) return b;
            }

            if (IsMutationProt && other.IsMutationProt)
            {
                var mine = MutationSymbols();
                var theirs = other.MutationSymbols();
                if (mine.SetEquals(theirs) && SProt != other.SProt)
                    return SProt;
                if (mine.IsSupersetOf(theirs) && !theirs.IsSupersetOf(mine))
                    return true;
                if (theirs.IsSupersetOf(mine) && !mine.IsSupersetOf(theirs))
                    return false;
            }

            return Larger(SProt, other.SProt) ?? true;
        }

        private HashSet<string> MutationSymbols()
        {
            var symbols = new HashSet<string>(StringComparer.Ordinal);
            foreach (var change in SeqChanges)
            {
                if (!change.IsEmpty)
                {
                    foreach (var mutation in change.Mutations)
                        symbols.Add(mutation.GeneMutation);
                }
            }

            return symbols;
        }

        public bool Better(AmrBlast other)
            => BetterEq(other)
                && (!other.BetterEq(this)
                    || (!IsMutationProt && !Context.Options.ReportAllEqual && string.CompareOrdinal(Accession, other.Accession) < 0));

        public bool Better(AmrHmm other)
        {
            if (SProt)
            {
                if (TargetId != other.TargetId)
                    return false;
            }
            else if (!other.Alignment!.MatchesCds(this))
            {
                return false;
            }

            return ExactlyMatched(true) || MatchFamily!.DescendantOf(other.Family);
        }
    }

    private sealed class AmrHmm
    {
        public required string TargetId;
        public required AmrFamily Family;
        public double Score1, Score2;
        public AmrBlast? Alignment;

        public bool Good => Score1 >= Family.SequenceCutoff && Score2 >= Family.DomainCutoff;

        private bool BetterEq(AmrHmm other, int criterion, bool reportAllEqual)
        {
            if (TargetId != other.TargetId)
                return false;
            if (criterion == 0)
                return Family.DescendantOf(other.Family);
            if (Score1 != other.Score1)
                return Score1 > other.Score1;
            if (Family.SequenceCutoff != other.Family.SequenceCutoff)
                return Family.SequenceCutoff > other.Family.SequenceCutoff;
            return reportAllEqual || string.CompareOrdinal(Family.Id, other.Family.Id) <= 0;
        }

        public bool Better(AmrHmm other, int criterion, bool reportAllEqual)
            => BetterEq(other, criterion, reportAllEqual) && !other.BetterEq(this, criterion, reportAllEqual);

        public bool Better(AmrBlast other)
            => other.SProt && TargetId == other.TargetId && !ReferenceEquals(Family, other.MatchFamily)
                && Family.DescendantOf(other.MatchFamily);
    }

    /// <summary>The <c>Hsp</c> of a BLAST row: query = reference protein (ending with its stop codon), subject = protein or six-frame contig.</summary>
    private static AmrHsp CreateAmrHsp(AmrAlignment a, bool sProt)
    {
        if (a.ReferenceAligned.Length != a.TargetAligned.Length || a.ReferenceAligned.Length == 0)
            throw new ArgumentException("The aligned rows of an alignment must be non-empty and of equal length.");
        int sStart = a.TargetStart, sStop = a.TargetEnd, strand = 0;
        if (!sProt)
        {
            strand = 1;
            if (sStart > sStop)
            {
                (sStart, sStop) = (sStop, sStart);
                strand = -1;
            }
        }

        if (a.ReferenceStart < 1 || sStart < 1 || a.ReferenceEnd > a.ReferenceLength || sStop > a.TargetLength)
            throw new ArgumentException($"Alignment coordinates of '{a.ReferenceId}' and '{a.TargetId}' are out of range.");
        var hsp = new AmrHsp
        {
            SProt = sProt,
            QStart = a.ReferenceStart - 1,
            QStop = a.ReferenceEnd,
            QLen = a.ReferenceLength,
            SStart = sStart - 1,
            SStop = sStop,
            SLen = a.TargetLength,
            Strand = strand,
            QSeq = [.. a.ReferenceAligned.Select(char.ToUpperInvariant)],
            SSeq = [.. a.TargetAligned.Select(char.ToUpperInvariant)],
        };
        hsp.Finish(queryStopCodon: true, bacterialStartCodon: true);
        return hsp;
    }

    private sealed class AmrBatch
    {
        public required AmrContext Context;
        public List<AmrBlast> Proteins = [];    // blastp HSPs, output order
        public List<AmrBlast> Translated = [];  // tblastn HSPs
        public List<AmrHmm> Hmms = [];
        public bool HmmsSearched;

        public AmrBlast Create(AmrAlignment a, bool sProt)
        {
            ArgumentNullException.ThrowIfNull(a);
            var reference = Context.Database.Reference(a.ReferenceId);
            var hsp = CreateAmrHsp(a, sProt);
            var blast = new AmrBlast
            {
                Context = Context,
                Hsp = hsp,
                QueryId = a.ReferenceId,
                TargetId = a.TargetId,
                Reference = reference,
                Accession = reference.Accession,
                Part = reference.Part,
                Parts = reference.Parts,
                FamilyId = reference.FamilyId,
                Gene = reference.Gene,
                Resistance = reference.Resistance,
                ReportableFlag = reference.Reportable,
                Class = reference.Class,
                Subclass = reference.Subclass,
                Product = reference.ProductName,
            };
            if (blast.IsSusceptibleProt && Context.Organism is { } organism)
                organism.Susceptible.TryGetValue(blast.Accession, out blast.Susceptible);
            if (blast.IsMutationProt)
            {
                if (reference.DeclarativeMutation.Length > 0)
                {
                    blast.RefMutation = AmrMutation.Parse(true, reference.DeclarativeMutation, reference.DeclarativeMutation);
                    blast.RefMutation.PosReal = reference.DeclarativePosition - 1;
                }

                if (Context.Organism is { } org && org.Mutations.TryGetValue(blast.Accession, out var mutations))
                    blast.SeqChanges = AmrSetSeqChanges(hsp, ref blast.RefMutation, mutations, 0);
            }

            if (sProt)
                blast.Finish();
            return blast;
        }

        public void AddHmm(AmrHmmHit hit)
        {
            var family = Context.Database.HmmFamily(hit.HmmAccession);
            var hmm = new AmrHmm { TargetId = hit.TargetId, Family = family, Score1 = hit.SequenceScore, Score2 = hit.BestDomainScore };
            if (!hmm.Good || hit.DomainStart <= 0)
                return; // below the trusted cutoffs, or no domain
            AmrBlast? best = null;
            int bestIdentities = 0;
            foreach (var blast in Proteins)
            {
                if (blast.TargetId == hit.TargetId && blast.Hsp.NIdent > bestIdentities)
                {
                    bestIdentities = blast.Hsp.NIdent;
                    best = blast;
                }
            }

            AmrHsp hsp;
            if (best is not null)
            {
                hsp = best.Hsp.Clone();
                hsp.QSeq = [.. hsp.QSeq];
                hsp.SSeq = [.. hsp.SSeq];
                hsp.Finish(queryStopCodon: false, bacterialStartCodon: false);
            }
            else
            {
                hsp = new AmrHsp
                {
                    SProt = true,
                    SLen = hit.TargetLength,
                    SStart = hit.DomainStart - 1,
                    SStop = hit.DomainEnd,
                };
            }

            hmm.Alignment = new AmrBlast
            {
                Context = Context,
                Hsp = hsp,
                TargetId = hit.TargetId,
                FromHmm = true,
                Accession = best?.Accession ?? string.Empty,
                FamilyId = family.Id,
                Gene = family.Id,
                Product = family.Name,
                Hmm = hmm,
            };
            Hmms.Add(hmm);
        }

        private static List<AmrBlast> Pareto(List<AmrBlast> alignments)
        {
            var good = new List<AmrBlast>();
            foreach (var alignment in alignments)
            {
                if (good.Any(g => g.Better(alignment)))
                    continue;
                good.RemoveAll(g => alignment.Better(g));
                good.Add(alignment);
            }

            return good;
        }

        private static IEnumerable<AmrBlast> ProcessDisruptions(List<AmrBlast> group)
        {
            var originals = group.Where(a => !a.SProt && a.RefMutation is null).ToList();
            bool strongSusceptible = originals.Any(a => a.IsStrongSusceptible);
            if (originals.Count <= 1 && !strongSusceptible)
                return group;
            var result = group.Where(a => a.SProt || a.RefMutation is not null).ToList();
            var owner = new Dictionary<AmrHsp, AmrBlast>(ReferenceEqualityComparer.Instance);
            foreach (var a in originals)
                owner[a.Hsp] = a;
            foreach (var (hsp, origin) in MergeAmrHsps([.. originals.Select(a => a.Hsp)], strongSusceptible))
                result.Add(owner[origin].Borrow(hsp));
            return result;
        }

        // The pass after blastParetoBetter (cf. dna_mutation.cpp): a better sequence change at the same target position replaces another.
        private static void ReplaceSeqChanges(SortedDictionary<string, List<AmrBlast>> good)
        {
            foreach (var list in good.Values)
            {
                foreach (var a1 in list)
                {
                    foreach (var c1 in a1.SeqChanges)
                    {
                        foreach (var a2 in list)
                        {
                            if (a2.SProt != a1.SProt || a2.TargetId != a1.TargetId || a2.Hsp.Strand != a1.Hsp.Strand || ReferenceEquals(a1, a2))
                                continue;
                            foreach (var c2 in a2.SeqChanges)
                            {
                                if (c1.StartTarget == c2.StartTarget && c1.HasFrameshift == c2.HasFrameshift && c1.Better(c2))
                                    c2.Replacement = c1;
                            }
                        }
                    }
                }
            }
        }

        private static int SubjectOrder(AmrBlast x, AmrBlast y)
        {
            // Hsp::less
            int c = string.CompareOrdinal(x.TargetId, y.TargetId);
            if (c != 0) return c;
            c = x.Hsp.Strand.CompareTo(y.Hsp.Strand);
            if (c != 0) return c;
            c = string.CompareOrdinal(x.QueryId, y.QueryId);
            if (c != 0) return c;
            c = x.Hsp.SStart.CompareTo(y.Hsp.SStart);
            return c != 0 ? c : x.Hsp.SStop.CompareTo(y.Hsp.SStop);
        }

        public List<(string Target, AmrBlast Alignment)> Process(IReadOnlyList<AmrCodingSequence>? annotation,
            IReadOnlyDictionary<string, int> contigLengths, bool translatedSearched)
        {
            // Loci of the annotated proteins
            if (annotation is not null)
            {
                var loci = annotation.GroupBy(c => c.ProteinId, StringComparer.Ordinal)
                    .ToDictionary(g => g.Key, g => g.Select(c => new AmrLocus
                    {
                        Contig = c.ContigId,
                        Start = c.Start - 1,
                        Stop = c.End,
                        Forward = c.ForwardStrand,
                        ContigLength = contigLengths.GetValueOrDefault(c.ContigId),
                    }).ToList(), StringComparer.Ordinal);
                foreach (var alignment in Proteins.Concat(Hmms.Select(h => h.Alignment!)))
                {
                    alignment.Loci = loci.TryGetValue(alignment.TargetId, out var list)
                        ? list
                        : throw new ArgumentException($"Protein '{alignment.TargetId}' is not in the annotation.");
                }
            }

            var targets = new SortedDictionary<string, List<AmrBlast>>(StringComparer.Ordinal);
            var hmmTargets = new SortedDictionary<string, List<AmrHmm>>(StringComparer.Ordinal);
            void Add(string target, AmrBlast a)
            {
                if (!targets.TryGetValue(target, out var list))
                    targets[target] = list = [];
                list.Add(a);
            }

            void AddHmmTarget(string target, AmrHmm h)
            {
                if (!hmmTargets.TryGetValue(target, out var list))
                    hmmTargets[target] = list = [];
                list.Add(h);
            }

            if (translatedSearched)
            {
                foreach (var a in Proteins)
                {
                    foreach (var contig in a.Loci.Select(l => l.Contig).Distinct(StringComparer.Ordinal))
                        Add(contig, a);
                }

                foreach (var a in Translated)
                    Add(a.TargetId, a);
                foreach (var h in Hmms)
                {
                    foreach (var contig in h.Alignment!.Loci.Select(l => l.Contig).Distinct(StringComparer.Ordinal))
                        AddHmmTarget(contig, h);
                }
            }
            else
            {
                foreach (var a in Proteins)
                    Add(a.TargetId, a);
                foreach (var h in Hmms)
                    AddHmmTarget(h.TargetId, h);
            }

            // Disruptions: merge the translated HSPs of one reference on one strand of one contig
            foreach (var key in targets.Keys.ToList())
            {
                var alignments = targets[key].Order(Comparer<AmrBlast>.Create(SubjectOrder)).ToList();
                var merged = new List<AmrBlast>();
                var group = new List<AmrBlast>();
                AmrBlast? previous = null;
                foreach (var a in alignments)
                {
                    if (previous is not null && !(a.TargetId == previous.TargetId && a.Hsp.Strand == previous.Hsp.Strand
                        && a.QueryId == previous.QueryId))
                    {
                        merged.AddRange(ProcessDisruptions(group));
                        group = [];
                    }

                    group.Add(a);
                    previous = a;
                }

                merged.AddRange(ProcessDisruptions(group));
                targets[key] = merged;
                foreach (var a in merged)
                {
                    if (!a.IsStrongSusceptible)
                        continue;
                    if (a.Hsp.Disruptions.Count > 0) // PD-5394: the first disruption only
                        a.SeqChanges.Add(new AmrSeqChange { Al = a.Hsp, Disruption = a.Hsp.Disruptions[0] });
                }
            }

            foreach (var list in targets.Values)
            {
                foreach (var a in list)
                {
                    if (!a.FromHmm && !a.SProt)
                        a.Finish();
                }

                if (Context.Organism is { } organism)
                    list.RemoveAll(a => organism.Alien.Contains(a.Accession));
                list.RemoveAll(a => !a.Good());
            }

            // PD-2322: internal stops of the contig translation reach the annotated protein
            var proteinHits = targets.Values.SelectMany(l => l).Where(a => a.SProt)
                .Concat(Hmms.Select(h => h.Alignment!)).ToList();
            foreach (var p in proteinHits)
            {
                foreach (var locus in p.Loci)
                {
                    if (targets.TryGetValue(locus.Contig, out var list)
                        && list.Any(x => !x.SProt && x.Hsp.SInternalStop && p.Better(x)))
                        p.Hsp.SInternalStop = true;
                }
            }

            var good = new SortedDictionary<string, List<AmrBlast>>(StringComparer.Ordinal);
            foreach (var (key, list) in targets)
                good[key] = Pareto(list);
            ReplaceSeqChanges(good);
            List<AmrBlast> Good(string target)
            {
                if (!good.TryGetValue(target, out var list))
                    good[target] = list = [];
                return list;
            }

            var goodHmms = new SortedDictionary<string, List<AmrHmm>>(StringComparer.Ordinal);
            foreach (var (key, list) in hmmTargets)
            {
                var current = list;
                for (int criterion = 0; criterion < 2; criterion++)
                {
                    var best = new List<AmrHmm>();
                    foreach (var h in current)
                    {
                        if (best.Any(g => g.Better(h, criterion, Context.Options.ReportAllEqual)))
                            continue;
                        best.RemoveAll(g => h.Better(g, criterion, Context.Options.ReportAllEqual));
                        best.Add(h);
                    }

                    current = best;
                }

                goodHmms[key] = current;
            }

            // PD-741: a near-miss protein hit must be confirmed by the HMM of its family
            if (HmmsSearched)
            {
                foreach (var (key, list) in good)
                {
                    list.RemoveAll(a => a.InFam && a.SProt && !a.Partial && a.Hsp.RelIdentity < 0.98 - AmrFracDelta
                        && a.MatchFamily!.NearestHmmFamily() is { } family
                        && !(goodHmms.TryGetValue(key, out var hmms)
                            && hmms.Any(h => h.TargetId == a.TargetId && ReferenceEquals(h.Family, family))));
                }
            }

            // PD-2783: a BLAST hit at least as specific absorbs the HMM hit
            foreach (var (key, hmms) in goodHmms)
            {
                var alignments = Good(key);
                hmms.RemoveAll(h =>
                {
                    var covering = alignments.FirstOrDefault(a => a.InFam && a.Better(h));
                    if (covering is null)
                        return false;
                    covering.Hmm = h;
                    return true;
                });
            }

            foreach (var (key, list) in good)
            {
                if (goodHmms.TryGetValue(key, out var hmms))
                    list.RemoveAll(a => a.InFam && hmms.Any(h => h.Better(a)));
            }

            foreach (var (key, hmms) in goodHmms)
                Good(key).AddRange(hmms.Select(h => h.Alignment!));

            // PD-2394: fusion proteins
            var result = new List<(string, AmrBlast)>();
            foreach (var (key, list) in good)
            {
                var ordered = list.Order(Comparer<AmrBlast>.Create(ReportOrder)).ToList();
                AmrBlast? previous = null, main = null;
                foreach (var a in ordered)
                {
                    if (!a.InFam || a.FromHmm)
                        continue;
                    if (previous is not null && SameMatch(previous, a))
                    {
                        if (a.Part == previous.Part)
                        {
                            main = null;
                        }
                        else
                        {
                            if (main is null)
                            {
                                main = previous;
                                main.Fusions.Add(main);
                            }

                            main.Fusions.Add(a);
                            a.FusionRedundant = true;
                        }
                    }
                    else
                    {
                        main = null;
                    }

                    previous = a;
                }

                result.AddRange(ordered.Select(a => (key, a)));
            }

            return result;
        }

        private static int CdsStart(AmrBlast a) => a.Loci.Count == 0 ? 0 : a.Loci.Min(l => l.Start);
        private static int CdsStop(AmrBlast a) => a.Loci.Count == 0 ? 0 : a.Loci.Max(l => l.Stop);

        private static int ReportOrder(AmrBlast x, AmrBlast y)
        {
            int c = string.CompareOrdinal(x.TargetId, y.TargetId);
            if (c != 0) return c;
            c = x.Hsp.SStart.CompareTo(y.Hsp.SStart);
            if (c != 0) return c;
            c = x.Hsp.SStop.CompareTo(y.Hsp.SStop);
            if (c != 0) return c;
            c = CdsStart(x).CompareTo(CdsStart(y));
            if (c != 0) return c;
            c = CdsStop(x).CompareTo(CdsStop(y));
            if (c != 0) return c;
            c = string.CompareOrdinal(x.Accession, y.Accession);
            return c != 0 ? c : x.Part.CompareTo(y.Part);
        }

        private static bool SameMatch(AmrBlast a, AmrBlast b)
            => a.TargetId == b.TargetId && a.Hsp.SStart == b.Hsp.SStart && a.Hsp.SStop == b.Hsp.SStop
                && a.Hsp.Strand == b.Hsp.Strand && CdsStart(a) == CdsStart(b) && CdsStop(a) == CdsStop(b)
                && a.Accession == b.Accession;
    }

    private static char StrandSymbol(bool forward) => forward ? '+' : '-';

    /// <summary>BlastAlignment::report: one row per locus, sequence change and mutation.</summary>
    private static IEnumerable<AmrFinderHit> AmrRows(string target, AmrBlast a, bool withContigs, bool translated, bool mutationAll)
    {
        // PD-736, PD-774, PD-780, PD-799
        string proteinName = a.Susceptible?.Name
            ?? (a.IsMutationProt || a.ExactlyMatched(true) || a.Parts >= 2 || a.Accession.Length == 0 ? a.Product : a.MatchFamily!.Name);
        var loci = a.Loci.Count == 0 ? [null] : a.Loci.Select(l => (AmrLocus?)l).ToList();
        var changes = a.SeqChanges.Count == 0 ? [new AmrSeqChange()] : a.SeqChanges;
        foreach (var locus in loci)
        {
            if (a.SProt && translated && locus?.Contig != target)
                continue;
            foreach (var change in changes)
            {
                IReadOnlyList<AmrMutation?> mutations = change.Mutations.Count == 0 ? [null] : [.. change.Mutations];
                foreach (var mutation in mutations)
                {
                    bool isMutation = !change.IsEmpty && mutation is not null && change.Replacement is null;
                    if (mutationAll)
                    {
                        if (!a.IsMutationProt)
                            continue;
                    }
                    else if (a.IsMutationProt && !isMutation)
                    {
                        continue;
                    }

                    yield return AmrRow(a, locus, change, mutation, proteinName, withContigs);
                }
            }
        }
    }

    private static string AmrSubtype(AmrBlast a)
    {
        if (a.IsMutationProt)
            return "POINT";
        return a.IsStrongSusceptible ? "POINT_DISRUPT" : a.FusionSubtype;
    }

    private static AmrFinderHit AmrRow(AmrBlast a, AmrLocus? locus, AmrSeqChange change, AmrMutation? mutation, string proteinName,
        bool withContigs)
    {
        var hmm = a.FusionHmm;
        var hsp = a.Hsp;
        bool hasReference = a.Accession.Length > 0;
        string symbol;
        string name;
        if (a.IsMutationProt)
        {
            (symbol, name) = AmrMutationLabel(change, mutation, a.Gene, proteinName);
        }
        else
        {
            symbol = change.IsEmpty ? a.FusionGeneSymbols : a.Gene + AmrDisruptionDelimiter + change.MutationString();
            name = proteinName;
        }

        return new AmrFinderHit
        {
            ProteinId = a.SProt ? a.TargetId : null,
            ContigId = withContigs ? locus?.Contig ?? a.TargetId : null,
            Start = withContigs ? (locus?.Start ?? hsp.SStart) + 1 : null,
            Stop = withContigs ? locus?.Stop ?? hsp.SStop : null,
            Strand = withContigs ? StrandSymbol(locus?.Forward ?? hsp.Strand != -1) : null,
            ElementSymbol = symbol,
            ElementName = name,
            Scope = a.IsMutationProt || a.FusionReportable >= 2 ? "core" : "plus", // PD-2825
            Type = a.IsMutationProt ? "AMR" : a.FusionType,
            Subtype = AmrSubtype(a),
            Class = a.IsMutationProt ? mutation?.Class ?? string.Empty : a.FusionClass,
            Subclass = a.IsMutationProt ? mutation?.Subclass ?? string.Empty : a.FusionSubclass,
            Method = a.Method(locus),
            TargetLength = a.SProt ? hsp.SLen : hsp.SAbsCoverage / 3,
            ReferenceLength = hasReference ? hsp.QLen : null,
            Coverage = hasReference ? hsp.QRelCoverage * 100.0 : null,
            Identity = hasReference ? hsp.RelIdentity * 100.0 : null,
            AlignmentLength = hasReference ? hsp.SSeq.Length : null,
            ReferenceAccession = hasReference ? a.Accession : null,
            ReferenceName = hasReference ? a.Product : null,
            HmmAccession = a.IsMutationProt ? null : hmm?.Family.HmmAccession, // PD-775
            HmmDescription = a.IsMutationProt ? null : hmm?.Family.Name,
            // --print_node: a non-exact allele match is reported at the gene node
            HierarchyNode = a.Allele && !a.ExactlyMatched(true) ? a.Gene : a.FusionFamilyIds,
        };
    }

    /// <summary>
    /// The AMRFinderPlus classification of precomputed search results, as <c>amr_report</c> and the
    /// ordering of <c>amrfinder</c>: BLAST rules of the family hierarchy, HMM trusted cutoffs, best-hit selection, merging of
    /// translated HSPs (frameshifts), fusion proteins and method names.
    /// </summary>
    /// <param name="database">The AMRFinderPlus database.</param>
    /// <param name="proteinAlignments"><c>blastp</c> HSPs of the target proteins in output order, or null without protein input.</param>
    /// <param name="translatedAlignments"><c>tblastn</c> HSPs against contigs, or null without nucleotide input.</param>
    /// <param name="hmmHits"><c>hmmsearch</c> hits of the target proteins, or null when no HMM search was run.</param>
    /// <param name="options">Options.</param>
    /// <param name="annotation">Locations of the proteins on the contigs; required when both protein and translated alignments are given.</param>
    /// <param name="contigLengths">Contig lengths for the annotated loci.</param>
    /// <exception cref="ArgumentNullException">If <paramref name="database"/> is null.</exception>
    /// <exception cref="ArgumentException">If an alignment, HMM accession or annotation is inconsistent.</exception>
    public static IReadOnlyList<AmrFinderHit> ClassifyAmrHits(AmrFinderDatabase database,
        IEnumerable<AmrAlignment>? proteinAlignments, IEnumerable<AmrAlignment>? translatedAlignments,
        IEnumerable<AmrHmmHit>? hmmHits, AmrFinderOptions? options = null,
        IReadOnlyList<AmrCodingSequence>? annotation = null, IReadOnlyDictionary<string, int>? contigLengths = null)
        => ClassifyAmrReport(database, proteinAlignments, translatedAlignments, hmmHits, options, annotation, contigLengths).Hits;

    /// <summary>
    /// <see cref="ClassifyAmrHits"/> with the options of <c>--organism</c> (point mutations, susceptible proteins, suppression,
    /// <c>--mutation_all</c>), the <c>blastn</c> alignments of the nucleotide references and the contig sequences.
    /// </summary>
    /// <param name="database">The AMRFinderPlus database (with the organism tables when an organism is given).</param>
    /// <param name="proteinAlignments"><c>blastp</c> HSPs of the target proteins, or null.</param>
    /// <param name="translatedAlignments"><c>tblastn</c> HSPs against contigs (including those of <c>AMRProt-susceptible.fa</c>), or null.</param>
    /// <param name="hmmHits"><c>hmmsearch</c> hits, or null.</param>
    /// <param name="options">Options.</param>
    /// <param name="annotation">Locations of the proteins on the contigs.</param>
    /// <param name="contigLengths">Contig lengths for the annotated loci.</param>
    /// <param name="nucleotideAlignments"><c>blastn</c> HSPs of the contigs against the organism's <c>AMR_DNA</c> references, or null.</param>
    /// <param name="contigs">The contig sequences (the disruption gene symbols and the nucleotide mutations need them).</param>
    /// <param name="stxTyperHits">Rows of the StxTyper, appended to the report.</param>
    /// <exception cref="ArgumentNullException">If <paramref name="database"/> is null.</exception>
    /// <exception cref="ArgumentException">If an alignment, HMM accession, organism or annotation is inconsistent.</exception>
    public static AmrFinderReport ClassifyAmrReport(AmrFinderDatabase database,
        IEnumerable<AmrAlignment>? proteinAlignments, IEnumerable<AmrAlignment>? translatedAlignments,
        IEnumerable<AmrHmmHit>? hmmHits, AmrFinderOptions? options = null,
        IReadOnlyList<AmrCodingSequence>? annotation = null, IReadOnlyDictionary<string, int>? contigLengths = null,
        IEnumerable<AmrAlignment>? nucleotideAlignments = null, IReadOnlyList<(string Id, string Sequence)>? contigs = null,
        IEnumerable<AmrFinderHit>? stxTyperHits = null)
    {
        ArgumentNullException.ThrowIfNull(database);
        options ??= new AmrFinderOptions();
        ValidateAmrOptions(options);
        string? organism = ResolveAmrOrganism(options, database.Organisms);
        bool translated = translatedAlignments is not null;
        if (translated && proteinAlignments is not null && annotation is null)
            throw new ArgumentException("Protein and nucleotide input together need the annotation of the proteins.", nameof(annotation));

        double identity = options.MinIdentity ?? AmrDefaultIdentity;
        var context = new AmrContext
        {
            Database = database,
            Options = options,
            DefaultComplete = new AmrRule(identity, AmrCompleteCoverage),
            DefaultPartial = new AmrRule(identity, options.MinPartialCoverage),
            Organism = organism is null ? null : AmrOrganismState.Create(database.Organisms!, organism, !options.ReportCommon),
        };
        var batch = new AmrBatch { Context = context, HmmsSearched = hmmHits is not null };
        if (proteinAlignments is not null)
            batch.Proteins.AddRange(proteinAlignments.Select(a => batch.Create(a, sProt: true)));
        if (hmmHits is not null)
        {
            foreach (var hit in hmmHits)
                batch.AddHmm(hit);
        }

        if (translatedAlignments is not null)
            batch.Translated.AddRange(translatedAlignments.Select(a => batch.Create(a, sProt: false)));

        bool withContigs = translated || annotation is not null;
        int reportableMin = options.Plus ? 1 : 2;
        var reports = new List<(string Target, AmrBlast Alignment)>();
        foreach (var (target, a) in batch.Process(proteinAlignments is null ? null : annotation,
            contigLengths ?? new Dictionary<string, int>(), translated))
        {
            // BlastAlignment::getTargetReports
            if (a.SeqChanges.Count > 0
                || (a.FusionReportable >= reportableMin && !(context.Organism?.Suppress.Contains(a.Accession) ?? false) && !a.FusionRedundant))
                reports.Add((target, a));
        }

        var rows = new List<AmrFinderHit>();
        var mutationRows = new List<AmrFinderHit>();
        foreach (var (target, a) in reports)
        {
            rows.AddRange(AmrRows(target, a, withContigs, translated, mutationAll: false));
            if (options.MutationAll && context.Organism is not null)
                mutationRows.AddRange(AmrRows(target, a, withContigs, translated, mutationAll: true));
        }

        if (nucleotideAlignments is not null && context.Organism?.Nucleotides is { } references)
        {
            var dna = DnaMutations(context.Organism, references, nucleotideAlignments, options.MutationAll);
            rows.AddRange(dna.Rows);
            mutationRows.AddRange(dna.AllMutations);
        }

        if (stxTyperHits is not null)
            rows.AddRange(stxTyperHits);

        bool nucleotide = translated;
        return new AmrFinderReport(PostprocessAmrRows(rows, withContigs, nucleotide, database, contigs, options.TranslationTable),
            PostprocessAmrRows(mutationRows, withContigs, nucleotide, database, contigs, options.TranslationTable));
    }

    // postprocessOutput of amrfinder.cpp: gene symbols of the disruptions and deredundify for nucleotide input, then sort and uniq.
    private static List<AmrFinderHit> PostprocessAmrRows(List<AmrFinderHit> rows, bool withContigs, bool nucleotide,
        AmrFinderDatabase database, IReadOnlyList<(string Id, string Sequence)>? contigs, int translationTable)
    {
        if (nucleotide)
        {
            rows = AmrDisruptionSymbols(rows, database, contigs, translationTable);
            rows = DeredundifyAmrRows(rows);
        }

        return SortAmrRows(rows, withContigs);
    }

    // TextTable::sort of amrfinder: contig, start, stop, strand, protein, symbol, then every column (numbers numerically),
    // followed by the removal of identical rows.
    private static List<AmrFinderHit> SortAmrRows(List<AmrFinderHit> rows, bool withContigs)
    {
        var keyed = rows.Select(r => (Row: r, Fields: AmrReportFields(r, withContigs))).ToList();
        int columns = withContigs ? 22 : 18;
        int shift = withContigs ? 4 : 0;
        bool[] numeric = new bool[columns];
        if (withContigs)
            numeric[2] = numeric[3] = true;
        for (int i = 9 + shift; i <= 13 + shift; i++)
            numeric[i] = true;

        int Compare(List<string> x, List<string> y, int column)
        {
            if (!numeric[column])
                return Math.Sign(string.CompareOrdinal(x[column], y[column]));
            double a = x[column] == "NA" ? 0 : double.Parse(x[column], System.Globalization.CultureInfo.InvariantCulture);
            double b = y[column] == "NA" ? 0 : double.Parse(y[column], System.Globalization.CultureInfo.InvariantCulture);
            return a.CompareTo(b);
        }

        int[] keys = withContigs ? [1, 2, 3, 4, 0, 5] : [0, 1];
        var order = keys.Concat(Enumerable.Range(0, columns)).ToArray();
        var sorted = keyed.Order(Comparer<(AmrFinderHit Row, List<string> Fields)>.Create((x, y) =>
        {
            foreach (int column in order)
            {
                int c = Compare(x.Fields, y.Fields, column);
                if (c != 0)
                    return c;
            }

            return 0;
        })).ToList();

        var result = new List<AmrFinderHit>(sorted.Count);
        for (int i = 0; i < sorted.Count; i++)
        {
            if (i > 0 && sorted[i].Fields.SequenceEqual(sorted[i - 1].Fields)
                && sorted[i].Row.HierarchyNode == sorted[i - 1].Row.HierarchyNode)
                continue;
            result.Add(sorted[i].Row);
        }

        return result;
    }

    private static void ValidateAmrOptions(AmrFinderOptions options)
    {
        if (options.MinIdentity is { } identity && !(identity >= 0 && identity <= 1))
            throw new ArgumentOutOfRangeException(nameof(options), identity, "The minimum identity must be in [0, 1].");
        if (!(options.MinPartialCoverage >= 0 && options.MinPartialCoverage <= AmrCompleteCoverage))
            throw new ArgumentOutOfRangeException(nameof(options), options.MinPartialCoverage, "The minimum coverage must be in [0, 0.9].");
    }
}
