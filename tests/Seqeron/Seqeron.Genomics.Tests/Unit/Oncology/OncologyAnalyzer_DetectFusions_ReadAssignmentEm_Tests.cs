// ONCO-FUSION-001 — STAR-Fusion read-assignment EM (PerlLib/FusionEM.pm via EM_assign_reads_and_penalize_multimaps) and
// remove_minor_nonref_isoforms (A1-7). Expected values were produced by running the ORIGINAL Perl (perl 5.38.2, PERL_HASH_SEED=0): the real
// FusionEM.pm and the subs EM_assign_reads_and_penalize_multimaps, remove_minor_nonref_isoforms, merge_neighboring_nonref_splice,
// remove_fusions_with_insufficient_support, score_fusion, select_highest_scoring_fusion_per_breakpoint, sort_fusions of
// util/STAR-Fusion.filter in driver order, then the blast_filter.pl loop and promiscuity_filter.pl subs reading est_J/est_S, and
// incorporate_FFPM_into_final_report.pl (compute_FFPM on est_J/est_S). Inputs are random (seeded); some runs include shared reads,
// "/1" "/2" suffixed junction reads, three EM iteration counts (up to 40+ rounds).
// Runs where the Perl promiscuity filter dies with "Illegal division by zero" (a promiscuous gene whose partners all have est_J + est_S = 0)
// are listed with the expected value DIED: the C# code must not throw there (the division yields NaN and the pair is kept).

using Candidate = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionCandidate;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_DetectFusions_ReadAssignmentEm_Tests
{
    private sealed record PerlSet(
        (string Gene, string Chr, long Lend, long Rend)[] Spans,
        string[] Pairs,
        (string Name, bool NonRef, string Left, string Right, bool? Ldas, string[] Junction, string[] Spanning)[] Candidates);

    private static readonly PerlSet[] Sets =
    {
        new PerlSet(new (string, string, long, long)[] { ("A", "chr1", 100, 400), ("B", "chr1", 1000, 1800), ("C", "chr1", 100, 200), ("D", "chr1", 400, 1200), ("E", "chr1", 1000, 1300), ("F", "chr1", 400, 500), ("G", "chr1", 1000, 1100), ("H", "chr1", 1000, 1100) }, new[] { "C--E", "H--E" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("D--B", false, "chr1:300:+", "chr3:505:+", null, Array.Empty<string>(), new[] { "r5", "r7", "r9" }),
            ("H--A", false, "chr2:300:-", "chr3:509:-", false, new[] { "r10", "r13" }, new[] { "r7" }),
            ("C--D", false, "chr1:300:+", "chr3:500:-", false, new[] { "r4", "r11/2" }, new[] { "r10", "r5", "r2" }),
            ("C--E", false, "chr1:104:+", "chr3:505:-", null, new[] { "r13/2", "r11/1", "r9/1", "r12/1", "r8" }, new[] { "r2", "r0", "r3" }),
            ("H--D", false, "chr1:110:-", "chr3:900:-", true, new[] { "r13/1", "r4", "r5" }, new[] { "r3" }),
            ("G--B", true, "chr2:104:-", "chr3:503:+", true, new[] { "r11/2", "r10", "r5/2" }, new[] { "r12", "r2", "r13" }),
            ("E--F", true, "chr2:107:+", "chr3:503:+", false, Array.Empty<string>(), new[] { "r5", "r1", "r3" }),
            ("E--G", true, "chr1:300:+", "chr3:900:+", true, new[] { "r3/2", "r2" }, Array.Empty<string>()),
            ("H--B", true, "chr1:104:+", "chr3:505:+", null, new[] { "r6/2", "r4", "r2/2" }, new[] { "r8" }),
            ("F--E", false, "chr1:107:+", "chr3:503:+", false, new[] { "r0/2", "r5/1", "r11" }, new[] { "r4", "r6" }),
            ("F--G", true, "chr1:300:+", "chr3:503:-", null, Array.Empty<string>(), Array.Empty<string>()),
            ("B--G", true, "chr1:107:-", "chr3:505:-", false, new[] { "r4", "r10" }, new[] { "r6" }),
            ("F--A", true, "chr1:104:+", "chr3:500:-", false, new[] { "r4", "r3", "r5/2", "r6" }, new[] { "r2", "r1", "r12", "r9" }),
            ("C--D", true, "chr1:102:-", "chr3:505:-", false, new[] { "r2/1", "r7" }, Array.Empty<string>()),
            ("D--H", true, "chr1:104:+", "chr3:509:-", false, new[] { "r10", "r5", "r1/1", "r11", "r3/2" }, Array.Empty<string>()),
            ("D--A", true, "chr1:100:+", "chr3:505:+", null, new[] { "r11/1", "r7/2", "r3/1", "r13", "r5/2" }, Array.Empty<string>()),
            ("B--D", false, "chr1:104:+", "chr3:503:+", null, new[] { "r5", "r1/2", "r13", "r3" }, new[] { "r8", "r4", "r11" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr1", 1000, 1100), ("B", "chr1", 100, 200), ("C", "chr1", 200, 1000), ("D", "chr1", 200, 1000), ("E", "chr1", 100, 200), ("F", "chr1", 400, 700), ("G", "chr1", 1000, 1100), ("H", "chr1", 100, 200) }, new[] { "C--A", "E--C", "G--A", "G--B", "G--C", "G--E", "H--D" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("G--D", true, "chr1:300:+", "chr3:505:-", null, new[] { "r11", "r3" }, Array.Empty<string>()),
            ("C--B", true, "chr1:107:-", "chr3:509:+", true, new[] { "r1", "r9/1" }, new[] { "r12", "r2" }),
            ("G--E", false, "chr2:104:-", "chr3:900:-", false, new[] { "r0", "r11", "r10/2" }, new[] { "r2", "r7" }),
            ("F--G", true, "chr1:102:+", "chr3:900:-", null, Array.Empty<string>(), new[] { "r0", "r10", "r7", "r6" }),
            ("E--A", true, "chr1:100:+", "chr3:500:+", true, new[] { "r7", "r0", "r6/2", "r3/2", "r1/1" }, new[] { "r5", "r10" }),
            ("A--D", false, "chr2:100:+", "chr3:505:-", false, new[] { "r12", "r9/1", "r2", "r10/1" }, new[] { "r0", "r13", "r6" }),
            ("E--D", true, "chr1:110:-", "chr3:509:+", null, new[] { "r2", "r0/2", "r5/1" }, new[] { "r13", "r4" }),
            ("A--H", true, "chr1:110:+", "chr3:503:-", false, new[] { "r0/1", "r3/1", "r1/1", "r5/2", "r9/2" }, new[] { "r6", "r2" }),
            ("H--G", true, "chr1:300:+", "chr3:900:+", null, new[] { "r5", "r8/1" }, Array.Empty<string>()),
            ("G--A", true, "chr1:107:-", "chr3:500:+", null, new[] { "r12", "r0", "r5/1", "r13/1" }, new[] { "r10", "r7", "r1", "r2" }),
            ("D--E", true, "chr1:300:+", "chr3:500:+", null, new[] { "r5", "r11/1", "r9", "r0", "r3" }, Array.Empty<string>()),
            ("G--F", false, "chr1:110:+", "chr3:509:-", null, Array.Empty<string>(), new[] { "r4" }),
            ("H--C", false, "chr2:300:+", "chr3:900:-", null, new[] { "r12", "r11/1", "r5/2" }, new[] { "r2", "r8", "r13", "r1" }),
            ("F--B", true, "chr1:110:-", "chr3:900:-", null, new[] { "r11", "r2/1", "r6/2", "r5" }, new[] { "r4" }),
            ("E--B", true, "chr1:110:+", "chr3:505:+", true, Array.Empty<string>(), Array.Empty<string>()),
            ("F--D", false, "chr1:107:+", "chr3:509:+", true, new[] { "r12/2", "r2/2", "r5/1", "r10", "r11/2" }, Array.Empty<string>()),
            ("F--D", true, "chr1:107:+", "chr3:505:+", false, new[] { "r8", "r2/1", "r4/1" }, Array.Empty<string>()),
            ("G--D", true, "chr1:100:+", "chr3:505:-", false, new[] { "r9", "r4/2" }, Array.Empty<string>()),
            ("A--D", true, "chr1:100:+", "chr3:505:+", null, new[] { "r2/2", "r9" }, new[] { "r1", "r4" }),
            ("F--H", false, "chr1:104:+", "chr3:505:-", false, new[] { "r8", "r10/1", "r6/2", "r9/2", "r4" }, new[] { "r7", "r0" }),
            ("B--G", false, "chr1:300:-", "chr3:505:+", false, new[] { "r2", "r12/1", "r7", "r3/1", "r0" }, new[] { "r6", "r10", "r4" }),
            ("H--E", true, "chr2:102:-", "chr3:503:+", null, new[] { "r2/1", "r5" }, new[] { "r12", "r1" }),
            ("F--B", true, "chr2:100:-", "chr3:900:-", true, new[] { "r6/1", "r0/1" }, Array.Empty<string>()),
            ("B--C", true, "chr2:107:+", "chr3:503:-", true, new[] { "r4/1", "r10", "r3/2", "r2" }, new[] { "r1", "r9", "r12" }),
            ("E--B", true, "chr1:107:+", "chr3:500:-", true, new[] { "r10", "r3", "r7" }, Array.Empty<string>()),
            ("C--E", true, "chr1:102:-", "chr3:500:-", null, new[] { "r12/1", "r2/2", "r8/2" }, new[] { "r7", "r1", "r6" }),
            ("B--E", true, "chr1:102:+", "chr3:503:+", true, new[] { "r4", "r2/2" }, new[] { "r13", "r8", "r1" }),
            ("C--D", true, "chr1:104:-", "chr3:509:-", null, new[] { "r8/2", "r6" }, new[] { "r1", "r11", "r7" }),
            ("E--B", true, "chr1:104:+", "chr3:900:+", null, Array.Empty<string>(), Array.Empty<string>())
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 200, 1000), ("B", "chr1", 400, 700), ("C", "chr1", 1000, 1300), ("D", "chr1", 400, 700), ("E", "chr2", 100, 400), ("F", "chr1", 1000, 1100), ("G", "chr1", 150, 250), ("H", "chr2", 400, 500) }, new[] { "B--F", "C--H", "E--A" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("D--H", true, "chr1:300:+", "chr3:509:-", false, new[] { "r6", "r12/2" }, new[] { "r0", "r2", "r10", "r13" }),
            ("B--F", false, "chr1:104:-", "chr3:900:-", false, new[] { "r8", "r0", "r7", "r9", "r4/2" }, Array.Empty<string>()),
            ("H--C", true, "chr2:104:+", "chr3:505:+", false, new[] { "r10", "r0/1", "r8/2", "r1", "r3/2" }, new[] { "r6", "r9" }),
            ("F--E", true, "chr1:102:+", "chr3:505:-", false, new[] { "r3/1", "r4" }, new[] { "r6", "r5", "r13", "r10" }),
            ("A--F", true, "chr1:102:-", "chr3:503:+", true, new[] { "r4" }, new[] { "r12", "r9", "r2" }),
            ("C--D", true, "chr2:110:+", "chr3:500:-", true, new[] { "r5", "r6/1", "r9/2", "r11", "r8/1" }, new[] { "r13", "r1", "r4" }),
            ("H--D", false, "chr1:104:-", "chr3:505:-", false, new[] { "r6/2" }, Array.Empty<string>()),
            ("B--F", false, "chr1:300:-", "chr3:900:-", true, Array.Empty<string>(), new[] { "r4", "r11", "r8", "r10" }),
            ("B--F", true, "chr1:110:+", "chr3:505:-", false, Array.Empty<string>(), new[] { "r13", "r0", "r5" }),
            ("E--B", false, "chr2:102:-", "chr3:500:+", null, Array.Empty<string>(), new[] { "r1", "r6", "r13", "r3" }),
            ("F--C", true, "chr1:300:-", "chr3:500:+", false, new[] { "r5/2", "r10" }, Array.Empty<string>()),
            ("G--H", false, "chr1:300:-", "chr3:900:-", null, new[] { "r0/2", "r4", "r10" }, new[] { "r6", "r1", "r5", "r11" }),
            ("B--G", true, "chr1:107:-", "chr3:500:-", null, new[] { "r1", "r7" }, Array.Empty<string>()),
            ("G--C", false, "chr1:300:+", "chr3:503:-", false, Array.Empty<string>(), Array.Empty<string>()),
            ("C--H", true, "chr1:102:-", "chr3:500:+", false, Array.Empty<string>(), new[] { "r5" }),
            ("E--F", false, "chr2:107:-", "chr3:900:+", false, new[] { "r13", "r12/1", "r2" }, new[] { "r3", "r0" }),
            ("G--B", true, "chr1:107:-", "chr3:503:-", true, Array.Empty<string>(), new[] { "r4", "r13", "r3" }),
            ("E--H", false, "chr1:300:+", "chr3:500:+", null, new[] { "r0" }, new[] { "r12", "r13", "r6", "r9" }),
            ("H--C", true, "chr1:100:-", "chr3:900:+", null, new[] { "r10", "r3/2", "r9/1", "r13/1" }, Array.Empty<string>()),
            ("C--G", false, "chr2:104:+", "chr3:500:+", false, new[] { "r11/1", "r12", "r2/2", "r1" }, new[] { "r7", "r13" }),
            ("G--H", true, "chr1:100:+", "chr3:500:-", true, new[] { "r13", "r6/2", "r7/2", "r5", "r1/1" }, new[] { "r11", "r0", "r3", "r12" }),
            ("F--B", true, "chr2:100:-", "chr3:503:+", null, new[] { "r6/1", "r4/2", "r3" }, new[] { "r11", "r0" }),
            ("C--G", false, "chr1:110:-", "chr3:500:+", false, new[] { "r4/1", "r10", "r11/1", "r7/1", "r1" }, new[] { "r0", "r9" }),
            ("F--G", true, "chr2:300:+", "chr3:509:-", true, new[] { "r10/1", "r8/1" }, Array.Empty<string>()),
            ("D--B", true, "chr1:104:-", "chr3:900:+", false, new[] { "r5", "r12", "r10/1", "r3/1" }, new[] { "r11", "r0", "r9", "r8" }),
            ("D--H", false, "chr2:102:-", "chr3:500:+", null, new[] { "r6" }, Array.Empty<string>()),
            ("F--C", true, "chr1:110:+", "chr3:503:+", null, new[] { "r6", "r1/2", "r7/2", "r4/2", "r8" }, Array.Empty<string>()),
            ("G--D", true, "chr1:104:-", "chr3:900:-", true, new[] { "r9", "r11", "r6" }, new[] { "r3", "r7", "r12" }),
            ("E--D", true, "chr2:100:-", "chr3:500:+", false, new[] { "r7/2", "r8/2" }, Array.Empty<string>())
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 1000, 1300), ("B", "chr1", 1000, 1300), ("C", "chr2", 200, 1000), ("D", "chr1", 200, 1000), ("E", "chr1", 1000, 1100), ("F", "chr1", 400, 1200), ("G", "chr1", 1000, 1100), ("H", "chr1", 1000, 1300) }, new[] { "A--E", "A--G", "F--B" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("D--G", false, "chr1:104:+", "chr3:505:+", false, new[] { "r9" }, Array.Empty<string>()),
            ("D--H", true, "chr1:110:+", "chr3:503:+", true, new[] { "r11", "r2/2", "r12/1", "r1", "r3/2" }, new[] { "r8" }),
            ("E--H", true, "chr1:110:+", "chr3:900:-", null, Array.Empty<string>(), Array.Empty<string>()),
            ("A--E", true, "chr2:110:-", "chr3:503:-", true, new[] { "r4", "r9/2" }, Array.Empty<string>()),
            ("A--F", true, "chr1:102:+", "chr3:900:-", false, new[] { "r4/1", "r2/1" }, Array.Empty<string>()),
            ("G--H", false, "chr2:107:+", "chr3:505:-", true, new[] { "r8/2", "r10/1", "r11", "r7/2" }, Array.Empty<string>()),
            ("G--B", true, "chr1:104:+", "chr3:509:+", null, new[] { "r1/1", "r5", "r12" }, new[] { "r7", "r9", "r4", "r6" }),
            ("G--E", false, "chr2:100:+", "chr3:509:+", false, new[] { "r12/2", "r1" }, Array.Empty<string>()),
            ("D--G", false, "chr1:107:+", "chr3:900:-", null, Array.Empty<string>(), Array.Empty<string>()),
            ("C--H", true, "chr2:100:-", "chr3:503:+", true, Array.Empty<string>(), new[] { "r10", "r4", "r2" }),
            ("B--C", false, "chr1:107:-", "chr3:505:+", false, new[] { "r12/1" }, new[] { "r3" }),
            ("G--A", false, "chr1:300:+", "chr3:500:+", false, new[] { "r8/2", "r10", "r2/2" }, Array.Empty<string>()),
            ("F--A", true, "chr1:104:+", "chr3:900:+", true, new[] { "r11", "r5", "r2/1", "r10" }, new[] { "r7", "r13", "r12", "r4" }),
            ("H--G", true, "chr2:100:-", "chr3:505:+", true, new[] { "r13", "r10/2" }, Array.Empty<string>()),
            ("D--F", false, "chr2:107:+", "chr3:505:-", false, new[] { "r8", "r13", "r10", "r5", "r7" }, Array.Empty<string>()),
            ("B--H", true, "chr1:300:-", "chr3:900:-", false, new[] { "r8/2", "r12", "r1", "r11/1" }, Array.Empty<string>()),
            ("G--B", true, "chr1:110:+", "chr3:900:+", false, new[] { "r2", "r13", "r12/2", "r5", "r8/2" }, new[] { "r3", "r6", "r4" }),
            ("H--D", true, "chr2:104:+", "chr3:503:-", null, Array.Empty<string>(), new[] { "r2", "r1", "r3", "r8" }),
            ("F--C", true, "chr1:100:+", "chr3:503:+", false, new[] { "r3/1", "r6/2", "r4/2", "r1", "r11" }, new[] { "r2", "r12", "r7", "r9" }),
            ("G--C", true, "chr1:100:+", "chr3:503:+", null, new[] { "r0" }, new[] { "r13" }),
            ("E--C", false, "chr1:100:-", "chr3:500:-", null, new[] { "r1/2", "r6/2", "r13/2", "r11/1", "r9/2" }, new[] { "r4", "r2", "r10" }),
            ("B--G", false, "chr1:110:-", "chr3:900:-", true, new[] { "r9", "r3", "r1" }, new[] { "r11", "r5", "r4" }),
            ("C--E", true, "chr1:107:-", "chr3:505:+", true, new[] { "r5", "r3/1", "r1" }, new[] { "r6" }),
            ("H--A", false, "chr2:107:+", "chr3:500:+", true, new[] { "r11/2", "r1/1" }, new[] { "r5" }),
            ("E--B", false, "chr2:110:+", "chr3:509:+", true, Array.Empty<string>(), new[] { "r6" }),
            ("H--D", false, "chr1:107:-", "chr3:505:+", null, new[] { "r4/2", "r0/2", "r2/1", "r12/2" }, new[] { "r1", "r10" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 400, 1200), ("B", "chr2", 400, 700), ("C", "chr1", 100, 200), ("D", "chr1", 400, 700), ("E", "chr1", 200, 300), ("F", "chr2", 1000, 1800), ("G", "chr2", 100, 400), ("H", "chr1", 100, 200) }, new[] { "B--F", "C--A", "C--H", "D--G", "E--B", "F--A", "F--D", "F--H", "H--C" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("B--H", true, "chr1:104:+", "chr3:900:+", true, new[] { "r12/2", "r0", "r13/2", "r1" }, Array.Empty<string>()),
            ("G--C", false, "chr1:107:+", "chr3:503:+", false, new[] { "r13/2", "r3/1" }, Array.Empty<string>()),
            ("C--D", true, "chr1:110:-", "chr3:509:+", true, Array.Empty<string>(), new[] { "r8" }),
            ("A--C", true, "chr1:104:-", "chr3:500:+", false, new[] { "r2/1", "r1", "r3" }, new[] { "r10" }),
            ("E--H", false, "chr1:110:-", "chr3:503:+", false, new[] { "r4/2", "r1/1", "r3" }, Array.Empty<string>()),
            ("B--E", true, "chr1:104:+", "chr3:503:-", null, Array.Empty<string>(), Array.Empty<string>()),
            ("B--D", true, "chr1:102:-", "chr3:503:+", null, Array.Empty<string>(), new[] { "r0", "r3", "r6" }),
            ("F--E", false, "chr1:107:-", "chr3:500:+", false, Array.Empty<string>(), new[] { "r8" }),
            ("C--F", true, "chr1:100:-", "chr3:505:-", true, new[] { "r3/2", "r5/2" }, new[] { "r12", "r4", "r10" }),
            ("G--D", false, "chr1:100:+", "chr3:900:+", true, new[] { "r11" }, Array.Empty<string>()),
            ("A--C", true, "chr2:100:-", "chr3:509:-", null, new[] { "r8/2", "r13" }, new[] { "r12" }),
            ("D--A", true, "chr1:107:-", "chr3:503:-", true, new[] { "r1" }, Array.Empty<string>()),
            ("E--G", true, "chr1:104:+", "chr3:509:+", false, new[] { "r4", "r9", "r13", "r8", "r7" }, new[] { "r0", "r3", "r12" }),
            ("A--C", true, "chr1:110:+", "chr3:900:-", false, new[] { "r13" }, new[] { "r4", "r0", "r1" }),
            ("A--D", true, "chr1:110:-", "chr3:503:-", false, new[] { "r11" }, new[] { "r9", "r1", "r2" }),
            ("G--A", true, "chr2:300:-", "chr3:503:-", null, new[] { "r1", "r2", "r6/2", "r4", "r0" }, new[] { "r11", "r3" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 1000, 1100), ("B", "chr1", 150, 250), ("C", "chr1", 200, 300), ("D", "chr1", 1000, 1100), ("E", "chr1", 150, 250), ("F", "chr1", 200, 300), ("G", "chr2", 1000, 1300), ("H", "chr1", 200, 500) }, new[] { "A--E", "A--F", "B--A", "C--B", "D--A", "G--C", "H--C" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("H--G", true, "chr2:110:-", "chr3:505:-", true, new[] { "r4/1", "r0" }, Array.Empty<string>()),
            ("A--C", false, "chr1:300:-", "chr3:509:+", false, new[] { "r6", "r12/2", "r7/1", "r10", "r8/2" }, Array.Empty<string>()),
            ("A--C", false, "chr1:104:+", "chr3:503:+", null, Array.Empty<string>(), new[] { "r6", "r0", "r1", "r3" }),
            ("H--B", true, "chr1:102:-", "chr3:505:-", true, new[] { "r9/1", "r5/1" }, Array.Empty<string>()),
            ("H--A", false, "chr1:102:+", "chr3:503:-", null, new[] { "r9", "r12", "r7/1" }, new[] { "r4", "r0" }),
            ("F--G", true, "chr2:100:-", "chr3:509:-", true, new[] { "r2", "r13/1", "r0/2" }, Array.Empty<string>()),
            ("B--E", true, "chr1:100:-", "chr3:509:+", false, new[] { "r4/2", "r2" }, new[] { "r10", "r7" }),
            ("D--G", true, "chr1:102:+", "chr3:505:-", null, new[] { "r7/2", "r10/2" }, new[] { "r11", "r8" }),
            ("G--A", false, "chr1:110:-", "chr3:900:+", null, new[] { "r0", "r13" }, new[] { "r9", "r12" }),
            ("B--F", false, "chr1:110:-", "chr3:503:-", true, new[] { "r1/2", "r0/2" }, new[] { "r4", "r11", "r12" }),
            ("A--H", true, "chr1:300:+", "chr3:509:-", null, new[] { "r11/2" }, Array.Empty<string>()),
            ("B--A", true, "chr2:104:+", "chr3:900:-", null, new[] { "r2", "r11", "r12" }, new[] { "r3", "r7", "r10" }),
            ("E--F", false, "chr1:100:-", "chr3:900:+", null, new[] { "r4", "r13", "r3/2", "r0", "r7" }, Array.Empty<string>()),
            ("F--C", true, "chr1:107:+", "chr3:505:+", true, new[] { "r11", "r8", "r1", "r2/1", "r10" }, new[] { "r3", "r12", "r6" }),
            ("D--C", false, "chr1:100:-", "chr3:509:-", false, new[] { "r4/2", "r5", "r11/2" }, Array.Empty<string>()),
            ("F--A", true, "chr1:100:+", "chr3:509:-", false, new[] { "r13", "r2", "r8", "r1/1", "r3" }, new[] { "r0", "r9" }),
            ("C--B", true, "chr1:100:+", "chr3:505:+", false, Array.Empty<string>(), Array.Empty<string>()),
            ("E--B", true, "chr1:110:-", "chr3:505:-", null, new[] { "r0", "r13" }, Array.Empty<string>()),
            ("F--C", false, "chr1:102:-", "chr3:509:-", null, Array.Empty<string>(), Array.Empty<string>()),
            ("E--G", false, "chr1:107:-", "chr3:503:+", null, new[] { "r0", "r5" }, new[] { "r9", "r1", "r8", "r7" }),
            ("F--G", true, "chr2:107:+", "chr3:509:-", true, new[] { "r2/2", "r7/1" }, new[] { "r12", "r11" }),
            ("B--E", false, "chr1:100:-", "chr3:900:+", null, new[] { "r2", "r0/2", "r13", "r3/1" }, new[] { "r7", "r5", "r4" }),
            ("F--C", true, "chr1:107:+", "chr3:500:+", null, new[] { "r4/2", "r8", "r12", "r11", "r5/2" }, new[] { "r2" }),
            ("C--H", false, "chr1:300:-", "chr3:509:-", false, new[] { "r5/1", "r8", "r12", "r3" }, new[] { "r2" }),
            ("C--B", false, "chr1:110:-", "chr3:509:-", false, new[] { "r6/2", "r9", "r2" }, new[] { "r11", "r4" }),
            ("D--B", false, "chr1:102:-", "chr3:509:+", true, new[] { "r7/1" }, new[] { "r5", "r10", "r11" }),
            ("H--F", false, "chr1:300:+", "chr3:900:-", true, new[] { "r10", "r8" }, Array.Empty<string>()),
            ("D--A", false, "chr1:300:+", "chr3:503:-", null, new[] { "r1", "r12", "r0/1", "r5/2" }, new[] { "r11", "r9", "r10", "r7" }),
            ("D--G", false, "chr1:102:-", "chr3:900:-", null, new[] { "r7/1", "r11", "r5", "r0", "r3" }, new[] { "r8" }),
            ("C--H", false, "chr1:102:-", "chr3:505:-", null, new[] { "r9", "r4" }, new[] { "r2", "r13" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr1", 1000, 1300), ("B", "chr1", 200, 500), ("C", "chr1", 100, 400), ("D", "chr2", 400, 700), ("E", "chr2", 100, 400), ("F", "chr1", 1000, 1100), ("G", "chr1", 400, 700), ("H", "chr2", 1000, 1300) }, new[] { "D--H", "E--G", "H--A", "H--G" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("A--G", true, "chr2:104:-", "chr3:505:+", true, new[] { "r7", "r13", "r2/2", "r0/2", "r8/2" }, new[] { "r4", "r5", "r1" }),
            ("E--C", true, "chr2:110:+", "chr3:505:-", false, new[] { "r10", "r3", "r13", "r12/1", "r9/1" }, new[] { "r5", "r6", "r8", "r7" }),
            ("G--A", true, "chr1:107:-", "chr3:500:+", false, new[] { "r13", "r5/2", "r0/2", "r2", "r10" }, new[] { "r6", "r11" }),
            ("F--B", false, "chr1:107:+", "chr3:503:-", false, new[] { "r10", "r2" }, Array.Empty<string>()),
            ("H--F", false, "chr1:100:-", "chr3:503:-", false, new[] { "r4", "r13/1", "r10/1", "r5" }, new[] { "r0", "r6", "r9" }),
            ("A--H", false, "chr2:104:+", "chr3:509:+", false, new[] { "r3", "r11/2", "r10/1", "r9/2", "r8" }, new[] { "r13", "r2", "r6", "r5" }),
            ("G--H", true, "chr1:102:+", "chr3:505:+", false, new[] { "r3", "r1", "r8", "r12/2" }, new[] { "r0" }),
            ("B--G", true, "chr1:102:+", "chr3:509:+", true, new[] { "r1", "r13/2" }, Array.Empty<string>()),
            ("F--H", true, "chr1:102:-", "chr3:503:-", false, new[] { "r10", "r2", "r4/2", "r11/2" }, Array.Empty<string>()),
            ("G--E", true, "chr1:100:+", "chr3:505:-", false, new[] { "r1/1", "r12/1", "r11/2", "r8/1", "r3/2" }, Array.Empty<string>()),
            ("H--F", true, "chr1:100:+", "chr3:503:+", null, new[] { "r6/2", "r9", "r12/1", "r3", "r13/1" }, new[] { "r0", "r1", "r2" }),
            ("A--E", true, "chr1:104:+", "chr3:900:-", true, new[] { "r9/1", "r10", "r3/2", "r4/2", "r5/1" }, new[] { "r12", "r8" }),
            ("H--E", false, "chr1:100:+", "chr3:505:+", false, new[] { "r12/1", "r5", "r3", "r13/1" }, new[] { "r9", "r11" }),
            ("G--B", false, "chr2:100:+", "chr3:509:+", true, Array.Empty<string>(), new[] { "r11", "r12" }),
            ("H--D", true, "chr2:107:-", "chr3:509:+", false, new[] { "r4", "r2", "r6/2", "r12/2" }, new[] { "r3", "r5" }),
            ("F--B", false, "chr2:107:-", "chr3:900:-", null, new[] { "r5", "r2/1" }, new[] { "r10", "r3" }),
            ("H--B", true, "chr2:110:+", "chr3:505:-", null, new[] { "r2", "r10", "r6/1", "r11" }, Array.Empty<string>()),
            ("D--C", false, "chr1:300:-", "chr3:509:+", false, new[] { "r10", "r0/2", "r11/2", "r3/2", "r5" }, Array.Empty<string>()),
            ("H--G", false, "chr1:102:+", "chr3:900:-", false, Array.Empty<string>(), Array.Empty<string>()),
            ("D--E", true, "chr1:107:+", "chr3:509:-", true, new[] { "r10/1", "r0/1" }, new[] { "r7" }),
            ("B--C", true, "chr1:104:+", "chr3:500:+", false, Array.Empty<string>(), new[] { "r7" }),
            ("E--G", true, "chr1:100:+", "chr3:503:-", false, new[] { "r6/1", "r8/1", "r11/1", "r12/1", "r2" }, new[] { "r9", "r4" }),
            ("A--F", false, "chr2:107:-", "chr3:500:-", null, new[] { "r4/1", "r2", "r11/2", "r12/2", "r7/2" }, new[] { "r8" }),
            ("C--B", true, "chr2:104:+", "chr3:505:+", false, Array.Empty<string>(), Array.Empty<string>()),
            ("A--G", true, "chr2:100:+", "chr3:505:+", true, new[] { "r1", "r0/2", "r12", "r13" }, new[] { "r11", "r3", "r6", "r4" }),
            ("C--B", false, "chr1:107:-", "chr3:505:+", true, new[] { "r1", "r10" }, new[] { "r13", "r4" }),
            ("G--E", true, "chr2:300:-", "chr3:503:-", true, new[] { "r7/1" }, Array.Empty<string>()),
            ("B--A", true, "chr1:104:+", "chr3:500:-", null, new[] { "r0", "r12/1" }, Array.Empty<string>())
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 1000, 1100), ("B", "chr1", 200, 1000), ("C", "chr2", 400, 700), ("D", "chr2", 100, 900), ("E", "chr1", 1000, 1800), ("F", "chr2", 150, 950), ("G", "chr2", 200, 500), ("H", "chr1", 150, 250) }, new[] { "A--C", "B--D", "B--H", "C--E", "C--H", "F--B", "G--D" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("F--H", false, "chr1:100:+", "chr3:505:+", null, new[] { "r8/2", "r3", "r1/2", "r12/1", "r7" }, new[] { "r5", "r6", "r13", "r11" }),
            ("D--A", true, "chr1:104:+", "chr3:900:-", null, new[] { "r2", "r8" }, new[] { "r4" }),
            ("D--F", true, "chr1:100:-", "chr3:500:+", false, new[] { "r3/1", "r10", "r9/2" }, new[] { "r7" }),
            ("A--B", true, "chr1:107:-", "chr3:500:+", null, new[] { "r6/1", "r11" }, new[] { "r0", "r5" }),
            ("C--G", true, "chr2:107:+", "chr3:509:+", null, new[] { "r1/1", "r11", "r4/2", "r3/1" }, new[] { "r0" }),
            ("H--D", true, "chr1:107:+", "chr3:505:-", null, Array.Empty<string>(), new[] { "r3" }),
            ("B--F", true, "chr2:100:-", "chr3:505:-", null, new[] { "r13/1", "r8/2", "r9", "r2/1" }, new[] { "r5" }),
            ("B--G", true, "chr1:107:-", "chr3:500:-", null, new[] { "r4", "r10/1" }, new[] { "r11", "r5", "r3", "r1" }),
            ("C--B", true, "chr1:110:-", "chr3:505:-", null, new[] { "r4/2", "r13", "r12", "r3/1", "r9" }, Array.Empty<string>()),
            ("F--H", true, "chr1:100:-", "chr3:900:-", true, new[] { "r12" }, new[] { "r4", "r11", "r13", "r2" }),
            ("D--C", false, "chr2:107:+", "chr3:900:+", null, new[] { "r13", "r12", "r7", "r8/1" }, new[] { "r2", "r9", "r5" }),
            ("A--G", false, "chr1:107:-", "chr3:900:-", null, new[] { "r7", "r1/1" }, new[] { "r12" }),
            ("E--C", false, "chr2:107:-", "chr3:505:+", true, new[] { "r2", "r0/2", "r4/2" }, new[] { "r8", "r1", "r7", "r12" }),
            ("G--C", true, "chr2:300:+", "chr3:505:-", false, new[] { "r1", "r7", "r5/1", "r8/1" }, Array.Empty<string>()),
            ("A--E", true, "chr1:107:-", "chr3:900:-", null, new[] { "r3/2", "r6" }, new[] { "r10", "r7" }),
            ("F--D", true, "chr1:104:-", "chr3:503:-", null, new[] { "r5/2" }, Array.Empty<string>()),
            ("H--A", false, "chr1:102:-", "chr3:503:+", false, new[] { "r9/2", "r7", "r8/1", "r1", "r6/1" }, new[] { "r11", "r2" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 1000, 1100), ("B", "chr2", 150, 950), ("C", "chr1", 1000, 1800), ("D", "chr2", 100, 400), ("E", "chr1", 1000, 1300), ("F", "chr2", 400, 1200), ("G", "chr1", 200, 1000), ("H", "chr1", 1000, 1300) }, new[] { "A--B", "B--G", "F--A", "G--H", "H--C", "H--D" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("C--A", true, "chr2:110:-", "chr3:509:+", true, new[] { "r4/2", "r9/2", "r5/1" }, new[] { "r7", "r1", "r13", "r2" }),
            ("F--H", true, "chr1:110:+", "chr3:500:+", false, new[] { "r8/2", "r0/2", "r5/1" }, new[] { "r11", "r3" }),
            ("B--H", false, "chr1:110:+", "chr3:500:-", true, new[] { "r9", "r13/1", "r7/1" }, Array.Empty<string>()),
            ("A--H", true, "chr2:104:-", "chr3:503:+", true, new[] { "r3", "r1" }, Array.Empty<string>()),
            ("D--H", true, "chr2:107:-", "chr3:503:+", true, new[] { "r6", "r0/2" }, new[] { "r4", "r1", "r13" }),
            ("E--B", false, "chr2:300:+", "chr3:505:-", null, Array.Empty<string>(), new[] { "r4", "r10", "r9", "r6" }),
            ("E--G", true, "chr2:107:+", "chr3:900:-", true, new[] { "r1/2", "r8/1", "r11/1", "r2/1" }, new[] { "r10" }),
            ("B--G", true, "chr1:107:+", "chr3:505:+", false, new[] { "r0", "r11", "r10/2", "r9" }, new[] { "r4" }),
            ("D--G", true, "chr2:110:-", "chr3:500:+", null, new[] { "r12", "r2/2", "r8/2", "r6", "r10" }, new[] { "r7", "r3" }),
            ("H--A", true, "chr1:100:-", "chr3:500:+", true, new[] { "r4/2", "r12/2" }, Array.Empty<string>()),
            ("A--C", true, "chr1:110:+", "chr3:900:+", true, new[] { "r3/2", "r9/1" }, Array.Empty<string>()),
            ("E--H", false, "chr2:300:-", "chr3:500:+", null, new[] { "r10", "r7/1", "r3/1", "r13", "r12/2" }, new[] { "r11", "r0" }),
            ("E--D", false, "chr1:100:+", "chr3:503:-", null, new[] { "r3/2", "r10", "r6", "r0/2", "r8/1" }, new[] { "r13" }),
            ("B--H", true, "chr1:107:-", "chr3:500:+", true, new[] { "r8" }, new[] { "r2", "r10", "r4" }),
            ("D--F", true, "chr1:102:-", "chr3:500:-", null, new[] { "r12/2", "r6", "r13/1" }, new[] { "r5", "r11", "r8" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr1", 150, 950), ("B", "chr2", 150, 450), ("C", "chr1", 100, 200), ("D", "chr1", 100, 200), ("E", "chr1", 100, 400), ("F", "chr1", 400, 700), ("G", "chr1", 150, 450), ("H", "chr1", 200, 500) }, new[] { "A--H", "D--E", "D--F", "F--A", "G--A" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("E--D", true, "chr1:102:+", "chr3:505:-", false, new[] { "r13", "r2" }, Array.Empty<string>()),
            ("F--G", false, "chr2:110:+", "chr3:500:+", true, Array.Empty<string>(), new[] { "r9" }),
            ("H--F", false, "chr1:102:-", "chr3:505:-", null, new[] { "r6", "r7", "r13", "r2" }, new[] { "r4", "r0", "r11", "r9" }),
            ("D--H", true, "chr1:110:-", "chr3:900:+", true, new[] { "r8/2", "r10/2" }, new[] { "r0", "r11", "r7", "r2" }),
            ("C--D", true, "chr2:104:-", "chr3:509:-", true, Array.Empty<string>(), Array.Empty<string>()),
            ("C--B", false, "chr2:110:-", "chr3:503:+", false, Array.Empty<string>(), Array.Empty<string>()),
            ("G--C", true, "chr1:300:-", "chr3:500:+", false, new[] { "r5", "r1" }, Array.Empty<string>()),
            ("F--H", true, "chr1:100:-", "chr3:500:-", null, new[] { "r6/2" }, Array.Empty<string>()),
            ("G--E", true, "chr2:100:-", "chr3:505:-", false, new[] { "r5/1", "r7/1" }, new[] { "r6", "r1", "r2", "r9" }),
            ("B--F", true, "chr1:100:-", "chr3:503:-", null, new[] { "r3" }, new[] { "r1", "r11", "r4" }),
            ("E--G", true, "chr1:100:-", "chr3:503:-", false, new[] { "r5", "r12" }, new[] { "r2", "r11", "r0" }),
            ("H--B", false, "chr1:107:-", "chr3:500:+", false, Array.Empty<string>(), new[] { "r1" }),
            ("D--F", false, "chr2:110:-", "chr3:503:-", false, new[] { "r8", "r5/1", "r11/1" }, new[] { "r12", "r1", "r13", "r2" }),
            ("D--H", true, "chr2:102:-", "chr3:500:+", false, new[] { "r5", "r3" }, Array.Empty<string>()),
            ("H--F", false, "chr1:300:+", "chr3:503:-", true, new[] { "r8", "r0/1" }, new[] { "r2", "r4", "r3", "r13" }),
            ("G--E", true, "chr1:100:+", "chr3:500:+", null, new[] { "r7/1" }, Array.Empty<string>()),
            ("D--C", false, "chr2:300:+", "chr3:900:-", false, new[] { "r0/1", "r8/1", "r1" }, Array.Empty<string>()),
            ("G--C", true, "chr2:107:+", "chr3:900:-", false, new[] { "r5", "r10/1" }, Array.Empty<string>()),
            ("F--H", true, "chr1:104:-", "chr3:500:+", true, new[] { "r6/1", "r0", "r13" }, Array.Empty<string>()),
            ("A--D", false, "chr1:102:-", "chr3:500:+", null, Array.Empty<string>(), new[] { "r0", "r2", "r10" }),
            ("A--G", true, "chr1:300:+", "chr3:509:+", true, Array.Empty<string>(), new[] { "r12", "r1", "r2" }),
            ("B--H", false, "chr1:300:-", "chr3:900:-", null, new[] { "r10", "r11", "r7/1" }, Array.Empty<string>()),
            ("A--C", true, "chr1:104:+", "chr3:509:+", null, new[] { "r13/2", "r5", "r8/1", "r2/2" }, new[] { "r12", "r0", "r4", "r1" }),
            ("B--C", true, "chr1:300:+", "chr3:505:+", false, new[] { "r9", "r7" }, new[] { "r4", "r8", "r2", "r1" }),
            ("F--H", true, "chr1:110:-", "chr3:509:-", null, new[] { "r6/2", "r4" }, new[] { "r5", "r11" }),
            ("B--H", true, "chr2:104:-", "chr3:509:+", true, new[] { "r9/1", "r10/2", "r5/2", "r4/1", "r3/1" }, new[] { "r1", "r7", "r12", "r0" }),
            ("F--A", false, "chr2:107:-", "chr3:500:+", false, new[] { "r2", "r1/1", "r13/1", "r6", "r0" }, new[] { "r11" }),
            ("A--G", true, "chr1:107:-", "chr3:503:-", true, Array.Empty<string>(), Array.Empty<string>())
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 200, 300), ("B", "chr1", 150, 950), ("C", "chr1", 400, 700), ("D", "chr1", 1000, 1100), ("E", "chr2", 150, 450), ("F", "chr1", 400, 500), ("G", "chr1", 400, 700), ("H", "chr2", 100, 200) }, new[] { "C--D", "E--A", "F--C", "F--G", "H--C" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("G--E", true, "chr2:102:+", "chr3:900:+", false, new[] { "r9/1", "r1" }, new[] { "r13", "r0" }),
            ("B--E", false, "chr1:100:-", "chr3:900:-", true, new[] { "r10/2", "r11/1", "r4" }, new[] { "r3", "r0", "r9" }),
            ("A--D", true, "chr2:110:-", "chr3:505:-", true, new[] { "r5", "r6/1" }, Array.Empty<string>()),
            ("C--A", true, "chr1:100:+", "chr3:503:-", false, new[] { "r4", "r3" }, new[] { "r0", "r1", "r13", "r11" }),
            ("A--G", true, "chr1:107:+", "chr3:503:-", true, new[] { "r0/2", "r10/1", "r8", "r4" }, Array.Empty<string>()),
            ("G--F", false, "chr2:110:+", "chr3:500:-", true, Array.Empty<string>(), new[] { "r2" }),
            ("G--H", true, "chr1:102:+", "chr3:900:-", true, new[] { "r11/1", "r3", "r9", "r1/1" }, new[] { "r2", "r4", "r6" }),
            ("C--B", true, "chr2:104:-", "chr3:505:-", true, new[] { "r12/1", "r2/2" }, Array.Empty<string>()),
            ("D--C", false, "chr1:110:-", "chr3:505:+", true, new[] { "r0", "r3/1", "r13/1", "r6/2" }, new[] { "r5" }),
            ("H--A", false, "chr1:300:-", "chr3:500:+", true, new[] { "r13/2", "r5" }, new[] { "r0" }),
            ("G--C", false, "chr2:100:-", "chr3:900:-", true, new[] { "r7", "r1", "r9", "r12/2", "r6/1" }, Array.Empty<string>()),
            ("H--D", false, "chr1:110:-", "chr3:505:-", true, new[] { "r13", "r2", "r0/1", "r1", "r8" }, Array.Empty<string>()),
            ("G--E", false, "chr1:100:-", "chr3:900:+", false, new[] { "r10/1", "r5/1" }, new[] { "r4", "r1" }),
            ("D--E", false, "chr1:110:+", "chr3:900:-", null, new[] { "r3", "r4" }, new[] { "r13", "r10", "r0" }),
            ("E--B", false, "chr1:102:+", "chr3:500:+", false, Array.Empty<string>(), Array.Empty<string>()),
            ("D--E", true, "chr1:110:+", "chr3:503:-", false, new[] { "r10", "r7" }, Array.Empty<string>())
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr1", 150, 450), ("B", "chr1", 400, 500), ("C", "chr1", 150, 450), ("D", "chr2", 200, 300), ("E", "chr1", 100, 900), ("F", "chr1", 200, 500), ("G", "chr1", 100, 200), ("H", "chr2", 1000, 1100) }, new[] { "A--H", "B--C", "B--E", "C--H", "D--E", "G--F", "H--C", "H--D" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("E--C", true, "chr2:300:-", "chr3:509:-", true, new[] { "r0", "r7/1", "r6", "r4/1" }, new[] { "r8", "r3" }),
            ("G--A", true, "chr2:110:-", "chr3:500:+", false, new[] { "r4/2", "r0/2", "r3/1" }, Array.Empty<string>()),
            ("D--E", false, "chr1:110:+", "chr3:509:-", null, new[] { "r9/2", "r13", "r6", "r1/2", "r8/2" }, Array.Empty<string>()),
            ("H--E", false, "chr1:110:-", "chr3:503:+", true, new[] { "r6", "r4" }, Array.Empty<string>()),
            ("D--B", false, "chr1:100:+", "chr3:900:+", false, new[] { "r9/2", "r5", "r11/1", "r3", "r1" }, new[] { "r13", "r12", "r2" }),
            ("H--B", true, "chr1:104:-", "chr3:500:-", false, Array.Empty<string>(), new[] { "r10", "r11", "r0" }),
            ("C--A", true, "chr1:107:-", "chr3:503:-", null, new[] { "r13/1", "r5", "r12", "r8/2", "r7/2" }, Array.Empty<string>()),
            ("H--D", true, "chr1:102:+", "chr3:500:+", null, new[] { "r6/1", "r9/1" }, new[] { "r8", "r1", "r2" }),
            ("H--D", true, "chr1:102:+", "chr3:503:+", false, new[] { "r7/1" }, Array.Empty<string>()),
            ("F--B", true, "chr2:110:+", "chr3:500:+", false, new[] { "r8", "r5", "r3/1", "r9", "r10" }, new[] { "r12" }),
            ("F--A", true, "chr1:110:+", "chr3:505:-", null, new[] { "r1", "r7/2", "r10/2", "r6/1" }, new[] { "r11", "r13", "r0" }),
            ("F--C", true, "chr1:102:-", "chr3:509:+", null, new[] { "r6", "r13/2", "r11/1", "r0/1" }, new[] { "r4", "r8", "r1" }),
            ("G--F", true, "chr1:300:+", "chr3:509:-", true, new[] { "r1", "r0/1", "r8/2", "r10/1" }, Array.Empty<string>()),
            ("F--H", true, "chr2:110:-", "chr3:900:-", null, new[] { "r2/2", "r4/1", "r9", "r6", "r0/2" }, new[] { "r7", "r5", "r1" }),
            ("F--C", true, "chr1:100:+", "chr3:505:+", false, new[] { "r2/1", "r5/1" }, Array.Empty<string>()),
            ("E--C", false, "chr2:110:+", "chr3:509:-", null, Array.Empty<string>(), new[] { "r12", "r4", "r6", "r7" }),
            ("C--H", false, "chr2:110:+", "chr3:509:-", null, Array.Empty<string>(), new[] { "r8" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr1", 400, 1200), ("B", "chr1", 200, 500), ("C", "chr1", 200, 500), ("D", "chr1", 1000, 1800), ("E", "chr2", 100, 200), ("F", "chr2", 150, 450), ("G", "chr1", 100, 200), ("H", "chr2", 100, 900) }, new[] { "B--D", "B--G", "B--H", "F--B", "F--G", "G--B", "G--D", "H--C" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("D--H", false, "chr1:102:+", "chr3:505:-", true, new[] { "r6/2", "r5" }, Array.Empty<string>()),
            ("E--H", true, "chr2:100:-", "chr3:900:+", false, new[] { "r0", "r5", "r7/2" }, new[] { "r10", "r8" }),
            ("B--H", true, "chr1:300:-", "chr3:900:+", true, new[] { "r11/1", "r5/2", "r9/2", "r0/1" }, new[] { "r3" }),
            ("B--F", false, "chr1:110:-", "chr3:505:-", false, new[] { "r9/1", "r7/1", "r13/1", "r5", "r2" }, Array.Empty<string>()),
            ("H--F", true, "chr1:107:-", "chr3:900:-", false, new[] { "r0/1" }, new[] { "r5", "r11", "r6", "r10" }),
            ("F--E", true, "chr2:107:-", "chr3:500:-", false, new[] { "r8/2", "r2/1", "r13", "r5/2" }, new[] { "r9", "r6", "r3" }),
            ("D--H", true, "chr2:102:+", "chr3:509:-", false, new[] { "r1/1" }, new[] { "r0", "r6", "r13", "r3" }),
            ("E--B", true, "chr1:107:+", "chr3:900:+", false, new[] { "r9/2", "r0", "r1/2", "r13" }, new[] { "r12", "r3", "r11" }),
            ("G--B", true, "chr2:104:+", "chr3:509:-", null, new[] { "r9/2", "r1" }, Array.Empty<string>()),
            ("F--B", true, "chr2:102:-", "chr3:500:-", null, Array.Empty<string>(), new[] { "r4", "r2", "r5", "r3" }),
            ("F--H", false, "chr2:104:-", "chr3:500:-", null, new[] { "r0/1", "r11", "r9" }, Array.Empty<string>()),
            ("A--F", true, "chr1:107:-", "chr3:505:-", null, new[] { "r12/1", "r10", "r2/1", "r0/1", "r9" }, new[] { "r5" }),
            ("H--A", true, "chr1:104:+", "chr3:503:+", true, Array.Empty<string>(), new[] { "r7", "r6", "r9" }),
            ("F--D", true, "chr2:110:-", "chr3:509:+", false, new[] { "r8/2", "r12/2", "r11/1", "r7" }, Array.Empty<string>()),
            ("E--G", true, "chr2:102:+", "chr3:500:-", true, new[] { "r7", "r5", "r11", "r3", "r4/1" }, Array.Empty<string>()),
            ("D--F", true, "chr1:100:+", "chr3:900:+", false, new[] { "r6", "r13/1", "r12", "r0/2", "r2" }, Array.Empty<string>()),
            ("G--D", false, "chr2:300:+", "chr3:509:-", true, new[] { "r9/2", "r12/2", "r7/2", "r1/1", "r8/1" }, Array.Empty<string>()),
            ("B--G", false, "chr2:102:-", "chr3:900:+", true, new[] { "r5", "r13", "r11/1" }, new[] { "r6", "r1", "r2" }),
            ("E--G", true, "chr2:102:+", "chr3:505:+", null, new[] { "r9/2", "r3", "r13" }, new[] { "r8", "r1" }),
            ("D--C", true, "chr1:104:-", "chr3:509:+", true, new[] { "r4", "r13" }, new[] { "r1", "r8", "r7", "r11" }),
            ("B--D", false, "chr2:100:-", "chr3:509:-", null, new[] { "r4", "r13" }, new[] { "r9", "r3" }),
            ("G--A", false, "chr1:102:-", "chr3:500:+", true, new[] { "r0/2", "r11/1", "r2", "r9", "r7/1" }, new[] { "r4", "r5", "r10" }),
            ("G--D", true, "chr1:104:+", "chr3:500:-", null, new[] { "r12" }, new[] { "r1", "r2", "r10" }),
            ("H--G", true, "chr1:104:-", "chr3:509:-", true, new[] { "r5/1", "r8" }, new[] { "r4", "r0", "r1", "r7" }),
            ("C--E", true, "chr2:102:+", "chr3:503:-", false, new[] { "r9/2", "r10/2", "r6/2", "r4/2", "r7/2" }, new[] { "r8", "r13", "r3", "r11" }),
            ("B--H", true, "chr1:110:+", "chr3:500:+", false, new[] { "r8" }, Array.Empty<string>()),
            ("C--D", false, "chr1:300:+", "chr3:503:+", false, new[] { "r12", "r8/1", "r1/1" }, Array.Empty<string>()),
            ("B--A", false, "chr2:102:+", "chr3:503:+", true, new[] { "r10", "r9" }, Array.Empty<string>()),
            ("E--F", true, "chr1:107:+", "chr3:900:-", false, Array.Empty<string>(), Array.Empty<string>()),
            ("E--C", false, "chr1:100:-", "chr3:503:-", null, new[] { "r10", "r11", "r1/2", "r13" }, new[] { "r4" }),
            ("F--H", false, "chr1:100:-", "chr3:500:+", false, new[] { "r10/1", "r0/2", "r2/1" }, new[] { "r13", "r5" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr1", 200, 500), ("B", "chr1", 150, 250), ("C", "chr1", 150, 950), ("D", "chr1", 400, 500), ("E", "chr1", 150, 450), ("F", "chr1", 200, 500), ("G", "chr1", 150, 250), ("H", "chr1", 200, 500) }, new[] { "A--G", "C--A", "C--B", "D--A", "D--E", "E--D", "F--G", "G--D" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("H--A", true, "chr1:104:-", "chr3:900:-", true, Array.Empty<string>(), new[] { "r10", "r13", "r8" }),
            ("A--H", true, "chr1:110:-", "chr3:505:-", false, Array.Empty<string>(), Array.Empty<string>()),
            ("E--D", true, "chr1:100:+", "chr3:509:+", true, new[] { "r1/2", "r10" }, new[] { "r9" }),
            ("C--D", true, "chr1:300:+", "chr3:509:-", null, new[] { "r8/1", "r13/2" }, new[] { "r11", "r1", "r9", "r2" }),
            ("C--H", false, "chr2:107:-", "chr3:505:-", null, new[] { "r8/2" }, new[] { "r3", "r6", "r4", "r5" }),
            ("A--E", true, "chr1:300:-", "chr3:505:+", null, new[] { "r10", "r4", "r5/1", "r7/1" }, new[] { "r0", "r1" }),
            ("B--C", true, "chr2:100:+", "chr3:500:+", false, new[] { "r4", "r12" }, new[] { "r6" }),
            ("D--F", true, "chr1:100:-", "chr3:500:+", false, Array.Empty<string>(), new[] { "r8", "r12", "r7" }),
            ("A--H", true, "chr1:100:-", "chr3:505:+", false, Array.Empty<string>(), Array.Empty<string>()),
            ("F--D", true, "chr2:300:-", "chr3:503:-", false, Array.Empty<string>(), new[] { "r6", "r11" }),
            ("D--A", true, "chr2:104:-", "chr3:500:-", false, new[] { "r9/1", "r12/2", "r10", "r7/2" }, Array.Empty<string>()),
            ("A--F", false, "chr2:100:-", "chr3:503:+", null, new[] { "r11" }, new[] { "r2", "r9" }),
            ("F--D", true, "chr1:107:+", "chr3:505:+", true, new[] { "r6", "r11/2", "r9" }, new[] { "r5" }),
            ("D--C", false, "chr2:107:-", "chr3:503:+", false, new[] { "r6/2", "r7/1", "r9/2", "r1/2", "r12" }, Array.Empty<string>()),
            ("A--C", false, "chr1:104:-", "chr3:505:-", true, new[] { "r11/2", "r9/1", "r1", "r10", "r5" }, new[] { "r0", "r7" }),
            ("E--G", false, "chr2:110:-", "chr3:503:-", true, new[] { "r1/1", "r0", "r5", "r7" }, new[] { "r8" }),
            ("C--F", true, "chr1:300:+", "chr3:503:-", false, new[] { "r4/2", "r3/2", "r9", "r5", "r8/2" }, new[] { "r13", "r1" }),
            ("F--B", false, "chr1:300:-", "chr3:503:+", false, new[] { "r7", "r2", "r3", "r13" }, new[] { "r8", "r6", "r11", "r9" }),
            ("E--G", true, "chr1:100:-", "chr3:505:-", null, new[] { "r3", "r12" }, Array.Empty<string>()),
            ("A--G", false, "chr2:300:-", "chr3:503:+", false, new[] { "r13", "r3/2", "r6", "r5", "r11/1" }, new[] { "r10", "r2", "r8", "r4" }),
            ("B--A", true, "chr1:110:+", "chr3:500:+", null, new[] { "r0/2" }, new[] { "r11", "r3", "r12", "r8" }),
            ("B--D", true, "chr1:107:-", "chr3:900:+", false, new[] { "r0", "r4", "r7" }, new[] { "r10", "r9", "r11", "r5" }),
            ("A--G", false, "chr1:300:+", "chr3:505:+", null, new[] { "r11", "r3/1" }, Array.Empty<string>()),
            ("A--F", true, "chr2:104:-", "chr3:900:-", null, new[] { "r12", "r2/1", "r13", "r8", "r1/2" }, new[] { "r4", "r3", "r0" }),
            ("A--E", false, "chr1:300:-", "chr3:503:-", false, new[] { "r1/2", "r11/2", "r0" }, new[] { "r5", "r4", "r6", "r9" }),
            ("C--D", true, "chr1:300:-", "chr3:900:-", true, new[] { "r10", "r0/1", "r5/2" }, new[] { "r9", "r4", "r2", "r1" }),
            ("H--B", true, "chr2:104:+", "chr3:505:+", true, new[] { "r1", "r2/2" }, new[] { "r7" }),
            ("A--E", true, "chr1:107:+", "chr3:500:-", false, new[] { "r9/2", "r13" }, new[] { "r2", "r11" }),
            ("C--A", true, "chr1:300:-", "chr3:900:+", true, new[] { "r4/1", "r11", "r9/1", "r1/1", "r8/1" }, new[] { "r0", "r6", "r7" }),
            ("H--B", true, "chr1:107:+", "chr3:500:+", null, new[] { "r1/1" }, new[] { "r5", "r2" }),
            ("A--C", false, "chr2:107:-", "chr3:500:+", true, new[] { "r6" }, new[] { "r7", "r12", "r5" }),
            ("B--A", false, "chr1:100:-", "chr3:503:-", null, new[] { "r7/1", "r2", "r11", "r5/2" }, new[] { "r8" }),
            ("A--G", true, "chr2:100:-", "chr3:500:-", true, new[] { "r9" }, new[] { "r2", "r3", "r8" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 100, 400), ("B", "chr1", 150, 950), ("C", "chr2", 100, 900), ("D", "chr1", 400, 700), ("E", "chr1", 1000, 1100), ("F", "chr2", 400, 1200), ("G", "chr1", 100, 200), ("H", "chr1", 400, 1200) }, new[] { "A--D", "A--F", "B--A", "B--D", "D--E", "E--C", "F--C", "G--F", "H--A" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("F--C", false, "chr2:100:-", "chr3:503:+", false, new[] { "r8", "r5", "r4/2", "r13/1", "r9/2" }, new[] { "r10" }),
            ("B--D", true, "chr1:102:-", "chr3:505:+", true, new[] { "r0", "r1", "r5" }, new[] { "r8", "r7", "r10" }),
            ("E--B", true, "chr2:104:+", "chr3:503:+", false, Array.Empty<string>(), Array.Empty<string>()),
            ("B--G", true, "chr1:110:+", "chr3:500:-", true, new[] { "r9" }, new[] { "r4", "r0" }),
            ("D--A", false, "chr1:104:-", "chr3:505:-", false, new[] { "r6", "r12/2", "r2/1", "r7" }, new[] { "r5", "r3", "r13", "r1" }),
            ("G--H", true, "chr1:102:+", "chr3:500:+", true, new[] { "r13/1" }, Array.Empty<string>()),
            ("E--A", true, "chr1:104:-", "chr3:505:+", false, new[] { "r12" }, new[] { "r9", "r13", "r8", "r11" }),
            ("G--E", true, "chr1:104:-", "chr3:500:-", false, Array.Empty<string>(), new[] { "r11", "r8", "r2", "r3" }),
            ("E--D", true, "chr1:104:+", "chr3:900:+", false, new[] { "r1/1", "r13", "r5/2", "r4", "r12/2" }, new[] { "r6" }),
            ("F--C", false, "chr1:100:-", "chr3:900:+", null, new[] { "r5" }, Array.Empty<string>()),
            ("A--H", false, "chr1:110:+", "chr3:500:-", null, new[] { "r1", "r4" }, new[] { "r10" }),
            ("C--E", false, "chr2:102:+", "chr3:500:+", null, new[] { "r6" }, new[] { "r8", "r3" }),
            ("A--E", true, "chr2:100:+", "chr3:900:+", null, new[] { "r0", "r10/2" }, new[] { "r3" }),
            ("B--F", false, "chr2:102:-", "chr3:505:+", null, new[] { "r11/2", "r2/1" }, new[] { "r1", "r4", "r0" }),
            ("G--D", false, "chr1:104:-", "chr3:505:-", false, new[] { "r7/2", "r0/2", "r2" }, new[] { "r12", "r6", "r1" }),
            ("G--F", true, "chr2:102:-", "chr3:503:+", null, Array.Empty<string>(), new[] { "r2", "r1" }),
            ("F--H", false, "chr1:104:-", "chr3:500:+", false, new[] { "r9/1", "r4" }, new[] { "r3", "r0", "r1" }),
            ("D--G", true, "chr1:102:-", "chr3:509:-", false, new[] { "r9/2", "r6/1", "r11", "r2", "r1/2" }, Array.Empty<string>()),
            ("C--G", true, "chr1:104:+", "chr3:509:+", false, new[] { "r3/2" }, new[] { "r7", "r5", "r11" }),
            ("C--F", true, "chr2:110:+", "chr3:505:-", true, new[] { "r11", "r10" }, Array.Empty<string>()),
            ("F--B", false, "chr1:110:+", "chr3:500:+", null, new[] { "r3", "r8" }, Array.Empty<string>())
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 400, 700), ("B", "chr1", 150, 450), ("C", "chr1", 100, 400), ("D", "chr1", 1000, 1800), ("E", "chr1", 100, 900), ("F", "chr1", 1000, 1300), ("G", "chr2", 100, 400), ("H", "chr1", 400, 1200) }, new[] { "A--F", "B--E", "C--F" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("G--C", true, "chr1:110:+", "chr3:500:-", null, new[] { "r0", "r2" }, new[] { "r9", "r5", "r12", "r11" }),
            ("B--H", true, "chr2:102:-", "chr3:503:-", true, new[] { "r1/2", "r6/2" }, Array.Empty<string>()),
            ("A--H", false, "chr2:110:+", "chr3:500:-", true, new[] { "r6", "r5", "r3", "r0/1", "r7" }, new[] { "r4", "r1" }),
            ("G--F", true, "chr1:107:+", "chr3:500:-", true, new[] { "r9", "r12/2" }, Array.Empty<string>()),
            ("E--A", false, "chr1:100:+", "chr3:505:-", true, new[] { "r10/2", "r12/2", "r9/1", "r7" }, new[] { "r11", "r0", "r13", "r5" }),
            ("G--D", false, "chr1:102:-", "chr3:500:+", false, new[] { "r6", "r12/1" }, new[] { "r5", "r13", "r11" }),
            ("F--G", true, "chr1:110:-", "chr3:505:-", null, new[] { "r1/2" }, new[] { "r2", "r3", "r12" }),
            ("B--C", false, "chr2:102:-", "chr3:900:-", null, new[] { "r9", "r2/2" }, new[] { "r5" }),
            ("E--H", true, "chr1:110:+", "chr3:500:-", true, new[] { "r5", "r4/1", "r13/1" }, new[] { "r2", "r12", "r7" }),
            ("E--A", false, "chr1:104:-", "chr3:900:+", null, new[] { "r6" }, new[] { "r10", "r2", "r0", "r8" }),
            ("D--F", false, "chr1:104:+", "chr3:503:-", false, new[] { "r4/1", "r3/1", "r10", "r9/2", "r6/1" }, new[] { "r11", "r13", "r12" }),
            ("A--F", true, "chr2:100:-", "chr3:500:-", false, new[] { "r12/2", "r4/2" }, new[] { "r11", "r5", "r6", "r0" }),
            ("B--H", false, "chr1:110:+", "chr3:500:+", null, new[] { "r0/2", "r13" }, Array.Empty<string>()),
            ("B--F", false, "chr1:107:-", "chr3:503:+", null, new[] { "r5/2", "r0" }, new[] { "r2", "r11", "r4", "r6" }),
            ("H--F", true, "chr1:100:-", "chr3:900:+", true, new[] { "r10/1" }, new[] { "r2", "r12", "r3" }),
            ("G--C", false, "chr1:300:+", "chr3:505:-", true, new[] { "r4", "r0/1" }, new[] { "r3", "r8" }),
            ("C--F", true, "chr1:107:+", "chr3:500:+", false, new[] { "r12", "r11", "r6", "r13" }, Array.Empty<string>()),
            ("A--F", true, "chr1:104:-", "chr3:503:+", false, Array.Empty<string>(), Array.Empty<string>()),
            ("G--E", true, "chr1:300:+", "chr3:900:+", true, Array.Empty<string>(), Array.Empty<string>()),
            ("C--F", true, "chr1:104:-", "chr3:900:-", null, new[] { "r12/2", "r1", "r2/1", "r5/2" }, new[] { "r6", "r10" }),
            ("A--D", true, "chr1:107:+", "chr3:505:+", true, Array.Empty<string>(), new[] { "r3", "r11" }),
            ("C--A", true, "chr2:110:-", "chr3:505:+", true, new[] { "r10/2" }, new[] { "r6", "r11" }),
            ("H--B", false, "chr2:110:-", "chr3:900:+", null, new[] { "r7/2" }, Array.Empty<string>()),
            ("A--B", false, "chr1:107:-", "chr3:509:+", null, new[] { "r0/1", "r8/1", "r3/1", "r4", "r2/2" }, Array.Empty<string>()),
            ("F--C", false, "chr2:110:+", "chr3:503:+", true, Array.Empty<string>(), new[] { "r2", "r8", "r7", "r13" }),
            ("B--E", true, "chr1:104:+", "chr3:509:+", false, new[] { "r4/2", "r12" }, Array.Empty<string>()),
            ("F--E", true, "chr2:102:+", "chr3:503:-", true, new[] { "r13/1", "r4", "r3", "r12/2", "r10" }, new[] { "r9", "r1" }),
            ("H--E", true, "chr2:100:+", "chr3:509:-", true, new[] { "r7/1" }, new[] { "r11", "r12", "r1" }),
            ("B--E", true, "chr2:107:-", "chr3:500:+", true, new[] { "r6/2", "r7/2" }, new[] { "r5", "r0", "r12" }),
            ("A--B", false, "chr1:110:+", "chr3:900:-", null, new[] { "r9/2", "r6", "r13/1", "r4" }, Array.Empty<string>()),
            ("E--H", true, "chr1:300:-", "chr3:505:+", false, new[] { "r9" }, Array.Empty<string>()),
            ("D--E", true, "chr2:110:+", "chr3:900:+", true, new[] { "r8", "r9/2", "r6" }, new[] { "r3", "r1", "r11" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr1", 150, 250), ("B", "chr1", 150, 950), ("C", "chr1", 1000, 1100), ("D", "chr1", 400, 1200), ("E", "chr2", 150, 450), ("F", "chr1", 150, 950), ("G", "chr1", 200, 300), ("H", "chr1", 400, 500) }, new[] { "C--D", "F--E", "F--G", "G--H" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("A--E", true, "chr2:102:-", "chr3:505:+", null, new[] { "r9" }, new[] { "r11", "r1", "r3" }),
            ("C--D", true, "chr1:102:-", "chr3:505:-", false, new[] { "r2", "r6" }, Array.Empty<string>()),
            ("H--G", true, "chr2:102:-", "chr3:509:-", false, new[] { "r4/1", "r12/1", "r7/1" }, new[] { "r9" }),
            ("C--F", false, "chr1:107:-", "chr3:500:-", false, new[] { "r8", "r3/1", "r9/2" }, new[] { "r13", "r0", "r11", "r12" }),
            ("G--F", false, "chr1:300:+", "chr3:509:+", null, Array.Empty<string>(), new[] { "r0", "r11" }),
            ("B--E", true, "chr2:102:-", "chr3:503:-", false, new[] { "r7/1", "r6" }, Array.Empty<string>()),
            ("H--C", false, "chr1:100:+", "chr3:503:+", true, new[] { "r5", "r10/1" }, new[] { "r4" }),
            ("F--H", true, "chr1:110:+", "chr3:900:-", null, new[] { "r0/1", "r13/1" }, new[] { "r9", "r7", "r6" }),
            ("E--G", false, "chr2:102:-", "chr3:500:-", true, new[] { "r0/1", "r13/2", "r9/1", "r12/1" }, Array.Empty<string>()),
            ("D--H", true, "chr2:100:+", "chr3:500:+", false, new[] { "r11", "r13", "r2", "r9", "r0/2" }, new[] { "r3", "r12", "r1", "r4" }),
            ("B--G", false, "chr1:107:+", "chr3:505:+", false, new[] { "r2", "r6", "r5", "r1" }, Array.Empty<string>()),
            ("G--C", true, "chr1:104:-", "chr3:500:-", true, Array.Empty<string>(), Array.Empty<string>()),
            ("E--G", false, "chr2:104:-", "chr3:900:+", false, new[] { "r5/2", "r9/2", "r0/1" }, Array.Empty<string>()),
            ("D--C", true, "chr1:300:+", "chr3:500:+", null, new[] { "r11", "r5/1" }, new[] { "r7", "r6", "r12", "r8" }),
            ("H--C", true, "chr1:107:-", "chr3:503:-", null, new[] { "r8", "r5" }, new[] { "r7", "r9" }),
            ("A--F", false, "chr1:104:-", "chr3:505:-", true, new[] { "r0/1", "r12", "r1", "r7/1" }, new[] { "r11", "r5", "r9", "r13" }),
            ("B--H", true, "chr1:300:+", "chr3:503:+", null, new[] { "r1/1", "r2/2" }, new[] { "r6", "r13", "r11", "r7" }),
            ("B--E", true, "chr1:104:-", "chr3:509:-", true, new[] { "r6", "r1" }, Array.Empty<string>()),
            ("B--E", true, "chr1:300:-", "chr3:505:+", null, new[] { "r10", "r11/1", "r3" }, Array.Empty<string>()),
            ("E--A", true, "chr1:300:-", "chr3:503:+", false, new[] { "r6", "r4", "r0", "r13", "r5/2" }, new[] { "r2", "r9" }),
            ("C--D", true, "chr1:102:-", "chr3:503:+", true, new[] { "r12", "r8", "r9/1", "r4/2", "r10/1" }, new[] { "r0", "r1", "r7" }),
            ("E--H", false, "chr2:102:-", "chr3:900:-", true, new[] { "r4", "r0" }, Array.Empty<string>()),
            ("H--C", false, "chr1:300:+", "chr3:505:+", false, new[] { "r8", "r5", "r0/1", "r1" }, new[] { "r4", "r12", "r13" }),
            ("D--B", true, "chr1:107:-", "chr3:500:-", true, new[] { "r11/1" }, new[] { "r10" }),
            ("D--G", false, "chr1:100:-", "chr3:509:+", false, new[] { "r1", "r5/1" }, new[] { "r2" }),
            ("B--H", true, "chr1:102:+", "chr3:500:+", null, new[] { "r11", "r8", "r10/1", "r0/1", "r1" }, new[] { "r9", "r2", "r6", "r7" }),
            ("C--D", true, "chr1:102:+", "chr3:503:+", false, new[] { "r5", "r7", "r1" }, new[] { "r4", "r12", "r13" }),
            ("F--A", false, "chr1:104:+", "chr3:505:-", true, new[] { "r9/1", "r4/1", "r8", "r11/1" }, new[] { "r1" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 200, 1000), ("B", "chr2", 200, 300), ("C", "chr1", 1000, 1800), ("D", "chr2", 150, 250), ("E", "chr1", 100, 900), ("F", "chr2", 150, 250), ("G", "chr1", 400, 500), ("H", "chr2", 150, 250) }, new[] { "A--E", "C--A", "E--B", "H--D" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("A--D", true, "chr1:102:+", "chr3:509:-", false, new[] { "r8/1", "r12/1" }, Array.Empty<string>()),
            ("H--F", true, "chr1:107:-", "chr3:505:+", null, new[] { "r9", "r3/1" }, Array.Empty<string>()),
            ("F--H", false, "chr2:300:-", "chr3:509:+", true, new[] { "r9", "r7" }, Array.Empty<string>()),
            ("D--C", true, "chr2:110:+", "chr3:509:-", true, new[] { "r11", "r6" }, Array.Empty<string>()),
            ("F--C", false, "chr2:110:+", "chr3:503:+", true, new[] { "r0/1", "r4" }, new[] { "r6", "r12", "r1", "r11" }),
            ("B--C", true, "chr2:102:-", "chr3:505:+", null, new[] { "r5/2", "r6" }, new[] { "r10", "r2", "r1", "r4" }),
            ("F--A", true, "chr1:110:-", "chr3:509:-", null, Array.Empty<string>(), new[] { "r8", "r10", "r9" }),
            ("B--D", true, "chr2:300:+", "chr3:500:-", null, new[] { "r5", "r3/1" }, new[] { "r1", "r8", "r0", "r2" }),
            ("A--D", true, "chr2:300:-", "chr3:509:-", false, new[] { "r12/1", "r9" }, new[] { "r7", "r2", "r0" }),
            ("B--D", false, "chr1:102:+", "chr3:505:+", false, new[] { "r2/2", "r10", "r1", "r7", "r12" }, Array.Empty<string>()),
            ("C--G", true, "chr2:102:-", "chr3:505:+", false, new[] { "r10/2" }, new[] { "r0", "r11" }),
            ("A--G", true, "chr1:100:-", "chr3:503:-", true, new[] { "r0/1" }, Array.Empty<string>()),
            ("G--H", false, "chr1:104:-", "chr3:500:-", false, new[] { "r6", "r0/1", "r10/2" }, new[] { "r8", "r4", "r3", "r9" }),
            ("B--F", false, "chr1:102:-", "chr3:505:+", null, new[] { "r10/1" }, Array.Empty<string>()),
            ("C--E", true, "chr1:107:+", "chr3:505:-", false, new[] { "r2/2", "r0/1" }, Array.Empty<string>()),
            ("D--A", true, "chr1:104:-", "chr3:509:+", true, new[] { "r3/1", "r1", "r8", "r13" }, new[] { "r10" }),
            ("B--D", false, "chr2:110:-", "chr3:900:-", true, new[] { "r5/2", "r11", "r0", "r8" }, new[] { "r7", "r1", "r4" }),
            ("A--F", true, "chr2:300:+", "chr3:509:+", null, Array.Empty<string>(), new[] { "r0" }),
            ("F--B", true, "chr2:100:+", "chr3:900:-", false, new[] { "r12/1", "r10/1" }, Array.Empty<string>()),
            ("G--D", true, "chr1:107:-", "chr3:505:-", null, new[] { "r1/1", "r5/1", "r13", "r7", "r8/1" }, new[] { "r3", "r9" }),
            ("H--B", true, "chr1:107:-", "chr3:500:+", null, new[] { "r6", "r2" }, new[] { "r0" }),
            ("H--E", false, "chr1:100:+", "chr3:500:-", false, new[] { "r2/1", "r0/2" }, new[] { "r3", "r5", "r7", "r4" }),
            ("G--B", true, "chr1:107:-", "chr3:900:+", true, Array.Empty<string>(), new[] { "r8", "r10", "r12" }),
            ("F--E", false, "chr2:104:+", "chr3:505:-", true, new[] { "r1/1", "r12", "r0" }, Array.Empty<string>()),
            ("G--H", true, "chr1:300:-", "chr3:900:-", null, new[] { "r5/2", "r2" }, new[] { "r1" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr1", 1000, 1100), ("B", "chr1", 400, 500), ("C", "chr1", 150, 250), ("D", "chr1", 100, 400), ("E", "chr2", 1000, 1800), ("F", "chr1", 1000, 1800), ("G", "chr2", 200, 300), ("H", "chr2", 400, 500) }, new[] { "A--D", "B--A", "D--H", "E--F", "E--H", "G--D" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("B--H", false, "chr2:100:+", "chr3:500:-", null, new[] { "r1/2", "r3/1", "r8", "r6/2", "r5" }, new[] { "r12", "r9" }),
            ("A--B", true, "chr1:102:-", "chr3:509:+", true, new[] { "r5/2", "r9/2", "r0/1", "r1/2" }, Array.Empty<string>()),
            ("F--B", true, "chr2:104:+", "chr3:500:+", false, new[] { "r10", "r9" }, new[] { "r4" }),
            ("G--B", true, "chr2:104:-", "chr3:503:+", false, Array.Empty<string>(), Array.Empty<string>()),
            ("G--D", true, "chr1:102:-", "chr3:900:+", null, new[] { "r3", "r10/1" }, Array.Empty<string>()),
            ("G--F", true, "chr1:104:+", "chr3:900:-", false, new[] { "r3" }, new[] { "r6", "r8", "r12" }),
            ("H--F", true, "chr2:102:-", "chr3:900:+", null, new[] { "r8/2" }, Array.Empty<string>()),
            ("G--E", true, "chr1:100:+", "chr3:900:+", false, new[] { "r0", "r8" }, new[] { "r4" }),
            ("F--D", true, "chr1:110:-", "chr3:509:+", false, new[] { "r11/2", "r8/2", "r12/2", "r4" }, Array.Empty<string>()),
            ("F--D", false, "chr1:300:+", "chr3:500:+", true, new[] { "r10/2", "r6", "r8", "r5/2", "r3" }, Array.Empty<string>()),
            ("C--B", true, "chr1:102:-", "chr3:509:+", false, new[] { "r1/2" }, new[] { "r6", "r2", "r5", "r8" }),
            ("C--A", true, "chr1:104:-", "chr3:900:+", false, new[] { "r6/2", "r3", "r0/1", "r1" }, Array.Empty<string>()),
            ("B--F", true, "chr1:104:+", "chr3:503:+", false, new[] { "r6/1", "r11/2" }, new[] { "r1", "r13", "r10", "r3" }),
            ("C--H", true, "chr1:110:-", "chr3:503:-", true, Array.Empty<string>(), new[] { "r7" }),
            ("D--G", false, "chr1:102:-", "chr3:503:-", null, new[] { "r7", "r0", "r6/2", "r4" }, new[] { "r1", "r2", "r12", "r9" }),
            ("H--D", true, "chr2:110:-", "chr3:509:+", null, new[] { "r4", "r1" }, new[] { "r12", "r10" }),
            ("C--B", false, "chr2:110:+", "chr3:500:+", true, new[] { "r7/2", "r2" }, Array.Empty<string>())
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 150, 250), ("B", "chr2", 400, 500), ("C", "chr1", 200, 500), ("D", "chr1", 150, 450), ("E", "chr1", 400, 1200), ("F", "chr1", 400, 1200), ("G", "chr1", 100, 900), ("H", "chr2", 1000, 1800) }, new[] { "A--F", "B--H", "E--C", "F--B", "H--B" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("A--B", true, "chr2:102:+", "chr3:505:+", null, new[] { "r3", "r11/2", "r10", "r6/1" }, new[] { "r13" }),
            ("C--B", true, "chr1:300:+", "chr3:505:-", true, new[] { "r4/1", "r13/2" }, new[] { "r3", "r7" }),
            ("B--D", true, "chr1:107:-", "chr3:500:+", true, new[] { "r6/1", "r2/1", "r8/1", "r10/2" }, new[] { "r13", "r4", "r11" }),
            ("A--E", true, "chr1:104:+", "chr3:900:+", true, new[] { "r9/1", "r12", "r7/1", "r5" }, new[] { "r3", "r6" }),
            ("A--H", true, "chr2:100:+", "chr3:900:+", true, new[] { "r1", "r11" }, new[] { "r7", "r6", "r4", "r3" }),
            ("H--D", true, "chr1:300:+", "chr3:505:+", null, new[] { "r7", "r12/1", "r1", "r8/2" }, new[] { "r0" }),
            ("F--B", false, "chr1:107:-", "chr3:500:-", true, new[] { "r13/2", "r10/1", "r7", "r11" }, new[] { "r5" }),
            ("F--H", false, "chr1:107:+", "chr3:505:-", false, new[] { "r13/2" }, new[] { "r5", "r3", "r1", "r9" }),
            ("G--B", false, "chr1:104:-", "chr3:503:+", false, new[] { "r2", "r3", "r10", "r0" }, new[] { "r11", "r7" }),
            ("F--A", true, "chr1:110:-", "chr3:900:+", null, new[] { "r4/2", "r0/2", "r3", "r13", "r1" }, Array.Empty<string>()),
            ("B--C", true, "chr1:100:-", "chr3:500:-", true, new[] { "r0/2", "r2" }, Array.Empty<string>()),
            ("F--A", false, "chr1:300:-", "chr3:500:-", null, new[] { "r8", "r10/1", "r3/2" }, Array.Empty<string>()),
            ("G--B", true, "chr2:104:+", "chr3:505:-", null, new[] { "r11/2" }, Array.Empty<string>()),
            ("F--A", true, "chr1:104:+", "chr3:509:-", null, new[] { "r13", "r0/2", "r2/2" }, Array.Empty<string>()),
            ("G--H", true, "chr2:107:+", "chr3:505:+", null, new[] { "r8/2", "r0", "r5", "r4" }, Array.Empty<string>()),
            ("H--E", false, "chr1:110:-", "chr3:500:-", false, new[] { "r9" }, new[] { "r13", "r10", "r1" }),
            ("A--H", false, "chr1:110:-", "chr3:509:+", false, Array.Empty<string>(), new[] { "r11", "r7", "r4", "r2" }),
            ("A--B", false, "chr1:300:+", "chr3:900:-", false, new[] { "r2", "r10/1" }, Array.Empty<string>()),
            ("G--C", true, "chr1:300:+", "chr3:505:+", true, new[] { "r10", "r6/2" }, new[] { "r5", "r11" }),
            ("A--C", true, "chr1:110:+", "chr3:509:+", false, new[] { "r1", "r7" }, new[] { "r9", "r5", "r11" }),
            ("C--B", true, "chr1:100:-", "chr3:503:+", true, new[] { "r2/1", "r9/2" }, new[] { "r7", "r0", "r1" }),
            ("F--E", true, "chr2:300:-", "chr3:500:+", true, new[] { "r9/1", "r6/2" }, new[] { "r5" }),
            ("G--D", true, "chr2:300:-", "chr3:900:-", false, new[] { "r11" }, new[] { "r13", "r10", "r4" }),
            ("G--E", false, "chr1:300:-", "chr3:900:-", null, new[] { "r4" }, new[] { "r1", "r11" }),
            ("C--E", true, "chr2:104:+", "chr3:509:+", false, Array.Empty<string>(), new[] { "r8", "r4", "r5", "r9" }),
            ("C--E", false, "chr1:102:+", "chr3:503:-", true, new[] { "r0/2" }, new[] { "r13", "r2", "r3", "r7" }),
            ("H--G", true, "chr2:102:-", "chr3:505:-", false, new[] { "r12", "r3/1", "r11", "r10/2", "r7" }, new[] { "r6", "r5", "r4", "r0" }),
            ("H--C", true, "chr1:107:-", "chr3:500:-", true, new[] { "r8/2", "r12", "r4", "r6/2" }, new[] { "r2", "r7", "r10", "r13" }),
            ("E--D", true, "chr2:300:-", "chr3:900:+", null, new[] { "r2", "r8/2", "r12/2", "r3/2", "r4/2" }, Array.Empty<string>()),
            ("B--D", true, "chr2:100:-", "chr3:900:+", true, new[] { "r11" }, Array.Empty<string>())
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 400, 700), ("B", "chr2", 150, 250), ("C", "chr1", 1000, 1800), ("D", "chr1", 1000, 1300), ("E", "chr1", 100, 900), ("F", "chr1", 400, 1200), ("G", "chr2", 1000, 1300), ("H", "chr2", 1000, 1100) }, new[] { "A--B", "A--G", "B--G", "C--E", "D--G", "E--B", "G--D", "G--E", "H--F" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("B--F", true, "chr2:100:-", "chr3:509:+", false, new[] { "r7", "r9/1", "r10/1" }, new[] { "r2", "r13" }),
            ("B--E", true, "chr2:102:-", "chr3:509:+", false, new[] { "r13/1" }, Array.Empty<string>()),
            ("B--G", true, "chr1:100:+", "chr3:900:-", null, new[] { "r11/2", "r13/1", "r12/2" }, new[] { "r7", "r6" }),
            ("E--A", true, "chr2:104:+", "chr3:505:-", false, Array.Empty<string>(), new[] { "r10" }),
            ("D--G", true, "chr1:107:+", "chr3:500:+", true, new[] { "r11", "r8" }, Array.Empty<string>()),
            ("F--G", true, "chr1:104:+", "chr3:509:+", false, new[] { "r2" }, new[] { "r9", "r7", "r11" }),
            ("E--A", true, "chr1:107:-", "chr3:900:-", false, new[] { "r2/1", "r9/2", "r5", "r8/1" }, new[] { "r1", "r3", "r4", "r11" }),
            ("B--D", true, "chr2:102:+", "chr3:900:-", false, new[] { "r4/1", "r3/1" }, Array.Empty<string>()),
            ("C--E", false, "chr2:110:-", "chr3:900:+", false, new[] { "r5", "r4" }, Array.Empty<string>()),
            ("C--E", true, "chr2:300:-", "chr3:509:-", null, new[] { "r8", "r7/1" }, new[] { "r12" }),
            ("C--F", false, "chr1:102:+", "chr3:509:-", true, new[] { "r5/1", "r2", "r8" }, new[] { "r7", "r1", "r4", "r12" }),
            ("C--B", false, "chr1:300:-", "chr3:509:+", true, new[] { "r7", "r13/2", "r11", "r5/2" }, Array.Empty<string>()),
            ("G--B", false, "chr2:104:+", "chr3:503:-", true, new[] { "r4", "r9/2", "r5/1" }, new[] { "r0", "r7", "r1", "r6" }),
            ("D--B", false, "chr2:100:+", "chr3:900:+", false, new[] { "r0", "r4/1" }, new[] { "r10", "r8", "r6" }),
            ("C--D", true, "chr1:102:-", "chr3:900:+", null, Array.Empty<string>(), new[] { "r4", "r8", "r7", "r5" }),
            ("H--G", false, "chr1:102:-", "chr3:900:+", false, new[] { "r11", "r1" }, Array.Empty<string>()),
            ("A--H", true, "chr2:100:+", "chr3:509:+", false, new[] { "r12/1", "r13/1" }, new[] { "r9" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr1", 100, 200), ("B", "chr1", 400, 700), ("C", "chr2", 1000, 1100), ("D", "chr2", 100, 200), ("E", "chr1", 150, 450), ("F", "chr1", 150, 450), ("G", "chr1", 200, 1000), ("H", "chr1", 150, 250) }, new[] { "A--G", "B--G", "C--B", "D--A", "D--G", "G--C", "G--E", "H--C" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("E--D", true, "chr2:300:-", "chr3:503:-", false, new[] { "r11/1", "r2", "r6", "r12" }, new[] { "r4", "r10", "r3", "r9" }),
            ("A--D", true, "chr2:300:-", "chr3:900:-", null, new[] { "r2" }, Array.Empty<string>()),
            ("B--G", true, "chr2:102:-", "chr3:503:-", false, new[] { "r3", "r5/1", "r9/1" }, new[] { "r6", "r7" }),
            ("B--H", true, "chr2:300:-", "chr3:505:-", false, new[] { "r8", "r6", "r9/1", "r0/1" }, Array.Empty<string>()),
            ("E--B", false, "chr2:100:+", "chr3:505:-", true, new[] { "r8/1", "r4/2" }, new[] { "r6", "r5", "r11" }),
            ("A--E", true, "chr1:100:+", "chr3:503:-", false, new[] { "r0/2", "r12" }, new[] { "r5", "r2" }),
            ("G--H", true, "chr1:107:-", "chr3:505:-", true, Array.Empty<string>(), new[] { "r8", "r6" }),
            ("A--D", true, "chr1:300:+", "chr3:500:-", null, Array.Empty<string>(), new[] { "r1" }),
            ("H--D", true, "chr1:100:+", "chr3:900:-", null, new[] { "r3/1", "r13" }, new[] { "r11", "r9" }),
            ("G--A", true, "chr1:100:-", "chr3:900:-", false, new[] { "r0", "r8", "r11/2", "r1/1", "r7/2" }, new[] { "r5" }),
            ("A--G", true, "chr1:107:+", "chr3:503:+", true, new[] { "r6/1", "r10/1", "r7/2", "r12", "r3" }, new[] { "r1" }),
            ("C--D", false, "chr2:104:-", "chr3:500:-", false, new[] { "r1", "r7/2", "r13", "r10/1", "r3" }, new[] { "r0", "r12" }),
            ("B--H", true, "chr1:102:+", "chr3:505:-", null, new[] { "r7/1" }, Array.Empty<string>()),
            ("H--F", true, "chr2:110:+", "chr3:900:-", true, new[] { "r13/2", "r10/2", "r7" }, new[] { "r8" }),
            ("G--D", true, "chr2:300:-", "chr3:509:-", true, new[] { "r1", "r5" }, Array.Empty<string>()),
            ("C--B", true, "chr2:300:-", "chr3:900:-", false, new[] { "r1/1", "r8/1" }, new[] { "r3", "r10", "r2" }),
            ("F--B", false, "chr2:300:+", "chr3:900:-", null, Array.Empty<string>(), new[] { "r0", "r9", "r8", "r3" }),
            ("D--C", true, "chr1:300:-", "chr3:505:-", false, new[] { "r13", "r4/2" }, Array.Empty<string>()),
            ("D--F", true, "chr1:104:-", "chr3:900:+", null, new[] { "r7", "r4/1", "r9/1" }, new[] { "r8", "r2", "r11", "r13" }),
            ("B--F", false, "chr2:102:+", "chr3:900:+", true, new[] { "r5/2", "r11", "r1" }, new[] { "r13", "r8" }),
            ("F--H", false, "chr1:107:-", "chr3:503:+", null, new[] { "r1", "r7/1", "r3", "r4/1", "r11" }, new[] { "r13", "r2", "r6", "r10" }),
            ("H--B", true, "chr2:110:+", "chr3:509:+", null, new[] { "r0/1", "r4" }, new[] { "r6", "r3" }),
            ("D--E", true, "chr2:110:-", "chr3:503:-", true, new[] { "r6/1", "r2/1" }, Array.Empty<string>()),
            ("H--D", false, "chr1:100:+", "chr3:505:-", false, Array.Empty<string>(), new[] { "r4" }),
            ("G--C", false, "chr1:110:+", "chr3:509:+", null, new[] { "r5/2", "r12/1", "r0/1", "r1" }, Array.Empty<string>())
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr2", 100, 900), ("B", "chr2", 1000, 1800), ("C", "chr1", 150, 250), ("D", "chr2", 1000, 1800), ("E", "chr1", 400, 500), ("F", "chr1", 200, 300), ("G", "chr1", 100, 900), ("H", "chr1", 1000, 1300) }, new[] { "B--C", "B--F", "C--D" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("H--D", true, "chr1:104:-", "chr3:505:+", false, new[] { "r13", "r9" }, Array.Empty<string>()),
            ("H--F", true, "chr1:104:+", "chr3:500:+", null, new[] { "r1/1" }, Array.Empty<string>()),
            ("C--E", true, "chr1:300:-", "chr3:500:-", null, new[] { "r11" }, new[] { "r8", "r5" }),
            ("H--D", true, "chr1:100:-", "chr3:505:-", false, new[] { "r6/2", "r10" }, new[] { "r4", "r3" }),
            ("E--D", true, "chr1:107:+", "chr3:505:-", null, new[] { "r1/1", "r8", "r0", "r10" }, new[] { "r3", "r9", "r2", "r4" }),
            ("G--A", true, "chr1:110:-", "chr3:505:-", false, Array.Empty<string>(), new[] { "r3", "r10" }),
            ("G--H", false, "chr1:110:+", "chr3:509:+", true, new[] { "r1", "r3" }, new[] { "r4", "r7" }),
            ("D--C", true, "chr1:300:+", "chr3:505:+", true, new[] { "r9/2", "r2/2" }, Array.Empty<string>()),
            ("F--C", true, "chr2:300:+", "chr3:509:-", true, new[] { "r8", "r5" }, Array.Empty<string>()),
            ("H--C", true, "chr1:104:-", "chr3:509:+", true, Array.Empty<string>(), Array.Empty<string>()),
            ("E--F", false, "chr1:102:-", "chr3:900:-", true, new[] { "r11", "r12/1", "r8/1", "r0/1" }, new[] { "r5" }),
            ("A--G", false, "chr2:300:-", "chr3:900:-", null, Array.Empty<string>(), new[] { "r7", "r3", "r10" }),
            ("D--G", true, "chr1:107:+", "chr3:500:+", null, new[] { "r5/2" }, new[] { "r1", "r7", "r12" }),
            ("E--A", true, "chr1:104:-", "chr3:509:-", false, new[] { "r3", "r10" }, new[] { "r0", "r6", "r9" }),
            ("A--C", true, "chr1:300:+", "chr3:503:+", null, Array.Empty<string>(), Array.Empty<string>()),
            ("H--C", false, "chr2:102:-", "chr3:500:+", null, new[] { "r4/2", "r0/1", "r2/2", "r6/1" }, new[] { "r3", "r12", "r1" }),
            ("C--G", true, "chr1:104:-", "chr3:503:+", null, new[] { "r13/1", "r4" }, Array.Empty<string>()),
            ("B--C", true, "chr1:102:-", "chr3:509:+", null, new[] { "r4/2", "r0" }, Array.Empty<string>()),
            ("D--C", true, "chr1:102:+", "chr3:505:-", null, new[] { "r3/2", "r9", "r0" }, new[] { "r1", "r8", "r10" }),
            ("E--F", true, "chr2:107:-", "chr3:500:-", null, new[] { "r13", "r10/2", "r0", "r2/2", "r9" }, Array.Empty<string>()),
            ("F--A", false, "chr1:102:+", "chr3:509:-", false, new[] { "r6/2", "r11/1", "r1", "r10/2" }, new[] { "r5" }),
            ("B--D", false, "chr1:100:+", "chr3:505:+", false, new[] { "r0", "r2/2", "r9/2", "r13/1", "r10/2" }, new[] { "r6", "r5", "r1", "r12" }),
            ("B--E", true, "chr1:300:+", "chr3:900:+", null, new[] { "r13", "r11/2", "r12", "r10", "r1/1" }, new[] { "r3", "r5", "r9" }),
            ("H--A", true, "chr2:110:+", "chr3:509:-", false, new[] { "r6/2", "r0/2", "r12", "r5" }, Array.Empty<string>()),
            ("A--E", false, "chr1:107:+", "chr3:900:+", null, new[] { "r10/2", "r3/1" }, Array.Empty<string>()),
            ("H--F", true, "chr1:107:-", "chr3:500:-", false, new[] { "r10" }, new[] { "r13", "r6", "r12" }),
            ("F--C", true, "chr2:107:-", "chr3:503:+", null, new[] { "r13", "r5/1", "r6" }, new[] { "r11", "r4" }),
            ("H--G", false, "chr1:102:+", "chr3:503:-", null, new[] { "r10/2", "r5", "r1/2", "r13/2" }, new[] { "r0", "r7" }),
            ("F--G", true, "chr1:102:-", "chr3:503:+", null, new[] { "r5/2", "r9/1" }, new[] { "r8", "r2" })
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr1", 1000, 1300), ("B", "chr2", 100, 200), ("C", "chr1", 200, 300), ("D", "chr1", 200, 300), ("E", "chr1", 150, 250), ("F", "chr1", 400, 1200), ("G", "chr2", 400, 1200), ("H", "chr1", 400, 500) }, new[] { "B--F", "C--A", "D--B", "F--G", "G--E", "G--H", "H--F" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("F--C", true, "chr1:110:-", "chr3:500:+", null, new[] { "r10/1" }, Array.Empty<string>()),
            ("D--B", false, "chr1:100:-", "chr3:500:+", false, new[] { "r3", "r11/2", "r9" }, new[] { "r4", "r8", "r6", "r7" }),
            ("G--H", true, "chr1:300:+", "chr3:509:-", null, new[] { "r3", "r2/2" }, new[] { "r12", "r5", "r1", "r9" }),
            ("C--G", true, "chr1:110:+", "chr3:503:-", null, new[] { "r10", "r3/2", "r7", "r4", "r9" }, new[] { "r1" }),
            ("A--D", false, "chr1:107:-", "chr3:900:-", true, new[] { "r12/1", "r1/1", "r4/2" }, Array.Empty<string>()),
            ("B--H", false, "chr2:104:+", "chr3:500:-", null, new[] { "r10/1", "r12" }, new[] { "r8", "r3" }),
            ("E--H", true, "chr1:300:-", "chr3:509:-", false, new[] { "r10", "r8" }, new[] { "r0", "r12", "r7", "r11" }),
            ("A--D", true, "chr2:110:+", "chr3:500:+", true, new[] { "r8", "r6" }, Array.Empty<string>()),
            ("B--H", true, "chr2:110:+", "chr3:509:-", true, new[] { "r2", "r12", "r9/2", "r4", "r6" }, new[] { "r1", "r10" }),
            ("H--C", true, "chr1:110:+", "chr3:509:-", false, new[] { "r9", "r8/1", "r13", "r2" }, new[] { "r1", "r10" }),
            ("F--D", true, "chr2:110:-", "chr3:503:-", null, new[] { "r11/1", "r3", "r12" }, new[] { "r10" }),
            ("E--A", false, "chr1:100:-", "chr3:509:+", null, new[] { "r9/1", "r3/1", "r0/1" }, Array.Empty<string>()),
            ("F--D", true, "chr1:110:-", "chr3:503:+", true, new[] { "r4/2", "r12/1" }, new[] { "r7", "r2", "r11" }),
            ("F--A", true, "chr1:104:-", "chr3:505:-", null, new[] { "r1", "r12", "r13", "r9/1" }, Array.Empty<string>()),
            ("H--F", false, "chr2:300:+", "chr3:505:-", null, new[] { "r6", "r4" }, Array.Empty<string>())
        }),
        new PerlSet(new (string, string, long, long)[] { ("A", "chr1", 100, 900), ("B", "chr2", 400, 1200), ("C", "chr1", 1000, 1800), ("D", "chr1", 400, 500), ("E", "chr1", 150, 250), ("F", "chr1", 150, 950), ("G", "chr1", 150, 250), ("H", "chr2", 400, 500) }, new[] { "A--C", "A--G", "C--E", "E--A", "E--B", "E--C", "E--F", "E--G", "F--G" }, new (string, bool, string, string, bool?, string[], string[])[]
        {
            ("E--A", true, "chr2:300:+", "chr3:900:-", false, new[] { "r10/1", "r9/1", "r13" }, new[] { "r0", "r7" }),
            ("B--C", true, "chr1:300:+", "chr3:505:+", false, new[] { "r7/1", "r11/2", "r12/1" }, new[] { "r9", "r6", "r13" }),
            ("B--G", true, "chr1:100:+", "chr3:509:+", true, new[] { "r11/2", "r10" }, Array.Empty<string>()),
            ("D--G", true, "chr1:104:-", "chr3:505:-", true, new[] { "r8", "r10", "r6", "r3", "r13" }, new[] { "r9" }),
            ("H--C", false, "chr1:102:-", "chr3:500:+", false, new[] { "r1/1", "r12", "r8/2", "r3", "r6" }, Array.Empty<string>()),
            ("D--B", false, "chr2:100:+", "chr3:900:-", false, new[] { "r8", "r0/1", "r3", "r12/2" }, new[] { "r1", "r7", "r11" }),
            ("G--H", true, "chr1:102:-", "chr3:500:+", null, new[] { "r8/1", "r11/2", "r10/1", "r3", "r0" }, new[] { "r5", "r12", "r4" }),
            ("A--E", false, "chr1:100:+", "chr3:505:-", false, new[] { "r11/2", "r0/1" }, new[] { "r5" }),
            ("A--G", false, "chr2:107:-", "chr3:503:+", false, new[] { "r0", "r13/2", "r12/2" }, Array.Empty<string>()),
            ("E--H", true, "chr1:102:-", "chr3:503:-", true, new[] { "r3/1" }, new[] { "r1" }),
            ("E--B", false, "chr1:110:-", "chr3:500:-", true, new[] { "r8", "r11/1" }, new[] { "r2", "r4", "r7" }),
            ("B--F", true, "chr1:102:+", "chr3:503:+", false, Array.Empty<string>(), Array.Empty<string>()),
            ("C--E", false, "chr2:100:+", "chr3:509:+", false, new[] { "r1", "r11/2" }, new[] { "r0", "r12", "r8" }),
            ("D--F", false, "chr2:300:+", "chr3:505:-", true, Array.Empty<string>(), Array.Empty<string>()),
            ("E--H", false, "chr1:100:+", "chr3:900:+", false, Array.Empty<string>(), Array.Empty<string>()),
            ("B--C", false, "chr2:102:+", "chr3:500:-", true, new[] { "r4", "r11/2" }, Array.Empty<string>()),
            ("C--E", false, "chr1:102:+", "chr3:505:+", false, new[] { "r6", "r13/1" }, Array.Empty<string>()),
            ("F--B", false, "chr1:102:+", "chr3:503:-", true, new[] { "r11" }, Array.Empty<string>()),
            ("H--E", false, "chr1:107:+", "chr3:509:+", false, new[] { "r11", "r8/2", "r5/1", "r4/1" }, new[] { "r2", "r9", "r6", "r12" }),
            ("H--D", true, "chr2:110:-", "chr3:500:+", null, new[] { "r7", "r4/2", "r8/2", "r9/1" }, new[] { "r1", "r2", "r11" }),
            ("D--H", true, "chr1:300:-", "chr3:500:-", null, new[] { "r9/1" }, new[] { "r5" }),
            ("D--H", true, "chr2:110:+", "chr3:505:+", null, Array.Empty<string>(), Array.Empty<string>()),
            ("E--B", true, "chr2:300:-", "chr3:505:-", null, new[] { "r6" }, new[] { "r4", "r0", "r9", "r3" })
        }),
    };

    // (set, [minJ, minSum, minSpanOnly, requireLdas, singlePerBreakpoint, maxPromiscuity, minPctDominant, aggregateDist, excludeOverlapCheck,
    //  minAltPctJunction, skipEM, totalFragments], expected "name|left|right|J|S|est_J|est_S|FFPM;...")
    private static readonly (int Set, double[] P, string Expected)[] Runs =
    {
        (0, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "F--A|chr1:104:+|chr3:500:-|4|4|3.19|2.40|NA;H--A|chr2:300:-|chr3:509:-|2|1|1.07|1.00|NA;B--D|chr1:104:+|chr3:503:+|4|3|0.39|0.37|NA;G--B|chr2:104:-|chr3:503:+|3|3|0.30|0.13|NA;C--D|chr1:300:+|chr3:500:-|2|3|0.01|0.01|NA;F--E|chr1:107:+|chr3:503:+|3|2|0.00|0.00|NA;H--B|chr1:104:+|chr3:505:+|3|1|0.00|0.00|NA;H--D|chr1:110:-|chr3:900:-|3|1|0.00|0.00|NA"),
        (0, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "F--A|chr1:104:+|chr3:500:-|4|4|3.21|2.42|5.63;H--A|chr2:300:-|chr3:509:-|2|1|1.00|0.92|1.92;G--B|chr2:104:-|chr3:503:+|3|3|0.38|0.16|0.54;B--D|chr1:104:+|chr3:503:+|4|3|0.29|0.28|0.57;F--E|chr1:107:+|chr3:503:+|3|2|0.00|0.00|0;H--B|chr1:104:+|chr3:505:+|3|1|0.00|0.00|0"),
        (0, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "F--A|chr1:104:+|chr3:500:-|4|4|3.19|2.40|45.2793;H--A|chr2:300:-|chr3:509:-|2|1|1.07|1.00|16.7672;B--D|chr1:104:+|chr3:503:+|4|3|0.39|0.37|6.156;G--B|chr2:104:-|chr3:503:+|3|3|0.30|0.13|3.483;C--D|chr1:300:+|chr3:500:-|2|3|0.01|0.01|0.162;F--E|chr1:107:+|chr3:503:+|3|2|0.00|0.00|0;H--B|chr1:104:+|chr3:505:+|3|1|0.00|0.00|0;H--D|chr1:110:-|chr3:900:-|3|1|0.00|0.00|0"),
        (0, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "F--A|chr1:104:+|chr3:500:-|4|4|3.20|2.42|0.1124;H--A|chr2:300:-|chr3:509:-|2|1|1.00|0.92|0.0384;G--B|chr2:104:-|chr3:503:+|3|3|0.38|0.16|0.0108;B--D|chr1:104:+|chr3:503:+|4|3|0.29|0.28|0.0114;F--E|chr1:107:+|chr3:503:+|3|2|0.00|0.00|0"),
        (0, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "F--A|chr1:104:+|chr3:500:-|4|4|3.19|2.40|5.59;H--A|chr2:300:-|chr3:509:-|2|1|1.07|1.00|2.07;B--D|chr1:104:+|chr3:503:+|4|3|0.39|0.37|0.76;G--B|chr2:104:-|chr3:503:+|3|3|0.30|0.13|0.43;C--D|chr1:300:+|chr3:500:-|2|3|0.01|0.01|0.02;F--E|chr1:107:+|chr3:503:+|3|2|0.00|0.00|0;H--B|chr1:104:+|chr3:505:+|3|1|0.00|0.00|0;H--D|chr1:110:-|chr3:900:-|3|1|0.00|0.00|0"),
        (0, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "F--A|chr1:104:+|chr3:500:-|4|4|NA|NA|8;B--D|chr1:104:+|chr3:503:+|4|3|NA|NA|7;G--B|chr2:104:-|chr3:503:+|3|3|NA|NA|6;F--E|chr1:107:+|chr3:503:+|3|2|NA|NA|5;H--B|chr1:104:+|chr3:505:+|3|1|NA|NA|4;H--D|chr1:110:-|chr3:900:-|3|1|NA|NA|4;C--D|chr1:300:+|chr3:500:-|2|3|NA|NA|5;H--A|chr2:300:-|chr3:509:-|2|1|NA|NA|3"),
        (0, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "F--A|chr1:104:+|chr3:500:-|4|4|3.19|2.40|798571.4286;H--A|chr2:300:-|chr3:509:-|2|1|1.07|1.00|295714.2858;B--D|chr1:104:+|chr3:503:+|4|3|0.39|0.37|108571.4286;G--B|chr2:104:-|chr3:503:+|3|3|0.30|0.13|61428.5715;C--D|chr1:300:+|chr3:500:-|2|3|0.01|0.01|2857.1428;F--E|chr1:107:+|chr3:503:+|3|2|0.00|0.00|0;H--B|chr1:104:+|chr3:505:+|3|1|0.00|0.00|0;H--D|chr1:110:-|chr3:900:-|3|1|0.00|0.00|0"),
        (1, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "H--C|chr2:300:+|chr3:900:-|3|4|2.08|2.41|NA;F--H|chr1:104:+|chr3:505:-|5|2|2.01|0.63|NA;A--H|chr1:110:+|chr3:503:-|5|2|1.09|0.30|NA;E--B|chr1:107:+|chr3:500:-|3|0|0.00|0.00|NA;E--D|chr1:110:-|chr3:509:+|3|2|0.00|0.00|NA;F--B|chr1:110:-|chr3:900:-|4|1|0.00|0.00|NA"),
        (1, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "H--C|chr2:300:+|chr3:900:-|3|4|2.08|2.41|4.49;F--H|chr1:104:+|chr3:505:-|5|2|2.01|0.63|2.64;A--H|chr1:110:+|chr3:503:-|5|2|1.09|0.30|1.39;D--E|chr1:300:+|chr3:500:+|5|0|0.00|0.00|0;E--B|chr1:107:+|chr3:500:-|3|0|0.00|0.00|0;E--D|chr1:110:-|chr3:509:+|3|2|0.00|0.00|0;F--B|chr1:110:-|chr3:900:-|4|1|0.00|0.00|0"),
        (1, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "H--C|chr2:300:+|chr3:900:-|3|4|2.08|2.41|36.3692;F--H|chr1:104:+|chr3:505:-|5|2|2.01|0.63|21.3841;A--H|chr1:110:+|chr3:503:-|5|2|1.09|0.30|11.2591;E--B|chr1:107:+|chr3:500:-|3|0|0.00|0.00|0;E--D|chr1:110:-|chr3:509:+|3|2|0.00|0.00|0;F--B|chr1:110:-|chr3:900:-|4|1|0.00|0.00|0"),
        (1, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "H--C|chr2:300:+|chr3:900:-|3|4|2.08|2.41|0.0898;F--H|chr1:104:+|chr3:505:-|5|2|2.01|0.63|0.0528;A--H|chr1:110:+|chr3:503:-|5|2|1.09|0.30|0.0278;D--E|chr1:300:+|chr3:500:+|5|0|0.00|0.00|0;E--B|chr1:107:+|chr3:500:-|3|0|0.00|0.00|0;E--D|chr1:110:-|chr3:509:+|3|2|0.00|0.00|0"),
        (1, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "H--C|chr2:300:+|chr3:900:-|3|4|2.08|2.41|4.49;F--H|chr1:104:+|chr3:505:-|5|2|2.01|0.63|2.64;A--H|chr1:110:+|chr3:503:-|5|2|1.09|0.30|1.39;E--B|chr1:107:+|chr3:500:-|3|0|0.00|0.00|0;E--D|chr1:110:-|chr3:509:+|3|2|0.00|0.00|0;F--B|chr1:110:-|chr3:900:-|4|1|0.00|0.00|0"),
        (1, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "F--H|chr1:104:+|chr3:505:-|5|2|NA|NA|7;A--D|chr2:100:+|chr3:505:-|4|3|NA|NA|7;F--B|chr1:110:-|chr3:900:-|4|1|NA|NA|5;H--C|chr2:300:+|chr3:900:-|3|4|NA|NA|7;E--D|chr1:110:-|chr3:509:+|3|2|NA|NA|5;E--B|chr1:107:+|chr3:500:-|3|0|NA|NA|3"),
        (1, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "H--C|chr2:300:+|chr3:900:-|3|4|2.08|2.41|641428.5714;F--H|chr1:104:+|chr3:505:-|5|2|2.01|0.63|377142.8571;A--H|chr1:110:+|chr3:503:-|5|2|1.09|0.30|198571.4286;E--B|chr1:107:+|chr3:500:-|3|0|0.00|0.00|0;E--D|chr1:110:-|chr3:509:+|3|2|0.00|0.00|0;F--B|chr1:110:-|chr3:900:-|4|1|0.00|0.00|0"),
        (2, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "G--H|chr1:100:+|chr3:500:-|5|4|2.24|1.66|NA;D--B|chr1:104:-|chr3:900:+|4|4|1.96|1.64|NA;C--D|chr2:110:+|chr3:500:-|5|3|1.91|1.46|NA;C--G|chr2:104:+|chr3:500:+|4|2|1.56|0.52|NA;C--G|chr1:110:-|chr3:500:+|5|2|0.74|0.24|NA;E--F|chr2:107:-|chr3:900:+|3|2|0.00|0.00|NA;E--H|chr1:300:+|chr3:500:+|1|4|0.00|0.00|NA;G--D|chr1:104:-|chr3:900:-|3|3|0.00|0.00|NA"),
        (2, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "G--H|chr1:100:+|chr3:500:-|5|4|2.24|1.66|3.9;D--B|chr1:104:-|chr3:900:+|4|4|1.96|1.64|3.6;C--D|chr2:110:+|chr3:500:-|5|3|1.91|1.46|3.37;C--G|chr2:104:+|chr3:500:+|4|2|1.56|0.52|2.08;C--G|chr1:110:-|chr3:500:+|5|2|0.74|0.24|0.98;E--F|chr2:107:-|chr3:900:+|3|2|0.01|0.00|0.01;E--H|chr1:300:+|chr3:500:+|1|4|0.00|0.00|0;F--C|chr1:110:+|chr3:503:+|5|0|0.00|0.00|0"),
        (2, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "G--H|chr1:100:+|chr3:500:-|5|4|2.24|1.66|31.5902;D--B|chr1:104:-|chr3:900:+|4|4|1.96|1.64|29.1602;C--D|chr2:110:+|chr3:500:-|5|3|1.91|1.46|27.2972;C--G|chr2:104:+|chr3:500:+|4|2|1.56|0.52|16.8481;C--G|chr1:110:-|chr3:500:+|5|2|0.74|0.24|7.938;E--F|chr2:107:-|chr3:900:+|3|2|0.00|0.00|0;E--H|chr1:300:+|chr3:500:+|1|4|0.00|0.00|0;G--D|chr1:104:-|chr3:900:-|3|3|0.00|0.00|0"),
        (2, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "G--H|chr1:100:+|chr3:500:-|5|4|2.24|1.66|0.078;D--B|chr1:104:-|chr3:900:+|4|4|1.96|1.64|0.072;C--D|chr2:110:+|chr3:500:-|5|3|1.91|1.46|0.0674;C--G|chr2:104:+|chr3:500:+|4|2|1.56|0.52|0.0416;E--F|chr2:107:-|chr3:900:+|3|2|0.01|0.00|0.0002"),
        (2, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "G--H|chr1:100:+|chr3:500:-|5|4|2.24|1.66|3.9;D--B|chr1:104:-|chr3:900:+|4|4|1.97|1.65|3.62;C--D|chr2:110:+|chr3:500:-|5|3|1.91|1.46|3.37;C--G|chr2:104:+|chr3:500:+|4|2|1.57|0.52|2.09;C--G|chr1:110:-|chr3:500:+|5|2|0.72|0.23|0.95;G--H|chr1:300:-|chr3:900:-|3|4|0.01|0.01|0.02;E--F|chr2:107:-|chr3:900:+|3|2|0.00|0.00|0;E--H|chr1:300:+|chr3:500:+|1|4|0.00|0.00|0;G--D|chr1:104:-|chr3:900:-|3|3|0.00|0.00|0"),
        (2, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "G--H|chr1:100:+|chr3:500:-|5|4|NA|NA|9;C--D|chr2:110:+|chr3:500:-|5|3|NA|NA|8;C--G|chr1:110:-|chr3:500:+|5|2|NA|NA|7;D--B|chr1:104:-|chr3:900:+|4|4|NA|NA|8;C--G|chr2:104:+|chr3:500:+|4|2|NA|NA|6;G--H|chr1:300:-|chr3:900:-|3|4|NA|NA|7;G--D|chr1:104:-|chr3:900:-|3|3|NA|NA|6;E--F|chr2:107:-|chr3:900:+|3|2|NA|NA|5;E--H|chr1:300:+|chr3:500:+|1|4|NA|NA|5"),
        (2, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "G--H|chr1:100:+|chr3:500:-|5|4|2.26|1.64|557142.8572;D--B|chr1:104:-|chr3:900:+|4|4|2.21|1.80|572857.1428;C--D|chr2:110:+|chr3:500:-|5|3|2.05|1.77|545714.2858;C--G|chr2:104:+|chr3:500:+|4|2|1.59|0.58|310000;E--F|chr2:107:-|chr3:900:+|3|2|0.00|0.00|0;E--H|chr1:300:+|chr3:500:+|1|4|0.00|0.00|0;G--D|chr1:104:-|chr3:900:-|3|3|0.00|0.00|0"),
        (3, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "F--C|chr1:100:+|chr3:503:+|5|4|2.58|2.24|NA;G--B|chr1:110:+|chr3:900:+|5|3|2.83|1.13|NA;H--D|chr1:107:-|chr3:505:+|4|2|1.48|0.68|NA;F--A|chr1:104:+|chr3:900:+|4|4|1.06|0.84|NA;E--C|chr1:100:-|chr3:500:-|5|3|0.76|0.39|NA;B--G|chr1:110:-|chr3:900:-|3|3|0.00|0.00|NA;D--H|chr1:110:+|chr3:503:+|5|1|0.00|0.00|NA;G--H|chr2:107:+|chr3:505:-|4|0|0.00|0.00|NA;H--A|chr2:107:+|chr3:500:+|2|1|0.00|0.00|NA"),
        (3, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "F--C|chr1:100:+|chr3:503:+|5|4|2.60|2.26|4.86;G--B|chr1:110:+|chr3:900:+|5|3|2.83|1.13|3.96;H--D|chr1:107:-|chr3:505:+|4|2|1.48|0.68|2.16;F--A|chr1:104:+|chr3:900:+|4|4|1.07|0.84|1.91;E--C|chr1:100:-|chr3:500:-|5|3|0.73|0.37|1.1;D--F|chr2:107:+|chr3:505:-|5|0|0.01|0.00|0.01;B--G|chr1:110:-|chr3:900:-|3|3|0.00|0.00|0;B--H|chr1:300:-|chr3:900:-|4|0|0.00|0.00|0;D--H|chr1:110:+|chr3:503:+|5|1|0.00|0.00|0;H--A|chr2:107:+|chr3:500:+|2|1|0.00|0.00|0"),
        (3, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "F--C|chr1:100:+|chr3:503:+|5|4|2.58|2.24|39.0422;G--B|chr1:110:+|chr3:900:+|5|3|2.83|1.13|32.0762;H--D|chr1:107:-|chr3:505:+|4|2|1.48|0.68|17.4961;F--A|chr1:104:+|chr3:900:+|4|4|1.06|0.84|15.3901;E--C|chr1:100:-|chr3:500:-|5|3|0.77|0.39|9.396;B--G|chr1:110:-|chr3:900:-|3|3|0.00|0.00|0;C--E|chr1:107:-|chr3:505:+|3|1|0.00|0.00|0;D--H|chr1:110:+|chr3:503:+|5|1|0.00|0.00|0;G--H|chr2:107:+|chr3:505:-|4|0|0.00|0.00|0;H--A|chr2:107:+|chr3:500:+|2|1|0.00|0.00|0"),
        (3, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "F--C|chr1:100:+|chr3:503:+|5|4|2.60|2.26|0.0972;G--B|chr1:110:+|chr3:900:+|5|3|2.83|1.13|0.0792;H--D|chr1:107:-|chr3:505:+|4|2|1.48|0.68|0.0432;F--A|chr1:104:+|chr3:900:+|4|4|1.07|0.84|0.0382;E--C|chr1:100:-|chr3:500:-|5|3|0.73|0.37|0.022"),
        (3, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "F--C|chr1:100:+|chr3:503:+|5|4|2.58|2.24|4.82;G--B|chr1:110:+|chr3:900:+|5|3|2.83|1.13|3.96;H--D|chr1:107:-|chr3:505:+|4|2|1.48|0.68|2.16;F--A|chr1:104:+|chr3:900:+|4|4|1.06|0.84|1.9;E--C|chr1:100:-|chr3:500:-|5|3|0.76|0.39|1.15;B--G|chr1:110:-|chr3:900:-|3|3|0.00|0.00|0;D--H|chr1:110:+|chr3:503:+|5|1|0.00|0.00|0;G--H|chr2:107:+|chr3:505:-|4|0|0.00|0.00|0;H--A|chr2:107:+|chr3:500:+|2|1|0.00|0.00|0"),
        (3, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "F--C|chr1:100:+|chr3:503:+|5|4|NA|NA|9;E--C|chr1:100:-|chr3:500:-|5|3|NA|NA|8;G--B|chr1:110:+|chr3:900:+|5|3|NA|NA|8;D--H|chr1:110:+|chr3:503:+|5|1|NA|NA|6;F--A|chr1:104:+|chr3:900:+|4|4|NA|NA|8;H--D|chr1:107:-|chr3:505:+|4|2|NA|NA|6;G--B|chr1:104:+|chr3:509:+|3|4|NA|NA|7;G--H|chr2:107:+|chr3:505:-|4|0|NA|NA|4;B--G|chr1:110:-|chr3:900:-|3|3|NA|NA|6;H--A|chr2:107:+|chr3:500:+|2|1|NA|NA|3"),
        (3, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "F--C|chr1:100:+|chr3:503:+|5|4|2.58|2.24|688571.4286;G--B|chr1:110:+|chr3:900:+|5|3|2.83|1.13|565714.2857;H--D|chr1:107:-|chr3:505:+|4|2|1.48|0.68|308571.4285;F--A|chr1:104:+|chr3:900:+|4|4|1.06|0.84|271428.5714;E--C|chr1:100:-|chr3:500:-|5|3|0.77|0.39|165714.2857;B--G|chr1:110:-|chr3:900:-|3|3|0.00|0.00|0;C--E|chr1:107:-|chr3:505:+|3|1|0.00|0.00|0;D--H|chr1:110:+|chr3:503:+|5|1|0.00|0.00|0;G--H|chr2:107:+|chr3:505:-|4|0|0.00|0.00|0;H--A|chr2:107:+|chr3:500:+|2|1|0.00|0.00|0"),
        (4, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "E--G|chr1:104:+|chr3:509:+|5|3|4.59|2.10|NA;G--A|chr2:300:-|chr3:503:-|5|2|3.30|1.36|NA;B--H|chr1:104:+|chr3:900:+|4|0|0.00|0.00|NA"),
        (4, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "E--G|chr1:104:+|chr3:509:+|5|3|4.59|2.10|6.69;G--A|chr2:300:-|chr3:503:-|5|2|3.30|1.36|4.66;B--H|chr1:104:+|chr3:900:+|4|0|0.00|0.00|0"),
        (4, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "E--G|chr1:104:+|chr3:509:+|5|3|4.59|2.10|54.1893;G--A|chr2:300:-|chr3:503:-|5|2|3.30|1.36|37.7463;B--H|chr1:104:+|chr3:900:+|4|0|0.00|0.00|0"),
        (4, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "E--G|chr1:104:+|chr3:509:+|5|3|4.59|2.10|0.1338;G--A|chr2:300:-|chr3:503:-|5|2|3.30|1.36|0.0932;B--H|chr1:104:+|chr3:900:+|4|0|0.00|0.00|0;F--E|chr1:107:-|chr3:500:+|0|1|0.00|0.00|0"),
        (4, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "E--G|chr1:104:+|chr3:509:+|5|3|4.59|2.10|6.69;G--A|chr2:300:-|chr3:503:-|5|2|3.30|1.36|4.66;B--H|chr1:104:+|chr3:900:+|4|0|0.00|0.00|0"),
        (4, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "E--G|chr1:104:+|chr3:509:+|5|3|NA|NA|8;G--A|chr2:300:-|chr3:503:-|5|2|NA|NA|7;B--H|chr1:104:+|chr3:900:+|4|0|NA|NA|4"),
        (4, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "E--G|chr1:104:+|chr3:509:+|5|3|4.59|2.10|955714.2857;G--A|chr2:300:-|chr3:503:-|5|2|3.30|1.36|665714.2857;B--H|chr1:104:+|chr3:900:+|4|0|0.00|0.00|0"),
        (5, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "F--C|chr1:107:+|chr3:505:+|8|3|5.52|1.66|NA;B--E|chr1:100:-|chr3:900:+|4|3|1.10|0.71|NA;D--G|chr1:102:-|chr3:900:-|5|1|0.00|0.00|NA;E--G|chr1:107:-|chr3:503:+|2|4|0.00|0.00|NA;G--A|chr1:110:-|chr3:900:+|2|2|0.00|0.00|NA;H--A|chr1:102:+|chr3:503:-|3|2|0.00|0.00|NA"),
        (5, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "F--C|chr1:107:+|chr3:505:+|8|3|5.61|1.71|7.32;E--F|chr1:100:-|chr3:900:+|5|0|0.13|0.00|0.13;E--G|chr1:107:-|chr3:503:+|2|4|0.00|0.00|0;G--A|chr1:110:-|chr3:900:+|2|2|0.00|0.00|0;H--A|chr1:102:+|chr3:503:-|3|2|0.00|0.00|0"),
        (5, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "F--C|chr1:107:+|chr3:505:+|5|3|3.01|2.07|41.1483;B--E|chr1:100:-|chr3:900:+|4|3|2.14|2.02|33.6962;D--G|chr1:102:-|chr3:900:-|5|1|0.00|0.00|0;E--G|chr1:107:-|chr3:503:+|2|4|0.00|0.00|0;G--A|chr1:110:-|chr3:900:+|2|2|0.00|0.00|0;H--A|chr1:102:+|chr3:503:-|3|2|0.00|0.00|0"),
        (5, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "F--C|chr1:107:+|chr3:505:+|5|3|2.57|1.98|0.091;E--F|chr1:100:-|chr3:900:+|5|0|1.89|0.00|0.0378;F--C|chr1:107:+|chr3:500:+|5|1|0.78|0.12|0.018;E--G|chr1:107:-|chr3:503:+|2|4|0.00|0.00|0;G--A|chr1:110:-|chr3:900:+|2|2|0.00|0.00|0;H--A|chr1:102:+|chr3:503:-|3|2|0.00|0.00|0"),
        (5, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "F--C|chr1:107:+|chr3:505:+|8|3|5.52|1.66|7.18;B--E|chr1:100:-|chr3:900:+|4|3|1.10|0.71|1.81;D--G|chr1:102:-|chr3:900:-|5|1|0.00|0.00|0;E--G|chr1:107:-|chr3:503:+|2|4|0.00|0.00|0;G--A|chr1:110:-|chr3:900:+|2|2|0.00|0.00|0;H--A|chr1:102:+|chr3:503:-|3|2|0.00|0.00|0"),
        (5, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "F--C|chr1:107:+|chr3:505:+|8|3|NA|NA|11;D--G|chr1:102:-|chr3:900:-|5|1|NA|NA|6;B--E|chr1:100:-|chr3:900:+|4|3|NA|NA|7;H--A|chr1:102:+|chr3:503:-|3|2|NA|NA|5;E--G|chr1:107:-|chr3:503:+|2|4|NA|NA|6;B--F|chr1:110:-|chr3:503:-|2|3|NA|NA|5;G--A|chr1:110:-|chr3:900:+|2|2|NA|NA|4"),
        (5, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "F--C|chr1:107:+|chr3:505:+|5|3|3.01|2.07|725714.2857;B--E|chr1:100:-|chr3:900:+|4|3|2.14|2.02|594285.7143;D--G|chr1:102:-|chr3:900:-|5|1|0.00|0.00|0;E--G|chr1:107:-|chr3:503:+|2|4|0.00|0.00|0;G--A|chr1:110:-|chr3:900:+|2|2|0.00|0.00|0;H--A|chr1:102:+|chr3:503:-|3|2|0.00|0.00|0"),
        (6, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "A--G|chr2:104:-|chr3:505:+|7|5|5.86|3.93|NA;E--C|chr2:110:+|chr3:505:-|5|4|1.53|0.65|NA;A--F|chr2:107:-|chr3:500:-|5|1|0.00|0.00|NA;C--B|chr1:107:-|chr3:505:+|2|2|0.00|0.00|NA;F--B|chr2:107:-|chr3:900:-|2|2|0.00|0.00|NA;G--A|chr1:107:-|chr3:500:+|5|2|0.00|0.00|NA"),
        (6, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "A--G|chr2:104:-|chr3:505:+|7|5|5.86|3.93|9.79;E--C|chr2:110:+|chr3:505:-|5|4|1.55|0.66|2.21;A--F|chr2:107:-|chr3:500:-|5|1|0.00|0.00|0;C--B|chr1:107:-|chr3:505:+|2|2|0.00|0.00|0;D--C|chr1:300:-|chr3:509:+|5|0|0.00|0.00|0;F--B|chr1:107:+|chr3:503:-|2|0|0.00|0.00|0;F--B|chr2:107:-|chr3:900:-|2|2|0.00|0.00|0;F--H|chr1:102:-|chr3:503:-|4|0|0.00|0.00|0;G--A|chr1:107:-|chr3:500:+|5|2|0.00|0.00|0"),
        (6, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "E--C|chr2:110:+|chr3:505:-|5|4|2.12|1.57|29.8892;H--F|chr1:100:+|chr3:503:+|5|3|0.07|0.06|1.053;C--B|chr1:107:-|chr3:505:+|2|2|0.00|0.00|0;F--B|chr2:107:-|chr3:900:-|2|2|0.00|0.00|0;G--A|chr1:107:-|chr3:500:+|5|2|0.00|0.00|0"),
        (6, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "DIED"),
        (6, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "A--G|chr2:104:-|chr3:505:+|7|5|5.86|3.93|9.79;E--C|chr2:110:+|chr3:505:-|5|4|1.53|0.65|2.18;A--F|chr2:107:-|chr3:500:-|5|1|0.00|0.00|0;C--B|chr1:107:-|chr3:505:+|2|2|0.00|0.00|0;F--B|chr2:107:-|chr3:900:-|2|2|0.00|0.00|0;G--A|chr1:107:-|chr3:500:+|5|2|0.00|0.00|0"),
        (6, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "E--C|chr2:110:+|chr3:505:-|5|4|NA|NA|9;G--A|chr1:107:-|chr3:500:+|5|2|NA|NA|7;A--F|chr2:107:-|chr3:500:-|5|1|NA|NA|6;H--E|chr1:100:+|chr3:505:+|4|2|NA|NA|6;C--B|chr1:107:-|chr3:505:+|2|2|NA|NA|4;F--B|chr2:107:-|chr3:900:-|2|2|NA|NA|4"),
        (6, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "E--C|chr2:110:+|chr3:505:-|5|4|2.12|1.57|527142.8572;H--F|chr1:100:+|chr3:503:+|5|3|0.07|0.06|18571.4286;C--B|chr1:107:-|chr3:505:+|2|2|0.00|0.00|0;F--B|chr2:107:-|chr3:900:-|2|2|0.00|0.00|0;G--A|chr1:107:-|chr3:500:+|5|2|0.00|0.00|0"),
        (7, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "F--H|chr1:100:+|chr3:505:+|5|4|2.94|3.61|NA;D--F|chr1:100:-|chr3:500:+|3|1|1.81|0.14|NA;H--A|chr1:102:-|chr3:503:+|5|2|0.46|0.22|NA;D--C|chr2:107:+|chr3:900:+|4|3|0.27|0.44|NA;A--G|chr1:107:-|chr3:900:-|2|1|0.00|0.00|NA"),
        (7, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "F--H|chr1:100:+|chr3:505:+|5|4|2.94|3.62|6.56;D--F|chr1:100:-|chr3:500:+|3|1|1.81|0.14|1.95;H--A|chr1:102:-|chr3:503:+|5|2|0.48|0.23|0.71;D--C|chr2:107:+|chr3:900:+|4|3|0.26|0.42|0.68;A--G|chr1:107:-|chr3:900:-|2|1|0.00|0.00|0;C--B|chr1:110:-|chr3:505:-|5|0|0.00|0.00|0;G--C|chr2:300:+|chr3:505:-|4|0|0.00|0.00|0"),
        (7, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "F--H|chr1:100:+|chr3:505:+|5|4|2.94|3.61|53.0554;D--F|chr1:100:-|chr3:500:+|3|1|1.81|0.14|15.7951;H--A|chr1:102:-|chr3:503:+|5|2|0.46|0.22|5.508;D--C|chr2:107:+|chr3:900:+|4|3|0.27|0.44|5.751;A--G|chr1:107:-|chr3:900:-|2|1|0.00|0.00|0"),
        (7, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "F--H|chr1:100:+|chr3:505:+|5|4|2.94|3.62|0.1312;D--F|chr1:100:-|chr3:500:+|3|1|1.81|0.14|0.039;H--A|chr1:102:-|chr3:503:+|5|2|0.48|0.23|0.0142;D--C|chr2:107:+|chr3:900:+|4|3|0.26|0.42|0.0136;A--G|chr1:107:-|chr3:900:-|2|1|0.00|0.00|0"),
        (7, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "F--H|chr1:100:+|chr3:505:+|5|4|2.94|3.61|6.55;D--F|chr1:100:-|chr3:500:+|3|1|1.81|0.14|1.95;H--A|chr1:102:-|chr3:503:+|5|2|0.46|0.22|0.68;D--C|chr2:107:+|chr3:900:+|4|3|0.27|0.44|0.71;A--G|chr1:107:-|chr3:900:-|2|1|0.00|0.00|0"),
        (7, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "F--H|chr1:100:+|chr3:505:+|5|4|NA|NA|9;H--A|chr1:102:-|chr3:503:+|5|2|NA|NA|7;D--C|chr2:107:+|chr3:900:+|4|3|NA|NA|7;A--G|chr1:107:-|chr3:900:-|2|1|NA|NA|3"),
        (7, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "F--H|chr1:100:+|chr3:505:+|5|4|2.94|3.61|935714.2857;D--F|chr1:100:-|chr3:500:+|3|1|1.81|0.14|278571.4286;H--A|chr1:102:-|chr3:503:+|5|2|0.46|0.22|97142.8571;D--C|chr2:107:+|chr3:900:+|4|3|0.27|0.44|101428.5715;A--G|chr1:107:-|chr3:900:-|2|1|0.00|0.00|0"),
        (8, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "C--A|chr2:110:-|chr3:509:+|3|4|2.84|2.57|NA;D--G|chr2:110:-|chr3:500:+|5|2|2.54|0.68|NA;E--H|chr2:300:-|chr3:500:+|5|2|2.11|1.65|NA;D--F|chr1:102:-|chr3:500:-|3|3|0.42|0.56|NA;F--H|chr1:110:+|chr3:500:+|3|2|0.00|0.00|NA"),
        (8, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "C--A|chr2:110:-|chr3:509:+|3|4|2.84|2.57|5.41;D--G|chr2:110:-|chr3:500:+|5|2|2.54|0.68|3.22;E--H|chr2:300:-|chr3:500:+|5|2|2.11|1.65|3.76;D--F|chr1:102:-|chr3:500:-|3|3|0.42|0.56|0.98;F--H|chr1:110:+|chr3:500:+|3|2|0.00|0.00|0"),
        (8, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "C--A|chr2:110:-|chr3:509:+|3|4|2.84|2.57|43.8212;D--G|chr2:110:-|chr3:500:+|5|2|2.54|0.68|26.0821;E--H|chr2:300:-|chr3:500:+|5|2|2.11|1.65|30.4562;D--F|chr1:102:-|chr3:500:-|3|3|0.42|0.56|7.938;F--H|chr1:110:+|chr3:500:+|3|2|0.00|0.00|0"),
        (8, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "C--A|chr2:110:-|chr3:509:+|3|4|2.84|2.57|0.1082;D--G|chr2:110:-|chr3:500:+|5|2|2.54|0.68|0.0644;E--H|chr2:300:-|chr3:500:+|5|2|2.11|1.65|0.0752;D--F|chr1:102:-|chr3:500:-|3|3|0.42|0.56|0.0196;E--B|chr2:300:+|chr3:505:-|0|4|0.00|0.00|0;F--H|chr1:110:+|chr3:500:+|3|2|0.00|0.00|0"),
        (8, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "C--A|chr2:110:-|chr3:509:+|3|4|2.84|2.57|5.41;D--G|chr2:110:-|chr3:500:+|5|2|2.54|0.68|3.22;E--H|chr2:300:-|chr3:500:+|5|2|2.11|1.65|3.76;D--F|chr1:102:-|chr3:500:-|3|3|0.42|0.56|0.98;F--H|chr1:110:+|chr3:500:+|3|2|0.00|0.00|0"),
        (8, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "D--G|chr2:110:-|chr3:500:+|5|2|NA|NA|7;E--H|chr2:300:-|chr3:500:+|5|2|NA|NA|7;C--A|chr2:110:-|chr3:509:+|3|4|NA|NA|7;D--F|chr1:102:-|chr3:500:-|3|3|NA|NA|6;F--H|chr1:110:+|chr3:500:+|3|2|NA|NA|5;B--H|chr1:110:+|chr3:500:-|3|0|NA|NA|3"),
        (8, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "C--A|chr2:110:-|chr3:509:+|3|4|2.84|2.57|772857.1428;D--G|chr2:110:-|chr3:500:+|5|2|2.54|0.68|460000;E--H|chr2:300:-|chr3:500:+|5|2|2.11|1.65|537142.8571;D--F|chr1:102:-|chr3:500:-|3|3|0.42|0.56|140000;F--H|chr1:110:+|chr3:500:+|3|2|0.00|0.00|0"),
        (9, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "B--H|chr2:104:-|chr3:509:+|5|4|3.69|2.32|NA;H--F|chr1:102:-|chr3:505:-|4|4|2.51|1.84|NA;A--C|chr1:104:+|chr3:509:+|4|4|1.19|0.70|NA;F--H|chr1:104:-|chr3:500:+|4|0|0.00|0.00|NA"),
        (9, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "B--H|chr2:104:-|chr3:509:+|5|4|3.69|2.32|6.01;H--F|chr1:102:-|chr3:505:-|4|4|2.51|1.84|4.35;A--C|chr1:104:+|chr3:509:+|4|4|1.19|0.70|1.89;D--C|chr2:300:+|chr3:900:-|3|0|0.00|0.00|0;F--H|chr1:104:-|chr3:500:+|4|0|0.00|0.00|0"),
        (9, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "B--H|chr2:104:-|chr3:509:+|5|4|3.69|2.32|48.6813;H--F|chr1:102:-|chr3:505:-|4|4|2.51|1.84|35.2352;A--C|chr1:104:+|chr3:509:+|4|4|1.19|0.70|15.3091"),
        (9, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "B--H|chr2:104:-|chr3:509:+|5|4|3.69|2.32|0.1202;H--F|chr1:102:-|chr3:505:-|4|4|2.51|1.84|0.087;A--C|chr1:104:+|chr3:509:+|4|4|1.19|0.70|0.0378;A--D|chr1:102:-|chr3:500:+|0|3|0.00|0.00|0;D--C|chr2:300:+|chr3:900:-|3|0|0.00|0.00|0;F--G|chr2:110:+|chr3:500:+|0|1|0.00|0.00|0;F--H|chr1:104:-|chr3:500:+|3|0|0.00|0.00|0;H--B|chr1:107:-|chr3:500:+|0|1|0.00|0.00|0"),
        (9, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "B--H|chr2:104:-|chr3:509:+|5|4|3.69|2.32|6.01;H--F|chr1:102:-|chr3:505:-|4|4|2.51|1.84|4.35;A--C|chr1:104:+|chr3:509:+|4|4|1.19|0.70|1.89;F--H|chr1:104:-|chr3:500:+|4|0|0.00|0.00|0"),
        (9, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "B--H|chr2:104:-|chr3:509:+|5|4|NA|NA|9;A--C|chr1:104:+|chr3:509:+|4|4|NA|NA|8;H--F|chr1:102:-|chr3:505:-|4|4|NA|NA|8;F--H|chr1:104:-|chr3:500:+|4|0|NA|NA|4;H--F|chr1:300:+|chr3:503:-|2|4|NA|NA|6"),
        (9, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "B--H|chr2:104:-|chr3:509:+|5|4|3.69|2.32|858571.4285;H--F|chr1:102:-|chr3:505:-|4|4|2.51|1.84|621428.5715;A--C|chr1:104:+|chr3:509:+|4|4|1.19|0.70|270000"),
        (10, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "G--C|chr2:100:-|chr3:900:-|5|0|3.09|0.00|NA;H--D|chr1:110:-|chr3:505:-|5|0|2.67|0.00|NA;B--E|chr1:100:-|chr3:900:-|3|3|1.95|1.11|NA;G--E|chr1:100:-|chr3:900:+|2|2|0.16|0.06|NA;A--G|chr1:107:+|chr3:503:-|4|0|0.04|0.00|NA;D--E|chr1:110:+|chr3:900:-|2|3|0.00|0.00|NA;H--A|chr1:300:-|chr3:500:+|2|1|0.00|0.00|NA"),
        (10, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "G--C|chr2:100:-|chr3:900:-|5|0|3.09|0.00|3.09;H--D|chr1:110:-|chr3:505:-|5|0|2.67|0.00|2.67;B--E|chr1:100:-|chr3:900:-|3|3|1.95|1.11|3.06;G--E|chr1:100:-|chr3:900:+|2|2|0.16|0.06|0.22;A--G|chr1:107:+|chr3:503:-|4|0|0.04|0.00|0.04;D--E|chr1:110:+|chr3:900:-|2|3|0.00|0.00|0;H--A|chr1:300:-|chr3:500:+|2|1|0.00|0.00|0"),
        (10, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "G--C|chr2:100:-|chr3:900:-|5|0|3.09|0.00|25.0292;H--D|chr1:110:-|chr3:505:-|5|0|2.67|0.00|21.6271;B--E|chr1:100:-|chr3:900:-|3|3|1.95|1.11|24.7862;G--E|chr1:100:-|chr3:900:+|2|2|0.16|0.06|1.782;A--G|chr1:107:+|chr3:503:-|4|0|0.04|0.00|0.324;D--E|chr1:110:+|chr3:900:-|2|3|0.00|0.00|0;H--A|chr1:300:-|chr3:500:+|2|1|0.00|0.00|0"),
        (10, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "G--C|chr2:100:-|chr3:900:-|5|0|3.09|0.00|0.0618;H--D|chr1:110:-|chr3:505:-|5|0|2.67|0.00|0.0534;B--E|chr1:100:-|chr3:900:-|3|3|1.96|1.12|0.0616;H--A|chr1:300:-|chr3:500:+|2|1|0.00|0.00|0"),
        (10, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "G--C|chr2:100:-|chr3:900:-|5|0|3.09|0.00|3.09;H--D|chr1:110:-|chr3:505:-|5|0|2.67|0.00|2.67;B--E|chr1:100:-|chr3:900:-|3|3|1.95|1.11|3.06;G--E|chr1:100:-|chr3:900:+|2|2|0.16|0.06|0.22;A--G|chr1:107:+|chr3:503:-|4|0|0.04|0.00|0.04;D--E|chr1:110:+|chr3:900:-|2|3|0.00|0.00|0;H--A|chr1:300:-|chr3:500:+|2|1|0.00|0.00|0"),
        (10, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "G--C|chr2:100:-|chr3:900:-|5|0|NA|NA|5;H--D|chr1:110:-|chr3:505:-|5|0|NA|NA|5;A--G|chr1:107:+|chr3:503:-|4|0|NA|NA|4;B--E|chr1:100:-|chr3:900:-|3|3|NA|NA|6;D--E|chr1:110:+|chr3:900:-|2|3|NA|NA|5;G--E|chr1:100:-|chr3:900:+|2|2|NA|NA|4;H--A|chr1:300:-|chr3:500:+|2|1|NA|NA|3"),
        (10, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "G--C|chr2:100:-|chr3:900:-|5|0|3.09|0.00|441428.5714;H--D|chr1:110:-|chr3:505:-|5|0|2.67|0.00|381428.5714;B--E|chr1:100:-|chr3:900:-|3|3|1.95|1.11|437142.8572;G--E|chr1:100:-|chr3:900:+|2|2|0.16|0.06|31428.5715;A--G|chr1:107:+|chr3:503:-|4|0|0.04|0.00|5714.2857;D--E|chr1:110:+|chr3:900:-|2|3|0.00|0.00|0;H--A|chr1:300:-|chr3:500:+|2|1|0.00|0.00|0"),
        (11, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "F--C|chr1:102:-|chr3:509:+|6|3|2.80|1.71|NA;D--B|chr1:100:+|chr3:900:+|5|3|1.81|1.21|NA;F--B|chr2:110:+|chr3:500:+|5|1|1.71|0.41|NA;E--C|chr2:300:-|chr3:509:-|4|2|0.02|0.01|NA"),
        (11, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "F--C|chr1:102:-|chr3:509:+|6|3|2.80|1.71|4.51;D--B|chr1:100:+|chr3:900:+|5|3|1.81|1.21|3.02;F--B|chr2:110:+|chr3:500:+|5|1|1.71|0.41|2.12;E--C|chr2:300:-|chr3:509:-|4|2|0.02|0.01|0.03;C--A|chr1:107:-|chr3:503:-|5|0|0.00|0.00|0"),
        (11, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "F--H|chr2:110:-|chr3:900:-|5|3|2.52|1.36|31.4282;D--B|chr1:100:+|chr3:900:+|5|3|2.24|1.64|31.4282;F--B|chr2:110:+|chr3:500:+|5|1|1.82|0.36|17.6581;E--C|chr2:300:-|chr3:509:-|4|2|0.13|0.08|1.701;H--E|chr1:110:-|chr3:503:+|2|0|0.00|0.00|0"),
        (11, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "F--H|chr2:110:-|chr3:900:-|5|3|2.52|1.36|0.0776;D--B|chr1:100:+|chr3:900:+|5|3|2.24|1.64|0.0776;F--B|chr2:110:+|chr3:500:+|5|1|1.82|0.36|0.0436;E--C|chr2:300:-|chr3:509:-|4|2|0.13|0.09|0.0044;C--A|chr1:107:-|chr3:503:-|5|0|0.00|0.00|0"),
        (11, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "F--C|chr1:102:-|chr3:509:+|6|3|2.80|1.71|4.51;D--B|chr1:100:+|chr3:900:+|5|3|1.81|1.21|3.02;F--B|chr2:110:+|chr3:500:+|5|1|1.71|0.41|2.12;E--C|chr2:300:-|chr3:509:-|4|2|0.02|0.01|0.03"),
        (11, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "F--C|chr1:102:-|chr3:509:+|6|3|NA|NA|9;D--B|chr1:100:+|chr3:900:+|5|3|NA|NA|8;F--B|chr2:110:+|chr3:500:+|5|1|NA|NA|6;E--C|chr2:300:-|chr3:509:-|4|2|NA|NA|6;H--E|chr1:110:-|chr3:503:+|2|0|NA|NA|2"),
        (11, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "F--H|chr2:110:-|chr3:900:-|5|3|2.52|1.36|554285.7143;D--B|chr1:100:+|chr3:900:+|5|3|2.24|1.64|554285.7143;F--B|chr2:110:+|chr3:500:+|5|1|1.82|0.36|311428.5714;E--C|chr2:300:-|chr3:509:-|4|2|0.13|0.08|30000;H--E|chr1:110:-|chr3:503:+|2|0|0.00|0.00|0"),
        (12, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "C--E|chr2:102:+|chr3:503:-|5|4|2.73|1.89|NA;E--G|chr2:102:+|chr3:500:-|7|2|2.26|1.05|NA;G--A|chr1:102:-|chr3:500:+|5|3|1.56|0.82|NA;A--F|chr1:107:-|chr3:505:-|5|1|1.51|0.23|NA;F--E|chr2:107:-|chr3:500:-|4|3|0.06|0.04|NA;E--C|chr1:100:-|chr3:503:-|4|1|0.00|0.00|NA"),
        (12, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "C--E|chr2:102:+|chr3:503:-|5|4|2.69|1.86|4.55;E--G|chr2:102:+|chr3:500:-|7|2|2.34|1.09|3.43;G--A|chr1:102:-|chr3:500:+|5|3|1.56|0.83|2.39;A--F|chr1:107:-|chr3:505:-|5|1|1.44|0.22|1.66;D--F|chr1:100:+|chr3:900:+|5|0|0.17|0.00|0.17;F--E|chr2:107:-|chr3:500:-|4|3|0.04|0.03|0.07;C--D|chr1:300:+|chr3:503:+|3|0|0.00|0.00|0;E--C|chr1:100:-|chr3:503:-|4|1|0.00|0.00|0"),
        (12, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "C--E|chr2:102:+|chr3:503:-|5|4|2.96|2.38|43.2543;G--A|chr1:102:-|chr3:500:+|5|3|2.32|1.64|32.0762;E--B|chr1:107:+|chr3:900:+|4|3|2.05|1.63|29.8082;F--E|chr2:107:-|chr3:500:-|4|3|0.45|0.22|5.427;A--F|chr1:107:-|chr3:505:-|5|1|0.08|0.02|0.81;E--C|chr1:100:-|chr3:503:-|4|1|0.00|0.00|0"),
        (12, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "C--E|chr2:102:+|chr3:503:-|5|4|2.96|2.38|0.1068;G--A|chr1:102:-|chr3:500:+|5|3|2.32|1.64|0.0792;E--B|chr1:107:+|chr3:900:+|4|3|2.05|1.63|0.0736;A--F|chr1:107:-|chr3:505:-|5|1|0.08|0.02|0.002;C--D|chr1:300:+|chr3:503:+|3|0|0.00|0.00|0"),
        (12, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "C--E|chr2:102:+|chr3:503:-|5|4|2.73|1.89|4.62;E--G|chr2:102:+|chr3:500:-|7|2|2.26|1.06|3.32;G--A|chr1:102:-|chr3:500:+|5|3|1.56|0.82|2.38;A--F|chr1:107:-|chr3:505:-|5|1|1.51|0.23|1.74;F--E|chr2:107:-|chr3:500:-|4|3|0.06|0.04|0.1;E--C|chr1:100:-|chr3:503:-|4|1|0.00|0.00|0"),
        (12, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "E--G|chr2:102:+|chr3:500:-|7|2|NA|NA|9;C--E|chr2:102:+|chr3:503:-|5|4|NA|NA|9;G--A|chr1:102:-|chr3:500:+|5|3|NA|NA|8;A--F|chr1:107:-|chr3:505:-|5|1|NA|NA|6;F--E|chr2:107:-|chr3:500:-|4|3|NA|NA|7;E--C|chr1:100:-|chr3:503:-|4|1|NA|NA|5;F--H|chr1:100:-|chr3:500:+|3|2|NA|NA|5;D--H|chr1:102:+|chr3:505:-|2|0|NA|NA|2"),
        (12, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "C--E|chr2:102:+|chr3:503:-|5|4|2.96|2.38|762857.1429;G--A|chr1:102:-|chr3:500:+|5|3|2.32|1.64|565714.2857;E--B|chr1:107:+|chr3:900:+|4|3|2.05|1.63|525714.2858;F--E|chr2:107:-|chr3:500:-|4|3|0.45|0.22|95714.2857;A--F|chr1:107:-|chr3:505:-|5|1|0.08|0.02|14285.7143;E--C|chr1:100:-|chr3:503:-|4|1|0.00|0.00|0"),
        (13, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "A--F|chr2:104:-|chr3:900:-|5|3|2.56|1.17|NA;F--B|chr1:300:-|chr3:503:+|4|4|0.34|0.33|NA;B--D|chr1:107:-|chr3:900:+|3|4|0.03|0.04|NA;A--E|chr1:300:-|chr3:503:-|3|4|0.00|0.00|NA;A--E|chr1:300:-|chr3:505:+|4|2|0.00|0.00|NA;B--A|chr1:100:-|chr3:503:-|4|1|0.00|0.00|NA;C--D|chr1:300:-|chr3:900:-|3|4|0.00|0.00|NA;C--F|chr1:300:+|chr3:503:-|5|2|0.00|0.00|NA;C--H|chr2:107:-|chr3:505:-|1|4|0.00|0.00|NA;E--G|chr2:110:-|chr3:503:-|4|1|0.00|0.00|NA;F--D|chr1:107:+|chr3:505:+|3|1|0.00|0.00|NA;H--B|chr2:104:+|chr3:505:+|3|3|0.00|0.00|NA"),
        (13, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "A--F|chr2:104:-|chr3:900:-|5|3|2.55|1.17|3.72;A--E|chr1:300:-|chr3:503:-|3|4|0.00|0.00|0;A--E|chr1:300:-|chr3:505:+|4|2|0.00|0.00|0;C--D|chr1:300:-|chr3:900:-|3|4|0.00|0.00|0;C--H|chr2:107:-|chr3:505:-|1|4|0.00|0.00|0;D--C|chr2:107:-|chr3:503:+|5|0|0.00|0.00|0;E--G|chr2:110:-|chr3:503:-|4|1|0.00|0.00|0"),
        (13, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "F--B|chr1:300:-|chr3:503:+|4|4|0.35|0.33|5.508;B--D|chr1:107:-|chr3:900:+|3|4|0.03|0.04|0.567;A--E|chr1:300:-|chr3:503:-|3|4|0.00|0.00|0;A--E|chr1:300:-|chr3:505:+|4|2|0.00|0.00|0;C--H|chr2:107:-|chr3:505:-|1|4|0.00|0.00|0;E--G|chr2:110:-|chr3:503:-|4|1|0.00|0.00|0;F--D|chr1:107:+|chr3:505:+|3|1|0.00|0.00|0"),
        (13, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "DIED"),
        (13, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "A--F|chr2:104:-|chr3:900:-|5|3|2.56|1.17|3.73;F--B|chr1:300:-|chr3:503:+|4|4|0.34|0.33|0.67;B--D|chr1:107:-|chr3:900:+|3|4|0.03|0.04|0.07;A--E|chr1:300:-|chr3:503:-|3|4|0.00|0.00|0;A--E|chr1:300:-|chr3:505:+|4|2|0.00|0.00|0;B--A|chr1:100:-|chr3:503:-|4|1|0.00|0.00|0;C--D|chr1:300:-|chr3:900:-|3|4|0.00|0.00|0;C--F|chr1:300:+|chr3:503:-|5|2|0.00|0.00|0;C--H|chr2:107:-|chr3:505:-|1|4|0.00|0.00|0;E--G|chr2:110:-|chr3:503:-|4|1|0.00|0.00|0;F--D|chr1:107:+|chr3:505:+|3|1|0.00|0.00|0;H--B|chr2:104:+|chr3:505:+|3|3|0.00|0.00|0"),
        (13, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "A--F|chr2:104:-|chr3:900:-|5|3|NA|NA|8;C--F|chr1:300:+|chr3:503:-|5|2|NA|NA|7;F--B|chr1:300:-|chr3:503:+|4|4|NA|NA|8;A--E|chr1:300:-|chr3:505:+|4|2|NA|NA|6;B--A|chr1:100:-|chr3:503:-|4|1|NA|NA|5;E--G|chr2:110:-|chr3:503:-|4|1|NA|NA|5;A--E|chr1:300:-|chr3:503:-|3|4|NA|NA|7;B--D|chr1:107:-|chr3:900:+|3|4|NA|NA|7;C--D|chr1:300:-|chr3:900:-|3|4|NA|NA|7;H--B|chr2:104:+|chr3:505:+|3|3|NA|NA|6;F--D|chr1:107:+|chr3:505:+|3|1|NA|NA|4;C--H|chr2:107:-|chr3:505:-|1|4|NA|NA|5;A--F|chr2:100:-|chr3:503:+|1|2|NA|NA|3"),
        (13, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "F--B|chr1:300:-|chr3:503:+|4|4|0.35|0.33|97142.8571;B--D|chr1:107:-|chr3:900:+|3|4|0.03|0.04|10000;A--E|chr1:300:-|chr3:503:-|3|4|0.00|0.00|0;A--E|chr1:300:-|chr3:505:+|4|2|0.00|0.00|0;C--H|chr2:107:-|chr3:505:-|1|4|0.00|0.00|0;E--G|chr2:110:-|chr3:503:-|4|1|0.00|0.00|0;F--D|chr1:107:+|chr3:505:+|3|1|0.00|0.00|0"),
        (14, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "B--F|chr2:102:-|chr3:505:+|2|3|1.30|1.40|NA;F--H|chr1:104:-|chr3:500:+|2|3|0.01|0.01|NA"),
        (14, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "B--F|chr2:102:-|chr3:505:+|2|3|1.23|1.36|2.59;D--G|chr1:102:-|chr3:509:-|5|0|0.15|0.00|0.15;F--B|chr1:110:+|chr3:500:+|2|0|0.00|0.00|0"),
        (14, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "B--F|chr2:102:-|chr3:505:+|2|3|1.30|1.40|21.8702;G--D|chr1:104:-|chr3:505:-|3|3|0.00|0.00|0"),
        (14, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "B--F|chr2:102:-|chr3:505:+|2|3|1.23|1.36|0.0518;D--G|chr1:102:-|chr3:509:-|5|0|0.15|0.00|0.003;F--B|chr1:110:+|chr3:500:+|2|0|0.00|0.00|0"),
        (14, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "B--F|chr2:102:-|chr3:505:+|2|3|1.30|1.40|2.7;F--H|chr1:104:-|chr3:500:+|2|3|0.01|0.01|0.02"),
        (14, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "B--F|chr2:102:-|chr3:505:+|2|3|NA|NA|5;F--H|chr1:104:-|chr3:500:+|2|3|NA|NA|5"),
        (14, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "B--F|chr2:102:-|chr3:505:+|2|3|1.30|1.40|385714.2857;G--D|chr1:104:-|chr3:505:-|3|3|0.00|0.00|0"),
        (15, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "E--A|chr1:100:+|chr3:505:-|4|4|1.95|1.97|NA;D--E|chr2:110:+|chr3:900:+|3|3|1.62|1.16|NA;D--F|chr1:104:+|chr3:503:-|5|3|1.62|0.85|NA;A--H|chr2:110:+|chr3:500:-|5|2|1.25|0.63|NA;E--H|chr1:110:+|chr3:500:-|3|3|0.55|0.82|NA;B--F|chr1:107:-|chr3:503:+|2|4|0.15|0.40|NA;F--E|chr2:102:+|chr3:503:-|5|2|0.03|0.01|NA;G--C|chr1:300:+|chr3:505:-|2|2|0.00|0.00|NA;G--D|chr1:102:-|chr3:500:+|2|3|0.00|0.00|NA"),
        (15, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "E--A|chr1:100:+|chr3:505:-|4|4|2.19|2.18|4.37;D--F|chr1:104:+|chr3:503:-|5|3|1.77|1.04|2.81;A--B|chr1:107:-|chr3:509:+|5|0|1.84|0.00|1.84;A--H|chr2:110:+|chr3:500:-|5|2|1.38|0.74|2.12;D--E|chr2:110:+|chr3:900:+|3|3|0.78|0.62|1.4;B--C|chr2:102:-|chr3:900:-|2|1|0.00|0.00|0;B--H|chr1:110:+|chr3:500:+|2|0|0.00|0.00|0;G--C|chr1:300:+|chr3:505:-|2|2|0.00|0.00|0;G--D|chr1:102:-|chr3:500:+|2|3|0.00|0.00|0"),
        (15, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "E--A|chr1:100:+|chr3:505:-|4|4|1.95|1.97|31.7522;D--E|chr2:110:+|chr3:900:+|3|3|1.62|1.16|22.5182;D--F|chr1:104:+|chr3:503:-|5|3|1.62|0.85|20.0071;A--H|chr2:110:+|chr3:500:-|5|2|1.25|0.63|15.2281;E--H|chr1:110:+|chr3:500:-|3|3|0.55|0.82|11.097;B--F|chr1:107:-|chr3:503:+|2|4|0.15|0.40|4.455;F--E|chr2:102:+|chr3:503:-|5|2|0.03|0.01|0.324;G--C|chr1:300:+|chr3:505:-|2|2|0.00|0.00|0;G--D|chr1:102:-|chr3:500:+|2|3|0.00|0.00|0"),
        (15, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "E--A|chr1:100:+|chr3:505:-|4|4|2.19|2.19|0.0876;D--F|chr1:104:+|chr3:503:-|5|3|1.77|1.04|0.0562;A--B|chr1:107:-|chr3:509:+|5|0|1.84|0.00|0.0368;A--H|chr2:110:+|chr3:500:-|5|2|1.38|0.74|0.0424;D--E|chr2:110:+|chr3:900:+|3|3|0.78|0.62|0.028;G--C|chr1:300:+|chr3:505:-|2|2|0.00|0.00|0"),
        (15, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "E--A|chr1:100:+|chr3:505:-|4|4|1.82|1.88|3.7;D--F|chr1:104:+|chr3:503:-|5|3|1.85|1.08|2.93;A--H|chr2:110:+|chr3:500:-|5|2|1.59|0.88|2.47;D--E|chr2:110:+|chr3:900:+|3|3|0.97|0.81|1.78;E--H|chr1:110:+|chr3:500:-|3|3|0.41|0.58|0.99;E--A|chr1:104:-|chr3:900:+|1|4|0.15|1.23|1.38;F--E|chr2:102:+|chr3:503:-|5|2|0.06|0.03|0.09;B--F|chr1:107:-|chr3:503:+|2|4|0.01|0.03|0.04;G--C|chr1:300:+|chr3:505:-|2|2|0.00|0.00|0;G--D|chr1:102:-|chr3:500:+|2|3|0.00|0.00|0"),
        (15, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "D--F|chr1:104:+|chr3:503:-|5|3|NA|NA|8;A--H|chr2:110:+|chr3:500:-|5|2|NA|NA|7;F--E|chr2:102:+|chr3:503:-|5|2|NA|NA|7;E--A|chr1:100:+|chr3:505:-|4|4|NA|NA|8;D--E|chr2:110:+|chr3:900:+|3|3|NA|NA|6;E--H|chr1:110:+|chr3:500:-|3|3|NA|NA|6;B--F|chr1:107:-|chr3:503:+|2|4|NA|NA|6;G--D|chr1:102:-|chr3:500:+|2|3|NA|NA|5;G--C|chr1:300:+|chr3:505:-|2|2|NA|NA|4;E--A|chr1:104:-|chr3:900:+|1|4|NA|NA|5"),
        (15, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "E--A|chr1:100:+|chr3:505:-|4|4|1.95|1.97|560000;D--E|chr2:110:+|chr3:900:+|3|3|1.62|1.16|397142.8571;D--F|chr1:104:+|chr3:503:-|5|3|1.62|0.85|352857.1428;A--H|chr2:110:+|chr3:500:-|5|2|1.25|0.63|268571.4286;E--H|chr1:110:+|chr3:500:-|3|3|0.55|0.82|195714.2857;B--F|chr1:107:-|chr3:503:+|2|4|0.15|0.40|78571.4285;F--E|chr2:102:+|chr3:503:-|5|2|0.03|0.01|5714.2857;G--C|chr1:300:+|chr3:505:-|2|2|0.00|0.00|0;G--D|chr1:102:-|chr3:500:+|2|3|0.00|0.00|0"),
        (16, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "D--H|chr2:100:+|chr3:500:+|5|4|2.14|1.86|NA;B--H|chr1:102:+|chr3:500:+|5|4|0.01|0.01|NA;A--F|chr1:104:-|chr3:505:-|4|4|0.00|0.00|NA;C--F|chr1:107:-|chr3:500:-|3|4|0.00|0.00|NA;E--A|chr1:300:-|chr3:503:+|5|2|0.00|0.00|NA;E--G|chr2:102:-|chr3:500:-|4|0|0.00|0.00|NA;H--C|chr1:100:+|chr3:503:+|2|1|0.00|0.00|NA;H--C|chr1:300:+|chr3:505:+|4|3|0.00|0.00|NA"),
        (16, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "D--H|chr2:100:+|chr3:500:+|5|4|2.14|1.86|4;B--H|chr1:102:+|chr3:500:+|5|4|0.01|0.01|0.02;A--F|chr1:104:-|chr3:505:-|4|4|0.00|0.00|0;B--E|chr1:300:-|chr3:505:+|3|0|0.00|0.00|0;C--F|chr1:107:-|chr3:500:-|3|4|0.00|0.00|0;E--A|chr1:300:-|chr3:503:+|5|2|0.00|0.00|0;E--G|chr2:102:-|chr3:500:-|4|0|0.00|0.00|0;E--G|chr2:104:-|chr3:900:+|3|0|0.00|0.00|0;H--C|chr1:100:+|chr3:503:+|2|1|0.00|0.00|0;H--C|chr1:300:+|chr3:505:+|4|3|0.00|0.00|0"),
        (16, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "D--H|chr2:100:+|chr3:500:+|5|4|2.14|1.86|32.4002;B--H|chr1:102:+|chr3:500:+|5|4|0.01|0.01|0.162;A--F|chr1:104:-|chr3:505:-|4|4|0.00|0.00|0;C--F|chr1:107:-|chr3:500:-|3|4|0.00|0.00|0;E--A|chr1:300:-|chr3:503:+|5|2|0.00|0.00|0;E--G|chr2:102:-|chr3:500:-|4|0|0.00|0.00|0;H--C|chr1:100:+|chr3:503:+|2|1|0.00|0.00|0;H--C|chr1:300:+|chr3:505:+|4|3|0.00|0.00|0"),
        (16, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "DIED"),
        (16, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "D--H|chr2:100:+|chr3:500:+|5|4|2.14|1.86|4;B--H|chr1:102:+|chr3:500:+|5|4|0.01|0.01|0.02;A--F|chr1:104:-|chr3:505:-|4|4|0.00|0.00|0;C--F|chr1:107:-|chr3:500:-|3|4|0.00|0.00|0;E--A|chr1:300:-|chr3:503:+|5|2|0.00|0.00|0;E--G|chr2:102:-|chr3:500:-|4|0|0.00|0.00|0;H--C|chr1:100:+|chr3:503:+|2|1|0.00|0.00|0;H--C|chr1:300:+|chr3:505:+|4|3|0.00|0.00|0"),
        (16, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "B--H|chr1:102:+|chr3:500:+|5|4|NA|NA|9;A--F|chr1:104:-|chr3:505:-|4|4|NA|NA|8;H--C|chr1:300:+|chr3:505:+|4|3|NA|NA|7;F--A|chr1:104:+|chr3:505:-|4|1|NA|NA|5;C--F|chr1:107:-|chr3:500:-|3|4|NA|NA|7;E--G|chr2:102:-|chr3:500:-|4|0|NA|NA|4;D--G|chr1:100:-|chr3:509:+|2|1|NA|NA|3;H--C|chr1:100:+|chr3:503:+|2|1|NA|NA|3"),
        (16, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "B--H|chr1:102:+|chr3:500:+|5|4|3.14|2.70|834285.7143;D--H|chr2:100:+|chr3:500:+|5|4|2.19|2.75|705714.2858;A--F|chr1:104:-|chr3:505:-|4|4|0.67|0.99|237142.8571;H--C|chr1:300:+|chr3:505:+|4|3|0.72|0.49|172857.1429;E--A|chr1:300:-|chr3:503:+|5|2|0.28|0.06|48571.4286;C--F|chr1:107:-|chr3:500:-|3|4|0.00|0.00|0;E--G|chr2:102:-|chr3:500:-|4|0|0.00|0.00|0"),
        (17, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "G--D|chr1:107:-|chr3:505:-|5|2|3.24|0.97|NA;G--H|chr1:104:-|chr3:500:-|3|4|1.83|1.55|NA;H--E|chr1:100:+|chr3:500:-|2|4|1.25|1.18|NA;F--C|chr2:110:+|chr3:503:+|2|4|0.73|2.85|NA;B--D|chr2:110:-|chr3:900:-|4|3|0.24|0.14|NA;D--A|chr1:104:-|chr3:509:+|4|1|0.00|0.00|NA;F--E|chr2:104:+|chr3:505:-|3|0|0.00|0.00|NA;F--H|chr2:300:-|chr3:509:+|2|0|0.00|0.00|NA"),
        (17, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "G--D|chr1:107:-|chr3:505:-|5|2|3.03|1.06|4.09;G--H|chr1:104:-|chr3:500:-|3|4|1.56|1.57|3.13;B--D|chr1:102:+|chr3:505:+|5|0|1.82|0.00|1.82;F--C|chr2:110:+|chr3:503:+|2|4|0.65|1.99|2.64;B--D|chr2:110:-|chr3:900:-|4|3|0.84|0.45|1.29;H--E|chr1:100:+|chr3:500:-|2|4|0.49|0.53|1.02;D--A|chr1:104:-|chr3:509:+|4|1|0.00|0.00|0;F--E|chr2:104:+|chr3:505:-|3|0|0.00|0.00|0;F--H|chr2:300:-|chr3:509:+|2|0|0.00|0.00|0"),
        (17, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "G--H|chr1:104:-|chr3:500:-|3|4|1.83|1.55|27.3782;H--E|chr1:100:+|chr3:500:-|2|4|1.25|1.18|19.6832;F--C|chr2:110:+|chr3:503:+|2|4|0.73|2.85|28.9981;B--D|chr2:110:-|chr3:900:-|4|3|0.24|0.14|3.078;D--A|chr1:104:-|chr3:509:+|4|1|0.00|0.00|0;F--E|chr2:104:+|chr3:505:-|3|0|0.00|0.00|0;F--H|chr2:300:-|chr3:509:+|2|0|0.00|0.00|0"),
        (17, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "G--D|chr1:107:-|chr3:505:-|5|2|3.03|1.06|0.0818;G--H|chr1:104:-|chr3:500:-|3|4|1.56|1.57|0.0626;B--D|chr1:102:+|chr3:505:+|5|0|1.82|0.00|0.0364;F--C|chr2:110:+|chr3:503:+|2|4|0.65|1.99|0.0528;B--D|chr2:110:-|chr3:900:-|4|3|0.84|0.45|0.0258;H--E|chr1:100:+|chr3:500:-|2|4|0.49|0.54|0.0206"),
        (17, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "G--D|chr1:107:-|chr3:505:-|5|2|3.24|0.97|4.21;G--H|chr1:104:-|chr3:500:-|3|4|1.83|1.55|3.38;H--E|chr1:100:+|chr3:500:-|2|4|1.25|1.18|2.43;F--C|chr2:110:+|chr3:503:+|2|4|0.73|2.86|3.59;B--D|chr2:110:-|chr3:900:-|4|3|0.24|0.14|0.38;D--A|chr1:104:-|chr3:509:+|4|1|0.00|0.00|0;F--E|chr2:104:+|chr3:505:-|3|0|0.00|0.00|0"),
        (17, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "G--D|chr1:107:-|chr3:505:-|5|2|NA|NA|7;B--D|chr2:110:-|chr3:900:-|4|3|NA|NA|7;D--A|chr1:104:-|chr3:509:+|4|1|NA|NA|5;G--H|chr1:104:-|chr3:500:-|3|4|NA|NA|7;F--C|chr2:110:+|chr3:503:+|2|4|NA|NA|6;F--E|chr2:104:+|chr3:505:-|3|0|NA|NA|3;H--E|chr1:100:+|chr3:500:-|2|4|NA|NA|6;F--H|chr2:300:-|chr3:509:+|2|0|NA|NA|2"),
        (17, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "G--H|chr1:104:-|chr3:500:-|3|4|1.83|1.55|482857.1428;H--E|chr1:100:+|chr3:500:-|2|4|1.25|1.18|347142.8572;F--C|chr2:110:+|chr3:503:+|2|4|0.73|2.85|511428.5714;B--D|chr2:110:-|chr3:900:-|4|3|0.24|0.14|54285.7143;D--A|chr1:104:-|chr3:509:+|4|1|0.00|0.00|0;F--E|chr2:104:+|chr3:505:-|3|0|0.00|0.00|0;F--H|chr2:300:-|chr3:509:+|2|0|0.00|0.00|0"),
        (18, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "F--D|chr1:300:+|chr3:500:+|5|0|2.97|0.00|NA;B--H|chr2:100:+|chr3:500:-|5|2|1.71|0.49|NA;C--B|chr2:110:+|chr3:500:+|2|0|0.00|0.00|NA"),
        (18, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "F--D|chr1:300:+|chr3:500:+|5|0|2.94|0.00|2.94;F--D|chr1:110:-|chr3:509:+|4|0|1.61|0.00|1.61;B--H|chr2:100:+|chr3:500:-|5|2|1.45|0.41|1.86;C--A|chr1:104:-|chr3:900:+|4|0|0.00|0.00|0"),
        (18, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "F--D|chr1:300:+|chr3:500:+|5|0|2.97|0.00|24.0572;B--H|chr2:100:+|chr3:500:-|5|2|1.71|0.49|17.8201;C--B|chr2:110:+|chr3:500:+|2|0|0.00|0.00|0"),
        (18, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "F--D|chr1:300:+|chr3:500:+|5|0|2.94|0.00|0.0588;F--D|chr1:110:-|chr3:509:+|4|0|1.61|0.00|0.0322;B--H|chr2:100:+|chr3:500:-|5|2|1.45|0.41|0.0372;C--A|chr1:104:-|chr3:900:+|4|0|0.00|0.00|0"),
        (18, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "F--D|chr1:300:+|chr3:500:+|5|0|2.97|0.00|2.97;B--H|chr2:100:+|chr3:500:-|5|2|1.70|0.48|2.18"),
        (18, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "B--H|chr2:100:+|chr3:500:-|5|2|NA|NA|7;F--D|chr1:300:+|chr3:500:+|5|0|NA|NA|5;C--B|chr2:110:+|chr3:500:+|2|0|NA|NA|2"),
        (18, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "F--D|chr1:300:+|chr3:500:+|5|0|2.97|0.00|424285.7143;B--H|chr2:100:+|chr3:500:-|5|2|1.71|0.49|314285.7143;C--B|chr2:110:+|chr3:500:+|2|0|0.00|0.00|0"),
        (19, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "H--G|chr2:102:-|chr3:505:-|5|4|3.91|2.93|NA;B--D|chr1:107:-|chr3:500:+|4|3|2.70|1.31|NA;F--H|chr1:107:+|chr3:505:-|1|4|0.43|2.55|NA;A--B|chr2:102:+|chr3:505:+|4|1|0.00|0.00|NA;A--E|chr1:104:+|chr3:900:+|4|2|0.00|0.00|NA;G--B|chr1:104:-|chr3:503:+|4|2|0.00|0.00|NA;G--E|chr1:300:-|chr3:900:-|1|2|0.00|0.00|NA;H--E|chr1:110:-|chr3:500:-|1|3|0.00|0.00|NA"),
        (19, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "H--G|chr2:102:-|chr3:505:-|5|4|3.91|2.93|6.84;B--D|chr1:107:-|chr3:500:+|4|3|2.70|1.31|4.01;F--H|chr1:107:+|chr3:505:-|1|4|0.43|2.55|2.98;A--E|chr1:104:+|chr3:900:+|4|2|0.01|0.00|0.01;A--B|chr1:300:+|chr3:900:-|2|0|0.00|0.00|0;A--B|chr2:102:+|chr3:505:+|4|1|0.00|0.00|0;G--B|chr1:104:-|chr3:503:+|4|2|0.00|0.00|0"),
        (19, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "H--G|chr2:102:-|chr3:505:-|5|4|3.34|2.79|49.6533;H--C|chr1:107:-|chr3:500:-|4|4|2.26|2.42|37.9082;F--H|chr1:107:+|chr3:505:-|1|4|0.39|2.67|24.7861;B--D|chr1:107:-|chr3:500:+|4|3|0.09|0.06|1.215;A--B|chr2:102:+|chr3:505:+|4|1|0.00|0.00|0;A--E|chr1:104:+|chr3:900:+|4|2|0.00|0.00|0;G--B|chr1:104:-|chr3:503:+|4|2|0.00|0.00|0;G--E|chr1:300:-|chr3:900:-|1|2|0.00|0.00|0"),
        (19, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "H--G|chr2:102:-|chr3:505:-|5|4|3.91|2.93|0.1368;B--D|chr1:107:-|chr3:500:+|4|3|2.70|1.31|0.0802;F--H|chr1:107:+|chr3:505:-|1|4|0.43|2.55|0.0596;A--E|chr1:104:+|chr3:900:+|4|2|0.01|0.00|0.0002"),
        (19, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "H--G|chr2:102:-|chr3:505:-|5|4|3.91|2.93|6.84;B--D|chr1:107:-|chr3:500:+|4|3|2.70|1.31|4.01;F--H|chr1:107:+|chr3:505:-|1|4|0.43|2.55|2.98;A--B|chr2:102:+|chr3:505:+|4|1|0.00|0.00|0;A--E|chr1:104:+|chr3:900:+|4|2|0.00|0.00|0;G--B|chr1:104:-|chr3:503:+|4|2|0.00|0.00|0;G--E|chr1:300:-|chr3:900:-|1|2|0.00|0.00|0;H--E|chr1:110:-|chr3:500:-|1|3|0.00|0.00|0"),
        (19, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "H--G|chr2:102:-|chr3:505:-|5|4|NA|NA|9;B--D|chr1:107:-|chr3:500:+|4|3|NA|NA|7;A--E|chr1:104:+|chr3:900:+|4|2|NA|NA|6;G--B|chr1:104:-|chr3:503:+|4|2|NA|NA|6;H--E|chr1:110:-|chr3:500:-|1|3|NA|NA|4;G--E|chr1:300:-|chr3:900:-|1|2|NA|NA|3"),
        (19, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "H--G|chr2:102:-|chr3:505:-|5|4|3.34|2.79|875714.2857;H--C|chr1:107:-|chr3:500:-|4|4|2.26|2.42|668571.4286;F--H|chr1:107:+|chr3:505:-|1|4|0.39|2.67|437142.8571;B--D|chr1:107:-|chr3:500:+|4|3|0.09|0.06|21428.5715;A--B|chr2:102:+|chr3:505:+|4|1|0.00|0.00|0;A--E|chr1:104:+|chr3:900:+|4|2|0.00|0.00|0;G--B|chr1:104:-|chr3:503:+|4|2|0.00|0.00|0;G--E|chr1:300:-|chr3:900:-|1|2|0.00|0.00|0"),
        (20, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "E--A|chr1:107:-|chr3:900:-|4|4|2.50|2.81|NA;B--F|chr2:100:-|chr3:509:+|3|2|0.84|0.57|NA;C--F|chr1:102:+|chr3:509:-|3|4|0.47|0.82|NA;C--B|chr1:300:-|chr3:509:+|4|0|0.00|0.00|NA"),
        (20, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "E--A|chr1:107:-|chr3:900:-|4|4|2.50|2.81|5.31;B--F|chr2:100:-|chr3:509:+|3|2|0.84|0.57|1.41;C--F|chr1:102:+|chr3:509:-|3|4|0.47|0.82|1.29;C--B|chr1:300:-|chr3:509:+|4|0|0.00|0.00|0;H--G|chr1:102:-|chr3:900:+|2|0|0.00|0.00|0"),
        (20, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "E--A|chr1:107:-|chr3:900:-|4|4|2.50|2.81|43.0112;B--F|chr2:100:-|chr3:509:+|3|2|0.84|0.57|11.421;C--F|chr1:102:+|chr3:509:-|3|4|0.47|0.82|10.449;C--B|chr1:300:-|chr3:509:+|4|0|0.00|0.00|0"),
        (20, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "E--A|chr1:107:-|chr3:900:-|4|4|2.50|2.81|0.1062;B--F|chr2:100:-|chr3:509:+|3|2|0.84|0.57|0.0282;C--F|chr1:102:+|chr3:509:-|3|4|0.47|0.82|0.0258;C--B|chr1:300:-|chr3:509:+|4|0|0.00|0.00|0;H--G|chr1:102:-|chr3:900:+|2|0|0.00|0.00|0"),
        (20, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "E--A|chr1:107:-|chr3:900:-|4|4|2.50|2.81|5.31;B--F|chr2:100:-|chr3:509:+|3|2|0.84|0.57|1.41;C--F|chr1:102:+|chr3:509:-|3|4|0.47|0.82|1.29;C--B|chr1:300:-|chr3:509:+|4|0|0.00|0.00|0"),
        (20, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "E--A|chr1:107:-|chr3:900:-|4|4|NA|NA|8;C--B|chr1:300:-|chr3:509:+|4|0|NA|NA|4;C--F|chr1:102:+|chr3:509:-|3|4|NA|NA|7;B--F|chr2:100:-|chr3:509:+|3|2|NA|NA|5"),
        (20, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "E--A|chr1:107:-|chr3:900:-|4|4|2.50|2.81|758571.4285;B--F|chr2:100:-|chr3:509:+|3|2|0.84|0.57|201428.5714;C--F|chr1:102:+|chr3:509:-|3|4|0.47|0.82|184285.7142;C--B|chr1:300:-|chr3:509:+|4|0|0.00|0.00|0"),
        (21, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "E--D|chr2:300:-|chr3:503:-|4|4|2.14|2.26|NA;F--H|chr1:107:-|chr3:503:+|5|4|2.15|2.13|NA;C--D|chr2:104:-|chr3:500:-|5|2|0.56|0.38|NA;D--F|chr1:104:-|chr3:900:+|3|4|0.26|0.38|NA;B--F|chr2:102:+|chr3:900:+|3|2|0.00|0.00|NA;E--B|chr2:100:+|chr3:505:-|2|3|0.00|0.00|NA;H--F|chr2:110:+|chr3:900:-|3|1|0.00|0.00|NA"),
        (21, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "E--D|chr2:300:-|chr3:503:-|4|4|2.14|2.26|4.4;F--H|chr1:107:-|chr3:503:+|5|4|2.15|2.12|4.27;C--D|chr2:104:-|chr3:500:-|5|2|0.56|0.38|0.94;D--F|chr1:104:-|chr3:900:+|3|4|0.27|0.38|0.65;B--F|chr2:102:+|chr3:900:+|3|2|0.00|0.00|0;B--H|chr2:300:-|chr3:505:-|4|0|0.00|0.00|0;E--B|chr2:100:+|chr3:505:-|2|3|0.00|0.00|0;H--F|chr2:110:+|chr3:900:-|3|1|0.00|0.00|0"),
        (21, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "E--D|chr2:300:-|chr3:503:-|4|4|2.14|2.26|35.6402;F--H|chr1:107:-|chr3:503:+|5|4|2.15|2.13|34.6682;C--D|chr2:104:-|chr3:500:-|5|2|0.56|0.38|7.614;D--F|chr1:104:-|chr3:900:+|3|4|0.26|0.38|5.184;B--F|chr2:102:+|chr3:900:+|3|2|0.00|0.00|0;E--B|chr2:100:+|chr3:505:-|2|3|0.00|0.00|0;H--F|chr2:110:+|chr3:900:-|3|1|0.00|0.00|0"),
        (21, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "E--D|chr2:300:-|chr3:503:-|4|4|2.14|2.26|0.088;F--H|chr1:107:-|chr3:503:+|5|4|2.15|2.13|0.0856"),
        (21, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "E--D|chr2:300:-|chr3:503:-|4|4|2.14|2.26|4.4;F--H|chr1:107:-|chr3:503:+|5|4|2.15|2.13|4.28;C--D|chr2:104:-|chr3:500:-|5|2|0.56|0.38|0.94;D--F|chr1:104:-|chr3:900:+|3|4|0.26|0.38|0.64;B--F|chr2:102:+|chr3:900:+|3|2|0.00|0.00|0;E--B|chr2:100:+|chr3:505:-|2|3|0.00|0.00|0;H--F|chr2:110:+|chr3:900:-|3|1|0.00|0.00|0"),
        (21, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "F--H|chr1:107:-|chr3:503:+|5|4|NA|NA|9;C--D|chr2:104:-|chr3:500:-|5|2|NA|NA|7;E--D|chr2:300:-|chr3:503:-|4|4|NA|NA|8;D--F|chr1:104:-|chr3:900:+|3|4|NA|NA|7;B--F|chr2:102:+|chr3:900:+|3|2|NA|NA|5;H--F|chr2:110:+|chr3:900:-|3|1|NA|NA|4;E--B|chr2:100:+|chr3:505:-|2|3|NA|NA|5"),
        (21, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "E--D|chr2:300:-|chr3:503:-|4|4|2.14|2.26|628571.4286;F--H|chr1:107:-|chr3:503:+|5|4|2.15|2.13|611428.5714;C--D|chr2:104:-|chr3:500:-|5|2|0.56|0.38|134285.7143;D--F|chr1:104:-|chr3:900:+|3|4|0.26|0.38|91428.5714;B--F|chr2:102:+|chr3:900:+|3|2|0.00|0.00|0;E--B|chr2:100:+|chr3:505:-|2|3|0.00|0.00|0;H--F|chr2:110:+|chr3:900:-|3|1|0.00|0.00|0"),
        (22, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "E--D|chr1:107:+|chr3:505:-|4|4|2.06|2.41|NA;B--D|chr1:100:+|chr3:505:+|5|4|2.02|2.31|NA;B--E|chr1:300:+|chr3:900:+|5|3|2.24|1.04|NA;H--G|chr1:102:+|chr3:503:-|4|2|0.64|1.16|NA;H--C|chr2:102:-|chr3:500:+|4|3|0.06|0.03|NA;G--H|chr1:110:+|chr3:509:+|2|2|0.00|0.02|NA;F--C|chr2:107:-|chr3:503:+|3|2|0.00|0.01|NA;E--F|chr1:102:-|chr3:900:-|4|1|0.00|0.00|NA;F--A|chr1:102:+|chr3:509:-|4|1|0.00|0.00|NA"),
        (22, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "E--D|chr1:107:+|chr3:505:-|4|4|2.06|2.41|4.47;B--D|chr1:100:+|chr3:505:+|5|4|2.02|2.31|4.33;B--E|chr1:300:+|chr3:900:+|5|3|2.24|1.04|3.28;H--G|chr1:102:+|chr3:503:-|4|2|0.64|1.16|1.8;H--C|chr2:102:-|chr3:500:+|4|3|0.06|0.03|0.09;G--H|chr1:110:+|chr3:509:+|2|2|0.00|0.02|0.02;F--C|chr2:107:-|chr3:503:+|3|2|0.00|0.01|0.01;F--A|chr1:102:+|chr3:509:-|4|1|0.00|0.00|0;H--A|chr2:110:+|chr3:509:-|4|0|0.00|0.00|0"),
        (22, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "E--D|chr1:107:+|chr3:505:-|4|4|2.06|2.41|36.2072;B--D|chr1:100:+|chr3:505:+|5|4|2.02|2.31|35.0732;B--E|chr1:300:+|chr3:900:+|5|3|2.24|1.04|26.5682;H--G|chr1:102:+|chr3:503:-|4|2|0.64|1.16|14.5801;H--C|chr2:102:-|chr3:500:+|4|3|0.06|0.03|0.729;G--H|chr1:110:+|chr3:509:+|2|2|0.00|0.02|0.162;F--C|chr2:107:-|chr3:503:+|3|2|0.00|0.01|0.081;E--F|chr1:102:-|chr3:900:-|4|1|0.00|0.00|0;F--A|chr1:102:+|chr3:509:-|4|1|0.00|0.00|0"),
        (22, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "E--D|chr1:107:+|chr3:505:-|4|4|2.06|2.41|0.0894;B--D|chr1:100:+|chr3:505:+|5|4|2.02|2.31|0.0866;B--E|chr1:300:+|chr3:900:+|5|3|2.24|1.04|0.0656;H--G|chr1:102:+|chr3:503:-|4|2|0.64|1.16|0.036"),
        (22, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "E--D|chr1:107:+|chr3:505:-|4|4|2.06|2.41|4.47;B--D|chr1:100:+|chr3:505:+|5|4|2.02|2.31|4.33;B--E|chr1:300:+|chr3:900:+|5|3|2.24|1.04|3.28;H--G|chr1:102:+|chr3:503:-|4|2|0.64|1.16|1.8;H--C|chr2:102:-|chr3:500:+|4|3|0.06|0.03|0.09;G--H|chr1:110:+|chr3:509:+|2|2|0.00|0.02|0.02;F--C|chr2:107:-|chr3:503:+|3|2|0.00|0.01|0.01;E--F|chr1:102:-|chr3:900:-|4|1|0.00|0.00|0;F--A|chr1:102:+|chr3:509:-|4|1|0.00|0.00|0"),
        (22, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "B--D|chr1:100:+|chr3:505:+|5|4|NA|NA|9;B--E|chr1:300:+|chr3:900:+|5|3|NA|NA|8;E--D|chr1:107:+|chr3:505:-|4|4|NA|NA|8;H--C|chr2:102:-|chr3:500:+|4|3|NA|NA|7;H--G|chr1:102:+|chr3:503:-|4|2|NA|NA|6;E--F|chr1:102:-|chr3:900:-|4|1|NA|NA|5;F--A|chr1:102:+|chr3:509:-|4|1|NA|NA|5;F--C|chr2:107:-|chr3:503:+|3|2|NA|NA|5;G--H|chr1:110:+|chr3:509:+|2|2|NA|NA|4"),
        (22, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "E--D|chr1:107:+|chr3:505:-|4|4|2.06|2.41|638571.4286;B--D|chr1:100:+|chr3:505:+|5|4|2.02|2.31|618571.4286;B--E|chr1:300:+|chr3:900:+|5|3|2.24|1.04|468571.4286;H--G|chr1:102:+|chr3:503:-|4|2|0.64|1.16|257142.8571;H--C|chr2:102:-|chr3:500:+|4|3|0.06|0.03|12857.1429;G--H|chr1:110:+|chr3:509:+|2|2|0.00|0.02|2857.1429;F--C|chr2:107:-|chr3:503:+|3|2|0.00|0.01|1428.5714;E--F|chr1:102:-|chr3:900:-|4|1|0.00|0.00|0;F--A|chr1:102:+|chr3:509:-|4|1|0.00|0.00|0"),
        (23, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "H--C|chr1:110:+|chr3:509:-|4|2|2.18|0.94|NA;F--D|chr2:110:-|chr3:503:-|5|4|1.78|1.14|NA;B--H|chr2:110:+|chr3:509:-|5|2|1.65|0.71|NA;A--D|chr1:107:-|chr3:900:-|3|0|0.00|0.00|NA;C--G|chr1:110:+|chr3:503:-|5|1|0.00|0.00|NA"),
        (23, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "H--C|chr1:110:+|chr3:509:-|4|2|2.15|0.93|3.08;F--D|chr2:110:-|chr3:503:-|5|4|1.72|1.15|2.87;B--H|chr2:110:+|chr3:509:-|5|2|1.68|0.73|2.41;E--A|chr1:100:-|chr3:509:+|3|0|1.30|0.00|1.3;A--D|chr1:107:-|chr3:900:-|3|0|0.00|0.00|0;C--G|chr1:110:+|chr3:503:-|5|1|0.00|0.00|0;F--A|chr1:104:-|chr3:505:-|4|0|0.00|0.00|0"),
        (23, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "H--C|chr1:110:+|chr3:509:-|4|2|2.18|0.94|25.2721;F--D|chr2:110:-|chr3:503:-|5|4|1.78|1.14|23.6522;B--H|chr2:110:+|chr3:509:-|5|2|1.65|0.71|19.1161;A--D|chr1:107:-|chr3:900:-|3|0|0.00|0.00|0;C--G|chr1:110:+|chr3:503:-|5|1|0.00|0.00|0"),
        (23, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "H--C|chr1:110:+|chr3:509:-|4|2|2.15|0.93|0.0616;F--D|chr2:110:-|chr3:503:-|5|4|1.72|1.15|0.0574;B--H|chr2:110:+|chr3:509:-|5|2|1.68|0.73|0.0482;E--A|chr1:100:-|chr3:509:+|3|0|1.30|0.00|0.026;C--G|chr1:110:+|chr3:503:-|5|1|0.00|0.00|0"),
        (23, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "H--C|chr1:110:+|chr3:509:-|4|2|2.18|0.94|3.12;F--D|chr2:110:-|chr3:503:-|5|4|1.78|1.14|2.92;B--H|chr2:110:+|chr3:509:-|5|2|1.65|0.71|2.36;A--D|chr1:107:-|chr3:900:-|3|0|0.00|0.00|0;C--G|chr1:110:+|chr3:503:-|5|1|0.00|0.00|0"),
        (23, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "F--D|chr2:110:-|chr3:503:-|5|4|NA|NA|9;B--H|chr2:110:+|chr3:509:-|5|2|NA|NA|7;C--G|chr1:110:+|chr3:503:-|5|1|NA|NA|6;H--C|chr1:110:+|chr3:509:-|4|2|NA|NA|6;A--D|chr1:107:-|chr3:900:-|3|0|NA|NA|3;B--H|chr2:104:+|chr3:500:-|2|2|NA|NA|4"),
        (23, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "B--H|chr2:110:+|chr3:509:-|5|2|2.76|1.16|560000;H--C|chr1:110:+|chr3:509:-|4|2|2.01|0.84|407142.8571;A--D|chr1:107:-|chr3:900:-|3|0|0.00|0.00|0;C--G|chr1:110:+|chr3:503:-|5|1|0.00|0.00|0;F--D|chr2:110:-|chr3:503:-|3|1|0.00|0.00|0"),
        (24, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0 }, "G--H|chr1:102:-|chr3:500:+|5|3|2.33|1.33|NA;D--G|chr1:104:-|chr3:505:-|5|1|1.74|0.23|NA;H--E|chr1:107:+|chr3:509:+|4|4|1.31|1.80|NA;H--D|chr2:110:-|chr3:500:+|4|3|1.15|1.17|NA;D--B|chr2:100:+|chr3:900:-|4|3|0.93|0.97|NA;B--C|chr1:300:+|chr3:505:+|3|3|0.30|0.49|NA;F--B|chr1:102:+|chr3:503:-|1|0|0.00|0.00|NA"),
        (24, new double[] { 1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000 }, "H--E|chr1:107:+|chr3:509:+|4|4|2.93|2.79|5.72;D--B|chr2:100:+|chr3:900:-|4|3|2.15|2.01|4.16;D--G|chr1:104:-|chr3:505:-|5|1|2.17|0.25|2.42;H--D|chr2:110:-|chr3:500:+|4|3|0.24|0.22|0.46;B--C|chr1:300:+|chr3:505:+|3|3|0.00|0.00|0;B--C|chr2:102:+|chr3:500:-|2|0|0.00|0.00|0"),
        (24, new double[] { 1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456 }, "G--H|chr1:102:-|chr3:500:+|5|3|2.33|1.33|29.6462;D--G|chr1:104:-|chr3:505:-|5|1|1.74|0.23|15.9571;H--E|chr1:107:+|chr3:509:+|4|4|1.31|1.80|25.1912;H--D|chr2:110:-|chr3:500:+|4|3|1.15|1.17|18.7922;D--B|chr2:100:+|chr3:900:-|4|3|0.93|0.97|15.3901;B--C|chr1:300:+|chr3:505:+|3|3|0.30|0.49|6.399"),
        (24, new double[] { 0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000 }, "H--E|chr1:107:+|chr3:509:+|4|4|2.93|2.79|0.1144;D--B|chr2:100:+|chr3:900:-|4|3|2.15|2.01|0.0832;D--G|chr1:104:-|chr3:505:-|5|1|2.17|0.25|0.0484"),
        (24, new double[] { 1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000 }, "G--H|chr1:102:-|chr3:500:+|5|3|2.33|1.33|3.66;D--G|chr1:104:-|chr3:505:-|5|1|1.74|0.23|1.97;H--E|chr1:107:+|chr3:509:+|4|4|1.31|1.80|3.11;H--D|chr2:110:-|chr3:500:+|4|3|1.15|1.17|2.32;D--B|chr2:100:+|chr3:900:-|4|3|0.93|0.97|1.9;B--C|chr1:300:+|chr3:505:+|3|3|0.30|0.49|0.79"),
        (24, new double[] { 1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000 }, "G--H|chr1:102:-|chr3:500:+|5|3|NA|NA|8;D--G|chr1:104:-|chr3:505:-|5|1|NA|NA|6;H--E|chr1:107:+|chr3:509:+|4|4|NA|NA|8;D--B|chr2:100:+|chr3:900:-|4|3|NA|NA|7;H--D|chr2:110:-|chr3:500:+|4|3|NA|NA|7;B--C|chr1:300:+|chr3:505:+|3|3|NA|NA|6;B--C|chr2:102:+|chr3:500:-|2|0|NA|NA|2;F--B|chr1:102:+|chr3:503:-|1|0|NA|NA|1"),
        (24, new double[] { 1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7 }, "G--H|chr1:102:-|chr3:500:+|5|3|2.33|1.33|522857.1429;D--G|chr1:104:-|chr3:505:-|5|1|1.74|0.23|281428.5715;H--E|chr1:107:+|chr3:509:+|4|4|1.31|1.80|444285.7142;H--D|chr2:110:-|chr3:500:+|4|3|1.15|1.17|331428.5714;D--B|chr2:100:+|chr3:900:-|4|3|0.93|0.97|271428.5715;B--C|chr1:300:+|chr3:505:+|3|3|0.30|0.49|112857.1429"),
    };

    private static string Run(PerlSet set, double[] p)
    {
        var spans = set.Spans.ToDictionary(s => s.Gene, s => new OncologyAnalyzer.GeneSpan(s.Chr, s.Lend, s.Rend));
        var pairs = new HashSet<string>(set.Pairs);
        var candidates = set.Candidates.Select(c =>
        {
            var g = c.Name.Split("--");
            return new Candidate(g[0], g[1], c.Junction.Length, 0, c.Spanning.Length, NonReferenceSplice: c.NonRef,
                LargeAnchorSupport: c.Ldas, LeftBreakpoint: c.Left, RightBreakpoint: c.Right,
                JunctionReadIds: c.Junction, SpanningFragmentIds: c.Spanning);
        });
        var options = new OncologyAnalyzer.FusionFilterOptions(
            TotalRnaSeqFragments: (long)p[11], MinFfpm: 0, MaxPromiscuity: (int)p[5], MinPctDominantPromiscuity: (int)p[6],
            ArePartnersParalogs: (a, b) => pairs.Contains(a + "--" + b),
            GeneSpanLookup: p[8] == 1 ? null : g => spans.TryGetValue(g, out var s) ? s : null,
            RequireLdas: p[3] == 1, SingleFusionPerBreakpoint: p[4] == 1,
            ApplyAnnotationFilter: false, ApplyRtArtifactFilter: false, AggregateNovelJunctionDist: (int)p[7],
            ApplyReadAssignmentEm: p[10] == 0, MinAltPctJunction: p[9]);
        var calls = OncologyAnalyzer.DetectFusions(candidates,
            new OncologyAnalyzer.FusionDetectionThresholds((int)p[0], (int)p[1], (int)p[2]), options);
        return Format(calls);
    }

    // Perl prints est_J/est_S as the "%.2f" strings and the FFPM sum as a number (%.15g); NaN stands for the Perl "NA".
    private static string Format(IEnumerable<OncologyAnalyzer.FusionCall> calls)
        => string.Join(";", calls.Select(c => string.Join("|", $"{c.Gene5Prime}--{c.Gene3Prime}", c.LeftBreakpoint, c.RightBreakpoint,
            c.JunctionReads, c.DiscordantMates,
            double.IsNaN(c.EstimatedJunctionReads) ? "NA" : c.EstimatedJunctionReads.ToString("F2", System.Globalization.CultureInfo.InvariantCulture),
            double.IsNaN(c.EstimatedSpanningFragments) ? "NA" : c.EstimatedSpanningFragments.ToString("F2", System.Globalization.CultureInfo.InvariantCulture),
            double.IsNaN(c.Ffpm) ? "NA" : c.Ffpm.ToString("G15", System.Globalization.CultureInfo.InvariantCulture))));

    [Test]
    public void DetectFusions_MatchesPerlReadAssignmentEm_OnRandomCandidates()
    {
        int compared = 0;
        foreach (var (set, p, expected) in Runs)
        {
            string actual = null!;
            Assert.DoesNotThrow(() => actual = Run(Sets[set], p), $"set {set}, parameters [{string.Join(",", p)}]");
            if (expected == "DIED")
            {
                continue;
            }

            Assert.That(actual, Is.EqualTo(expected), $"set {set}, parameters [{string.Join(",", p)}]");
            compared++;
        }

        Assert.That(compared, Is.GreaterThan(150));
    }

    [Test]
    public void DetectFusions_SkipEm_ReportsNoEstimates_AndCountsAsBefore()
    {
        foreach (var (set, p, expected) in Runs.Where(r => r.P[10] == 1 && r.Expected != "DIED"))
        {
            Assert.That(expected, Does.Contain("|NA|NA|"), "oracle: --skip_EM leaves est_J/est_S NA (FFPM then from the counts: documented deviation, the Perl incorporate_FFPM would read NA as 0)");
            Assert.That(Run(Sets[set], p), Is.EqualTo(expected));
        }
    }

    // ---- hand-sized cases; every expected value was produced by the Perl oracle with the same input ----

    private static Candidate Fusion(string a, string b, int n, string[] junction, string[] spanning)
        => new(a, b, junction.Length, 0, spanning.Length, LargeAnchorSupport: true,
            LeftBreakpoint: $"chr1:{n}:+", RightBreakpoint: $"chr1:{10 - n}:+", JunctionReadIds: junction, SpanningFragmentIds: spanning);

    private static string[] Reads(string prefix, int from, int to) => Enumerable.Range(from, to - from + 1).Select(i => prefix + i).ToArray();

    private static readonly OncologyAnalyzer.FusionDetectionThresholds Thresholds = new(1, 2, 3);

    private static readonly OncologyAnalyzer.FusionFilterOptions Options = new(
        TotalRnaSeqFragments: 1_000_000, MinFfpm: 0, ApplyAnnotationFilter: false, ApplyRtArtifactFilter: false);

    [Test]
    public void ReadAssignmentEm_SharedReads_AreSplitByEmExpression()
    {
        // Perl: A--B 3|2|2.60|1.45|4.05, E--F 2|1|2.00|0.25|2.25, C--D 2|2|1.40|1.30|2.7 (reads r2 and f1 are shared; r6/1 is the read r6).
        var calls = OncologyAnalyzer.DetectFusions(new[]
        {
            new Candidate("A", "B", 3, 0, 2, LargeAnchorSupport: true, LeftBreakpoint: "chr1:1:+", RightBreakpoint: "chr1:9:+", JunctionReadIds: new[] { "r1", "r2", "r3" }, SpanningFragmentIds: new[] { "f1", "f2" }),
            new Candidate("C", "D", 2, 0, 2, LargeAnchorSupport: true, LeftBreakpoint: "chr1:2:+", RightBreakpoint: "chr1:8:+", JunctionReadIds: new[] { "r4", "r2" }, SpanningFragmentIds: new[] { "f1", "f3" }),
            new Candidate("E", "F", 2, 0, 1, LargeAnchorSupport: true, LeftBreakpoint: "chr1:3:+", RightBreakpoint: "chr1:7:+", JunctionReadIds: new[] { "r5", "r6/1" }, SpanningFragmentIds: new[] { "f1" }),
        }, Thresholds, Options);
        Assert.That(Format(calls), Is.EqualTo(
            "A--B|chr1:1:+|chr1:9:+|3|2|2.60|1.45|4.05;E--F|chr1:3:+|chr1:7:+|2|1|2.00|0.25|2.25;C--D|chr1:2:+|chr1:8:+|2|2|1.40|1.30|2.7"));
    }

    [Test]
    public void ReadAssignmentEm_ExactRoundingTie_FollowsSprintfHalfToEven()
    {
        // Eight fusions share one fragment: est_S = 1 + 1/8 = 1.125 exactly; C sprintf("%.2f") gives 1.12 (round-half-even), not 1.13.
        var candidates = Enumerable.Range(0, 8).Select(i => new Candidate($"G{i}", $"H{i}", 1, 0, 2, LargeAnchorSupport: true,
            LeftBreakpoint: $"chr1:{i + 1}:+", RightBreakpoint: $"chr1:{20 + i}:+",
            JunctionReadIds: new[] { $"j{i}" }, SpanningFragmentIds: new[] { "shared", $"u{i}" }));
        var calls = OncologyAnalyzer.DetectFusions(candidates, Thresholds, Options);
        Assert.That(calls, Has.Count.EqualTo(8));
        Assert.That(calls.All(c => c.EstimatedJunctionReads == 1.00 && c.EstimatedSpanningFragments == 1.12 && c.Ffpm == 2.12), Is.True);
    }

    [Test]
    public void RemoveMinorIsoforms_BelowTenPercentOfDominant_IsRemoved_AndEmIsRedone()
    {
        // Perl: X--Y bp2 (est_J 1 = 8.3 % of 12) is removed, then EM is redone: f1 is shared by X--Y bp1 and Z--W only.
        // Result: X--Y 12|2|12.00|1.87|13.87, Z--W 2|1|2.00|0.13|2.13. With --skip_EM all three calls stay (12|2, 2|1, 1|1).
        var cands = new[]
        {
            Fusion("X", "Y", 1, Reads("r", 1, 12), new[] { "f1", "f2" }),
            Fusion("X", "Y", 2, new[] { "r13" }, new[] { "f1" }),
            Fusion("Z", "W", 3, new[] { "z1", "z2" }, new[] { "f1" }),
        };
        Assert.That(Format(OncologyAnalyzer.DetectFusions(cands, Thresholds, Options)), Is.EqualTo(
            "X--Y|chr1:1:+|chr1:9:+|12|2|12.00|1.87|13.87;Z--W|chr1:3:+|chr1:7:+|2|1|2.00|0.13|2.13"));
        var skip = OncologyAnalyzer.DetectFusions(cands, Thresholds, Options with { ApplyReadAssignmentEm = false });
        Assert.That(skip.Select(c => (c.Gene5Prime, c.JunctionReads, c.DiscordantMates)), Is.EqualTo(new[] { ("X", 12, 2), ("Z", 2, 1), ("X", 1, 1) }));
        var lenient = OncologyAnalyzer.DetectFusions(cands, Thresholds, Options with { MinAltPctJunction = 5 });
        Assert.That(lenient, Has.Count.EqualTo(3), "8.3 % >= 5 %: the minor isoform stays");
    }

    [Test]
    public void ReadAssignmentEm_CandidatesWithoutReadIds_AreNotTouched() // documented deviation: the Perl tool always has the id columns
    {
        var calls = OncologyAnalyzer.DetectFusions(new[]
        {
            new Candidate("A", "B", 3, 0, 2, LargeAnchorSupport: true, LeftBreakpoint: "chr1:1:+", RightBreakpoint: "chr1:9:+"),
        }, Thresholds, Options);
        Assert.That(calls, Has.Count.EqualTo(1));
        Assert.That(double.IsNaN(calls[0].EstimatedJunctionReads) && double.IsNaN(calls[0].EstimatedSpanningFragments), Is.True);
        Assert.That(calls[0].Ffpm, Is.EqualTo(5.0).Within(1e-9), "FFPM from the integer counts: (3 + 2) / 1e6 * 1e6");
    }
}
