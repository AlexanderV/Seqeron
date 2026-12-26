// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Infrastructure;

/// <summary>
/// A sequence as <c>seqClone</c> (<c>ajseqwrite.c</c>) leaves it in the sequence output object (<c>AjPSeqout</c>) that the writers print: the fields of the sequence object cut to its range, with the
/// accuracy values and the feature table. A5-8c3h, B09 F265.
/// </summary>
public sealed class EmbossSeqOut
{
    public string Name = "", Acc = "", Sv = "", Gi = "", Desc = "", Db = "", Setdb = "", Tax = "", Taxcommon = "", Taxid = "", Organelle = "", Type = "", Seq = "";
    public List<string> Acclist = [], Keylist = [], Taxlist = [], Cmtlist = [];
    public string Molecule = "", Class = "", Division = "";
    public List<EmbossSeqRef> Reflist = [];
    public List<EmbossSeqXref> Xreflist = [];
    public EmbossSeqDate? Date;
    public List<EmbossSeqGene> Genelist = [];
    public string Evidence = "";
    public EmbossSeqin.Desc? Fulldesc;

    /// <summary><c>Fulldesc-&gt;Multi</c>; null when the reader made no full description.</summary>
    public List<string>? FullDescMulti;

    /// <summary><c>outseq-&gt;Accuracy</c> (null when the output object never had any): NaN is memory that was never written.</summary>
    public float[]? Accuracy;

    /// <summary>The feature table (<c>outseq-&gt;Fttable</c>) the writers that keep the features in the sequence file print; the range, the reversal and the circular flag are applied by <c>seqClone</c>.</summary>
    public EmbossSeqFeatureTable? Fttable;
    public bool Circular, Rev;

    /// <summary>The text of the feature table in the feature format of the sequence format (<c>ajFeattableWrite</c> of <c>ajFeattabOutNewCSF</c>), for the formats that keep the features in the sequence file (<c>seqoutUfoLocal</c>); empty when the sequence has no table.</summary>
    public string FeatureText = "";

    /// <summary><c>outseq-&gt;Offset</c>: the start of the range minus one.</summary>
    public int Offset;

    public bool IsProtein => Type.Length > 0 && Type[0] == 'P';

    /// <summary>The number of features of the table (<c>ajFeattableGetSize</c>), the sequence version of the type of its <c>Input format</c> (the <c>debug</c> writer).</summary>
    public int FeatureCount => FeatureTableSize ?? Fttable?.Features.Count ?? 0;

    /// <summary>The size of the feature table the trace of the debug writer prints when the object does not hold the table itself (union: the table of the first sequence).</summary>
    public int? FeatureTableSize { get; set; }
}

/// <summary>The state of the output object of a program run (<c>AjPSeqout</c>) and of the writers (the <c>static</c> variables of <c>ajseqwrite.c</c>) that lasts from one sequence to the next.</summary>
public sealed class EmbossSeqWriteRun
{
    /// <summary>The output object after a sequence whose feature output failed (<c>ajSeqoutWriteSeq</c> returns before <c>seqDeclone</c>): <c>seqClone</c> of the next sequence only replaces the fields the sequence has.</summary>
    internal EmbossSeqOut? Carry;

    /// <summary>The counters of the names <c>gnl|BL_ORD_ID|N</c> of the ncbi and gifasta writers.</summary>
    public int NcbiOrdinal, GifastaOrdinal;

    /// <summary>The number of sequences written to the file that is open (<c>outseq-&gt;Count</c>), and to all the files of the run: the DAS writers write their header when it is 0.</summary>
    public int Count, HeaderCount;

    /// <summary>The output is the standard output of the run and it is not a file that can report its position (<c>ajFileResetPos</c> = <c>ftell</c> fails on a pipe): the mase writer then writes no header line. The oracle runs of the programs capture the output through a pipe.</summary>
    public bool StdoutPipe;

    /// <summary>The date of the run (the header of mase).</summary>
    public DateTime RunDate = DateTime.Now;

    /// <summary><c>ajTimeRefToday</c> (the header of the set formats): the date of the clock; the EMBOSS variable <c>timetoday</c> does not change it (the time object is made before the configuration is read), null = <see cref="RunDate"/>.</summary>
    public DateTime? RefToday;

    /// <summary>The name of the program and its arguments (<c>ajUtilGetProgram</c> / <c>ajUtilGetCmdline</c>: the <c>@PG</c> line of SAM files).</summary>
    public string Program = "seqret", CommandLine = "";

    /// <summary>The accuracy values of the output object (<c>outseq-&gt;Accuracy</c>, <c>Qualsize</c>): it keeps its buffer from one sequence to the next, <c>seqClone</c> and <c>seqDeclone</c> zero it.</summary>
    public float[]? OutAccuracy;
    public int OutQualsize;

    /// <summary>The feature text for the next sequence written through the sequence-argument form of <c>Write</c> (programs that write one new sequence: union).</summary>
    public string FeatureText = "";

    /// <summary>The features of the sequences are written to the sequence file (<c>seqoutUfoLocal</c>: the feature output is wanted and no feature file is named).</summary>
    public bool UfoLocal;

    /// <summary>The sequences saved for the formats that write a set (<c>outseq-&gt;Savelist</c>), and the name of the output file (<c>%F</c>).</summary>
    public List<EmbossSeqSaved> Saved = [];

    /// <summary>The bytes of the BAM file that the run has made so far (the writer keeps them until the output is closed, <see cref="EmbossSeqWrite.FinishBam"/>); null: the run has written no BAM sequence.</summary>
    public List<byte>? Bam;

    public string FileName = "";

    /// <summary>The information of the <c>debug</c> writer (null: the program does not give it).</summary>
    public EmbossSeqDebugInfo? Debug;

    /// <summary><c>outseq-&gt;Molecule</c>, <c>Class</c>, <c>Division</c>.</summary>
    public string OutMolecule = "", OutClass = "", OutDivision = "";

    /// <summary><c>outseq-&gt;Type</c>: the type of the last sequence cloned (<c>seqClone</c> sets it when the sequence has one).</summary>
    public string OutType = "";

    /// <summary>The counter of <c>ajSeqSetNameMulti</c> (a <c>static</c> of the library: the one of the run, see <see cref="EmbossFeatureReadContext.NameMulti"/>).</summary>
    public EmbossNameCount NameMulti = new();

    /// <summary>The name of the database for the names of the sequences (<c>-osdbname</c>, <c>outseq-&gt;Setoutdb</c>).</summary>
    public string Setoutdb = "";
}

/// <summary>What the <c>debug</c> writer prints about the output object besides the sequence: the names the program gave it.</summary>
public sealed class EmbossSeqDebugInfo
{
    public string Usa = "", Ufo = "", InputFormat = "", OutputFormat = "", Filename = "", Directory = "", Entryname = "", FileNameOpen = "", Extension = "", OutputType = "gapany";
    public bool Single, Features;
}

/// <summary>A sequence in the save list of the output object (<c>outseq-&gt;Savelist</c>, <c>seqWriteListAppend</c>): the formats that write a set of sequences keep the sequences until the file is closed.</summary>
public sealed class EmbossSeqSaved
{
    public string Name = "", Desc = "", Type = "", Seq = "";
    public float Weight = 1.0f;

    /// <summary>The name of the first gene (<c>Genelist</c>, as <c>ajListPeek</c> returns it); null when the sequence has none.</summary>
    public string? Gene;
}
