namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The programs <c>formatdb</c> and <c>blastall</c> of NCBI BLAST (the C toolkit, "legacy BLAST") that <c>dndblast</c> of <c>mafft --blastpair</c> starts. BLAST is not part of MAFFT nor of this assembly: an implementation is
/// supplied through <see cref="MafftInstallation.Blast"/> (or <see cref="MafftOptions.BlastPrograms"/>). <c>dndblast</c> reads the XML of <c>blastall -m 7</c> line by line and finds the lines by the indentation the C toolkit
/// writes (two blanks per level: ten in front of <c>&lt;Hit_def&gt;</c>, fourteen in front of <c>&lt;Hsp_score&gt;</c>); the XML of BLAST+ is indented differently and is not understood by the program.
/// </summary>
public interface IBlastPrograms
{
    /// <summary><c>formatdb -i DATABASE -o F</c> (with <c>-p f</c> in front for nucleotides).</summary>
    /// <param name="databaseFasta">The text of the file the database is made of.</param>
    /// <param name="nucleotide">Whether <c>-p f</c> is given.</param>
    /// <returns>What the program writes to standard error (its exit status is not looked at).</returns>
    string FormatDatabase(string databaseFasta, bool nucleotide);

    /// <summary>
    /// <c>blastall -e 1e10 -p blastn -m 7 -i QUERY -d DATABASE</c> (nucleotides) or <c>blastall -G 10 -E 1 -e 1e10 -p blastp -m 7 -i QUERY -d DATABASE</c>.
    /// </summary>
    /// <param name="databaseFasta">The text the database was made of by the last <see cref="FormatDatabase"/>.</param>
    /// <param name="queryFasta">The text of the query file (one sequence).</param>
    /// <param name="nucleotide">Whether the program is <c>blastn</c>.</param>
    /// <returns>Standard output (the XML), standard error and the exit status; a status other than 0 stops <c>dndblast</c> with "error in fasta".</returns>
    MafftProgramResult Search(string databaseFasta, string queryFasta, bool nucleotide);
}
