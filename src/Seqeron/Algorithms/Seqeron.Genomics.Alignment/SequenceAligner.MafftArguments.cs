using System.Globalization;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAligner
{
    /// <summary>
    /// The variables of the script <c>mafft</c> that are empty: <c>v=`expr "$1" - 0`</c> of a word that starts like a number and is not an integer (<c>--maxiterate 1e3</c>, <c>--thread 1.5</c>) leaves them empty, and the script then passes no word
    /// where it passes <c>$v</c>, so that the option before it takes the next word of the command line.
    /// </summary>
    [Flags]
    internal enum MafftUnsetVariables
    {
        None = 0,
        MaxIterate = 1,           // $iterate
        Retree = 2,               // $cycledisttbfast
        Threads = 4,              // $numthreads
        ThreadsProgressive = 8,   // $numthreadstb
        ThreadsIterate = 16,      // $numthreadsit
        GroupSize = 32,           // $groupsize
        PartSize = 64,            // $partsize
        MaxAnchorSeparation = 128, // $maxanchorseparation
        RandomSeed = 256,         // $randomseed
        LastE = 512,              // $last_e
        LastM = 1024,             // $last_m
        LocalPairOffset = 2048,   // $laof
        GlobalPairOffset = 4096,  // $pgaof
    }

    /// <summary><c>arguments()</c> of a program stopped: an unknown letter, a value that is not there or words that are left over.</summary>
    internal sealed partial class MafftGlobals
    {
        /// <summary>
        /// The end of <c>arguments()</c>: <c>if( argc == 1 ) cut = atof( *argv );</c> takes one word that is left, more words (or an unknown letter, which sets <c>argc = 0</c> and lets the loop count it down to a negative number) stop the program.
        /// </summary>
        /// <param name="left">The number of words the loop did not read (-1 after an unknown letter).</param>
        /// <param name="message">The message of the program.</param>
        /// <param name="oneAllowed">False for the programs that have no <c>cut</c> (<c>dndpre</c>).</param>
        internal void EndOfArguments(int left, string message, bool oneAllowed = true)
        {
            if (left == 0 || (left == 1 && oneAllowed))
                return;
            throw new MafftArgumentsException(Log + message);
        }

        /// <summary>The value of an option that is the last word: <c>myatoi( NULL )</c> / <c>myatof( NULL )</c> print their message and stop.</summary>
        internal MafftArgumentsException MissingValue(string reader) => new(Log + "Error in " + reader + "()\n");

        /// <summary>
        /// <c>default:</c> of the switch of <c>arguments()</c>: "illegal option c". A letter that the program knows but that this port does not implement is refused (the script <c>mafft</c> does not pass it).
        /// </summary>
        /// <param name="c">The letter.</param>
        /// <param name="known">The letters of the program's switch.</param>
        /// <param name="program">The program's name.</param>
        internal void IllegalOption(char c, string known, string program)
        {
            if (known.Contains(c, StringComparison.Ordinal))
                throw new NotSupportedException("The MAFFT option -" + c + " of " + program + " is not available in this port (the script mafft does not pass it).");
            Report("illegal option " + c.ToString(CultureInfo.InvariantCulture) + "\n");
        }

        // the letters of the switches of arguments() (mafft 7.505, after the preprocessor)
        internal const string DisttbfastLetters = "iIVfQghkbjmCsaKyt^TrDPLexHnqXEA&@NMSBFlGUuvdOJwWYzZp:";
        internal const string TbfastLetters = "iIeoVfQghkbjmlrcCsRaKyt^TDPLOSHXEqn@AMNBFGUuvdJwWYzZp=:+";
        internal const string PairlocalalignLetters = "ifgOEQhkbjmldpCIweuKcnxaDPUStLYZsGBTHMRrNAVFvy=:Jo";
        internal const string DvtditrLetters = "iKIeofQghkbjmlrcCHtpsSaNDPROTBAM@FuUVJZYLnXEWzw=:";
        internal const string AddsingleLetters = "iIeofQghkbjmlrcCRSaKy^tTDPOXEqnHAMNBFGUxVpuvdWJwLYzZ%:";
        internal const string SplittbfastLetters = "psifQghkbjmTlnaSZUxtrDPeOLANMCFGvdoJXEqzw:";
    }
}
