namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAligner
{
    internal sealed partial class MafftScriptRun
    {
        /// <summary>Line 2499 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string TbfastExternalCommand = @"""$prefix/tbfast"" -W $minimumweight -V ""-""$gopdist -s $unalignlevel $legacygapopt $mergearg $outnum $addarg $add2ndhalfarg -C $numthreadstb $rnaopt $weightopt $treeinopt $treeoutopt $distoutopt $seqtype $model -f ""-""$gop -Q $spfactor -h $aof $param_fft $localparam $algopt $treealg $scoreoutarg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2530 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string TbfastScarnaCommand = @"""$prefix/tbfast"" _ -C $numthreads $seqtype $model -f $pggop -Q $spfactor -s -d ""$prefix"" _ -+ $iterate -W $minimumweight -V ""-""$gopdist -s $unalignlevel $legacygapopt $mergearg $outnum $addarg $add2ndhalfarg -C $numthreadstb $rnaopt $weightopt $treeinopt $treeoutopt $distoutopt $seqtype $model -f ""-""$gop -Q $spfactor -h $aof $param_fft $localparam $algopt $treealg $scoreoutarg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2543 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string TbfastNodeGlobalCommand = @"""$prefix/tbfast"" -W $minimumweight -V ""-""$gopdist -s $unalignlevel $legacygapopt $mergearg $outnum $addarg $add2ndhalfarg -C $numthreadstb $rnaopt $weightopt -U $treeoutopt $distoutopt $seqtype $model -f ""-""$gop -Q $spfactor -h $aof $param_fft $localparam $algopt $treealg $scoreoutarg $focusarg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2552 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string TbfastNodeLocalCommand = @"""$prefix/tbfast"" -W $minimumweight -V ""-""$gopdist -s $unalignlevel $legacygapopt $mergearg $termgapopt $outnum $addarg $add2ndhalfarg -C $numthreadstb $rnaopt $weightopt -U $treeoutopt $distoutopt $seqtype $model -f ""-""$gop -Q $spfactor -h $aof $param_fft $localparam $algopt $treealg $scoreoutarg $focusarg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2558 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string TbfastGlobalCommand = @"""$prefix/tbfast"" _ -u $unalignlevel $localparam -C $numthreads $seqtype $model -g $pgexp -f $pggop -Q $spfactor -h $pgaof -A $usenaivepairscore $focusarg _ -+ $iterate -W $minimumweight -V ""-""$gopdist -s $unalignlevel $legacygapopt $mergearg $outnum $addarg $add2ndhalfarg -C $numthreadstb $rnaopt $weightopt $treeinopt $treeoutopt $distoutopt $seqtype $model -f ""-""$gop -Q $spfactor -h $aof $param_fft $localparam $algopt $treealg $scoreoutarg $focusarg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2567 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string TbfastLocalCommand = @"""$prefix/tbfast"" _ -u $unalignlevel $localparam -C $numthreads $seqtype $model -g $lexp -f $lgop -Q $spfactor -h $laof -L $usenaivepairscore $focusarg _ -+ $iterate -W $minimumweight -V ""-""$gopdist -s $unalignlevel $legacygapopt $mergearg $termgapopt $outnum $addarg $add2ndhalfarg -C $numthreadstb $rnaopt $weightopt $treeinopt $treeoutopt $distoutopt $seqtype $model -f ""-""$gop -Q $spfactor -h $aof $param_fft $localparam $algopt $treealg $scoreoutarg $focusarg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2575 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string TbfastGenafCommand = @"""$prefix/tbfast"" _ -u $unalignlevel $localparam -C $numthreads $seqtype $model -g $lexp -f $lgop -Q $spfactor -h $laof -O $LGOP -E $LEXP -N $usenaivepairscore $focusarg _ -+ $iterate -W $minimumweight -V ""-""$gopdist -s $unalignlevel $legacygapopt $mergearg $termgapopt $outnum $addarg $add2ndhalfarg -C $numthreadstb $rnaopt $weightopt $treeinopt $treeoutopt $distoutopt $seqtype $model -f ""-""$gop -Q $spfactor -h $aof $param_fft $localparam $algopt $treealg $scoreoutarg $focusarg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2623 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string TbfastHybridCommand = @"""$prefix/tbfast"" -W $minimumweight -V ""-""$gopdist -s $unalignlevel $legacygapopt $mergearg $termgapopt $outnum $addarg $add2ndhalfarg -C $numthreadstb $rnaopt $weightopt $treeinopt $treeoutopt $distoutopt $seqtype $model -f ""-""$gop -Q $spfactor -h $aof $param_fft $localparam $algopt $treealg $scoreoutarg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2657 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string TbfastRetreeCommand = @"""$prefix/tbfast"" -W $minimumweight -V ""-""$gopdist -s $unalignlevel $legacygapopt $mergearg $termgapopt $outnum -C $numthreadstb $rnaopt $weightopt $treeoutopt $distoutopt $memopt $seqtype $model -f ""-""$gop -Q $spfactor -h $aof $param_fft $localparam $algopt -J $treealg $scoreoutarg < pre > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2647 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string DisttbfastCommand = @"""$prefix/disttbfast"" -q $npickup -E $cycledisttbfast -V ""-""$gopdist -s $unalignlevel $legacygapopt $mergearg -W $tuplesize $termgapopt $outnum $addarg $add2ndhalfarg -C $numthreads-$numthreadstb $memopt $weightopt $treeinopt $treeoutopt $distoutopt $seqtype $model -g $gexp -f ""-""$gop -Q $spfactor -h $aof $param_fft $algopt $treealg $scoreoutarg $anchoropt -x $maxanchorseparation $oneiterationopt < infile > pre 2>> ""$progressfile""";

        /// <summary>Line 2619 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string DisttbfastHybridCommand = @"""$prefix/disttbfast"" -E 1 -s $unalignlevel $legacygapopt -W $tuplesize $termgapopt $outnum $addarg $add2ndhalfarg -C $numthreads-$numthreadstb $memopt $weightopt $treeinopt $treeoutopt -T -y $seqtype $model -f ""-""$gop -Q $spfactor -h $aof $param_fft $algopt $treealg $scoreoutarg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2667 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string DvtditrCommand = @"""$prefix/dvtditr"" -W $minimumweight $bunkatsuopt -E $fixthreshold -s $unalignlevel $legacygapopt $mergearg $outnum -C $numthreadsit -t $randomseed $rnaoptit $memopt $scorecalcopt $localparam -z 50 $seqtype $model -f ""-""$gop -Q $spfactor -h $aof -I $iterate $weightopt $treeinopt $algoptit $treealg -p $parallelizationstrategy $scoreoutarg -K $nadd < pre > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2501 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string DndblastCommand = @"""$prefix/dndblast"" < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Lines 2629 and 2655 of the script <c>mafft</c> 7.505 (the first and the later passes of <c>--parttree</c>), as bash writes the commands in its message.</summary>
        private const string SplittbfastCommand = @"""$prefix/splittbfast"" $legacygapopt $algopt $splitopt $partorderopt $parttreeoutopt $memopt $seqtype $model -f ""-""$gop -Q $spfactor -h $aof -p $partsize -s $groupsize $treealg $outnum -i infile > pre 2>> ""$progressfile""";

        private const string SplittbfastAlignedCommand = @"""$prefix/splittbfast"" $legacygapopt -Z $algopt $splitopt $partorderopt $parttreeoutopt $memopt $seqtype $model -f ""-""$gop -Q $spfactor -h $aof -p $partsize -s $groupsize $treealg $outnum -i infile > pre 2>> ""$progressfile""";

        /// <summary>Line 2616 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string PairlocalalignHybridCommand = @"""$prefix/pairlocalalign"" $addarg -C $numthreads $seqtype $model -g $lexp -f $lgop -Q $spfactor -h $laof -Y < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2540 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string NodepairGlobalCommand = @"""$prefix/nodepair"" $lhlimit -u $unalignlevel $localparam -C $numthreads $seqtype $model -g $pgexp -f $pggop -Q $spfactor -h $pgaof -A $usenaivepairscore $focusarg $treeinopt $treeoutopt -i infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2548 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string NodepairLocalCommand = @"""$prefix/nodepair"" $lhlimit -u $unalignlevel $localparam -C $numthreads $seqtype $model -g $lexp -f $lgop -Q $spfactor -h $laof -L $usenaivepairscore $focusarg $treeinopt $treeoutopt -i infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2554 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string NodepairGenafCommand = @"""$prefix/nodepair"" $lhlimit -u $unalignlevel $localparam -C $numthreads $seqtype $model -g $lexp -f $lgop -Q $spfactor -h $laof -O $LGOP -E $LEXP -N $usenaivepairscore $focusarg $treeinopt $treeoutopt -i infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2308 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string SetdirectionCommand = @"""$prefix/setdirection"" $mergearg -d _direction -i infile > infiled 2>> ""$progressfile""";

        /// <summary>Line 2565 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string AddSingleCommand = @"""$prefix/addsingle"" $codonposopt $codonscoreopt -Q 100 $legacygapopt -O $outnum $addsinglearg $addarg $add2ndhalfarg -C $numthreads $memopt $weightopt $treeinopt $treeoutopt $distoutopt $seqtype $model -f ""-""$gop -h $aof $param_fft $localparam $algopt $treealg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2597 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string AddSingleMultiCommand = @"""$prefix/addsingle"" $codonposopt $codonscoreopt -Q 100 $legacygapopt -d -O $outnum $addsinglearg $addarg $add2ndhalfarg -C $numthreads $memopt $weightopt $treeinopt $treeoutopt $distoutopt $seqtype $model -f ""-""$gop -h $aof $param_fft $localparam $algopt $treealg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2637 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string AddSingleKtuplesMultiCommand = @"""$prefix/addsingle"" $codonposopt $codonscoreopt -Q 100 $legacygapopt -d -W $tuplesize -O $outnum $addsinglearg $addarg $add2ndhalfarg -C $numthreads $memopt $weightopt $treeinopt $treeoutopt $distoutopt $seqtype $model -f ""-""$gop -h $aof $param_fft $localparam $algopt $treealg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>Line 2645 of the script <c>mafft</c> 7.505, as bash writes the command in its message.</summary>
        private const string AddSingleKtuplesCommand = @"""$prefix/addsingle"" $codonposopt $codonscoreopt -Q 100 $legacygapopt -W $tuplesize -O $outnum $addsinglearg $addarg $add2ndhalfarg -C $numthreads $memopt $weightopt $treeinopt $treeoutopt $distoutopt $seqtype $model -f ""-""$gop -h $aof $param_fft $localparam $algopt $treealg < infile > /dev/null 2>> ""$progressfile""";

        /// <summary>The command line of the branch of the script that runs <paramref name="program"/>: bash names it when a signal kills the program (<see cref="MafftCrashException"/>).</summary>
        private string CrashCommandText(string program, bool memsavetree) => program switch
        {
            "disttbfast" => _distance == "hybrid" ? DisttbfastHybridCommand : DisttbfastCommand,
            "dvtditr" => DvtditrCommand,
            "dndblast" => DndblastCommand,
            "splittbfast" => SplittbfastCommand,
            "splittbfast -Z" => SplittbfastAlignedCommand,
            "setdirection" => SetdirectionCommand,
            "addsingle" => _distance switch { "lastmulti" or "multi" => AddSingleMultiCommand, "ktuplesmulti" => AddSingleKtuplesMultiCommand, "local" or "last" or "hybrid" => AddSingleCommand, _ => AddSingleKtuplesCommand },
            "pairlocalalign" => PairlocalalignHybridCommand,
            "nodepair" => _distance switch { "global" => NodepairGlobalCommand, "local" => NodepairLocalCommand, _ => NodepairGenafCommand },
            _ => _distance switch
            {
                "global" => memsavetree ? TbfastNodeGlobalCommand : TbfastGlobalCommand,
                "local" => memsavetree ? TbfastNodeLocalCommand : TbfastLocalCommand,
                "localgenaf" => memsavetree ? TbfastNodeLocalCommand : TbfastGenafCommand,
                "hybrid" or "last" => TbfastHybridCommand,
                "scarna" => TbfastScarnaCommand,
                "ktuples" => TbfastRetreeCommand,
                _ => TbfastExternalCommand,
            },
        };
    }
}
