#!/usr/bin/env perl
# Runs the original filter code of STAR-Fusion and FusionFilter on rows from stdin (review 2026-09, B23; see README.md).
# The subs, sort statements and loops are cut out of the original scripts and evaluated unchanged; only the file and process handling around them is replaced.
#   perl starfusion_oracle.pl <STAR-Fusion dir> <FusionFilter dir> <AnnotFilterRule.pm> annot|rt|pipeline [key=value ...] < rows
# annot:    name annots left right                      -> reason or PASS, one line per row ("UNDEF" = undef)
# rt:       id name J annots left_dinuc right_dinuc     -> ids of the rows that pass, in output order
# pipeline: name splice J S brkA brkB ldas annots left_dinuc right_dinuc junction_reads spanning_frags   (ldas "-" = undef; read names "-" = counts only)
#           -> name|brkA|brkB|J|S|ldas|est_J|est_S|FFPM|score, rows joined by ";" (score = score_fusion of STAR-Fusion.filter)
use strict; use warnings; use Data::Dumper; use List::Util qw(max min sum);
my ($star, $ff, $rule, $mode, @kv) = @ARGV; die "usage: see the head of this file\n" unless $mode;
my %o = (minJ=>1, minSum=>2, minSpan=>5, ldas=>1, single=>1, maxProm=>10, minPct=>20, dist=>-1, em=>0, minAlt=>10, spans=>'', pairs=>'', total=>0, minFfpm=>0, annot=>0, rt=>0, until=>'', exception=>'');
for (@kv) { my ($k, $v) = split /=/, $_, 2; die "unknown option $k" unless exists $o{$k}; $o{$k} = $v; }
unshift @INC, "$star/PerlLib", "$ff/lib";
require FusionEM; require Gene_overlap_check; require($rule =~ m|^/| ? $rule : "./$rule");
if ($o{exception} ne '') { no warnings; *AnnotFilterRule::fusion_has_junction_reads_exception = sub { $_[0] eq $o{exception} }; }

# globals of the original scripts
our ($MIN_NOVEL_JUNCTION_SUPPORT, $REQUIRE_LDAS, $NON_REF_SPLICE_SCORE_PENALTY_FACTOR, $AGGREGATE_NOVEL_JUNCTION_DIST) = (3, $o{ldas}, 0.5, $o{dist});
our ($MIN_ALT_PCT_JUNCTION, $SKIP_EM_FLAG, $genome_lib_dir, $DEBUG) = ($o{minAlt}, !$o{em}, "x", 0);
our $EXCLUDE_LOCI_OVERLAP_CHECK = $o{spans} eq '' ? 1 : 0;
our ($BLAST_PAIRS_IDX, %PAIRS, @FINAL, @FREE_PASS, $FREE_PASS_REGEX);

sub slurp { open(my $f, "<", $_[0]) or die "$_[0]: $!"; local $/; <$f> }
sub cut { my ($src, $re, $what) = @_; $src =~ $re or die "not found: $what"; $1 }
my ($sf, $pr, $bl, $rt) = map { slurp($_) } "$star/util/STAR-Fusion.filter", "$ff/util/promiscuity_filter.pl", "$ff/util/blast_filter.pl", "$star/util/filter_likely_RT_artifacts.pl";
my $code = join "\n",
    (map { cut($sf, qr/(^sub $_ \{.*?^\})/ms, $_) } qw(EM_assign_reads_and_penalize_multimaps remove_minor_nonref_isoforms merge_neighboring_nonref_splice fusions_within_range merge_fusions
        remove_fusions_with_insufficient_support score_fusion select_highest_scoring_fusion_per_breakpoint sort_fusions)),
    (map { cut($pr, qr/(^sub $_ \{.*?^\})/ms, $_) } qw(remove_promiscuous_fusions filter_promiscuous_low_pct_prom_dom filter_remaining_promiscuous_fusions count_fusion_partners
        get_max_sum_support_fusion_partner is_promiscuous reassess_loci_count)),
    cut($bl, qr/(sub examine_seq_similarity \{.*?\n\}\n)/s, "examine_seq_similarity"), cut($rt, qr/(sub fusion_has_junction_reads_exception \{.*?\n\}\n)/s, "RT exception");
eval "no warnings; $code"; die $@ if $@;
my $sort = qr/(\@fusions = reverse sort \{.*?\} \@fusions;)/s;
my ($promiscuity_sort, $blast_sort) = (cut($pr, $sort, "promiscuity sort"), cut($bl, $sort, "blast sort"));
$bl =~ /(my \$junction_score_amplifier = .*?;)\s*\n\s*(my \$score = .*?;)/s or die "blast score"; my $blast_score = "$1\n$2"; $blast_score =~ s/^my //mg;
my $blast_loop = cut($bl, qr/(    foreach my \$fusion \(\@fusions\) \{.*?\n    \}\n)\n\n    close \$filter_ofh;/s, "blast loop");
my $rt_sort = cut($rt, qr/(\@rows = reverse sort \{.*?\} \@rows;)/s, "RT sort");
my $rt_loop = cut($rt, qr/(foreach my \$row \(\@rows\) \{.*?\n    \}\n)\n    ## write output/s, "RT loop");
my $free_pass = cut($rt, qr/(my \@FREE_PASS = qw\(.*?\);)/s, "free pass"); $free_pass =~ s/^my //; eval $free_pass; $FREE_PASS_REGEX = join("|", @FREE_PASS);

# stand-ins for the tab writer / reader and the tied blast_pairs.idx
{ package Wr; sub new { bless {final => $_[1]}, $_[0] } sub write_row { push @main::FINAL, $_[1] if $_[0]{final} } }
{ package Rd; sub new { bless {}, shift } sub get_row_val { my ($s, $r, $k) = @_; die "no column $k" unless exists $r->{$k}; $r->{$k} } }
{ package Idx; sub get_value { $main::PAIRS{$_[1]} } }
$BLAST_PAIRS_IDX = bless {}, 'Idx';
my $delim_reader = Rd->new;
sub rt_filter { no warnings; my @rows = @_; my (@passed_rows, @filtered_rows, %passed, %failed); eval "$rt_sort\n$rt_loop"; die $@ if $@; @passed_rows }

my @in = map { chomp; [split /\t/, $_, -1] } <STDIN>;
no warnings;
if ($mode eq 'annot') {
    for my $x (@in) {
        my ($name, @v) = map { $_ eq 'UNDEF' ? undef : $_ } @$x;
        my $reason = AnnotFilterRule::examine_fusion_prediction({ '#FusionName'=>$name, annots=>$v[0], LeftBreakpoint=>$v[1], RightBreakpoint=>$v[2] });
        print $reason || "PASS", "\n";
    }
    exit 0;
}
if ($mode eq 'rt') {
    print join(",", map { $_->{id} } rt_filter(map { +{ id=>$_->[0], '#FusionName'=>$_->[1], JunctionReadCount=>$_->[2], annots=>$_->[3], LeftBreakDinuc=>$_->[4], RightBreakDinuc=>$_->[5] } } @in)), "\n";
    exit 0;
}
die "unknown mode $mode" unless $mode eq 'pipeline';
if ($o{pairs} ne '') { %PAIRS = map { $_ => 1 } grep { length } split /\n/, slurp($o{pairs}); }
my $gene_overlap_checker = $o{spans} ne '' ? Gene_overlap_check->new($o{spans}) : undef;
my $drop = Wr->new(0);

# STAR-Fusion.filter main
my @f;
for my $x (@in) {
    my ($n, $sp, $J, $S, $a, $b, $l, $an, $ld, $rd, $jr, $fr) = @$x; my ($ga, $gb) = split /--/, $n;
    if ($jr ne '-') {
        ($jr, $fr) = map { join ",", sort split /,/ } $jr, $fr;
        ($J, $S) = map { $_ eq "." ? 0 : scalar(split /,/) } $jr, $fr;
    }
    push @f, { fusion_name=>$n, splice_type=>$sp, SpliceType=>$sp, J=>$J, S=>$S, brkptA=>$a, brkptB=>$b, geneA=>$ga, geneB=>$gb, junction_reads=>$jr, spanning_frags=>$fr, ldas=>($l eq '-' ? undef : $l),
        row => { '#FusionName'=>$n, LeftGene=>$ga, RightGene=>$gb, SpliceType=>$sp, LeftBreakpoint=>$a, RightBreakpoint=>$b, annots=>$an, LeftBreakDinuc=>$ld, RightBreakDinuc=>$rd } };
    score_fusion($f[-1]);
}
@f = sort_fusions(@f);
if ($o{dist} >= 0) { @f = merge_neighboring_nonref_splice(\@f, $drop); @f = sort_fusions(@f); }
@f = remove_fusions_with_insufficient_support(\@f, $drop, $o{minJ}, $o{minSum}, $o{minSpan});
@f = select_highest_scoring_fusion_per_breakpoint(\@f, $drop) if $o{single};
my %multimap_counts;
EM_assign_reads_and_penalize_multimaps(\@f, \%multimap_counts, "x") if $o{em};
@f = sort_fusions(@f);
if ($o{em}) {
    my $removed = 0; @f = remove_minor_nonref_isoforms(\@f, $drop, \$removed);
    EM_assign_reads_and_penalize_multimaps(\@f, \%multimap_counts, "x") if $removed;
}
$_->{star_score} = $_->{score} for @f;
if ($o{until} ne 'support') {
    # blast_filter.pl on the rows that STAR-Fusion.filter writes
    for my $f (@f) {
        ($f->{row}{JunctionReadCount}, $f->{row}{SpanningFragCount}) = $f->{junction_reads} eq '-' ? ($f->{J}, $f->{S}) : map { $_ eq "." ? 0 : scalar(split /,/) } $f->{junction_reads}, $f->{spanning_frags};
        $f->{row}{$_} = defined($f->{$_}) ? $f->{$_} : "NA" for qw(est_J est_S);
        $f->{row}{_f} = $f;
    }
    my @fusions = map {
        my ($row, $fusion_name, $num_LR) = ($_->{row}, $_->{fusion_name}, 0); my ($J, $S) = @$row{$row->{est_J} ne "NA" ? qw(est_J est_S) : qw(JunctionReadCount SpanningFragCount)};
        my ($junction_score_amplifier, $score); eval $blast_score; die $@ if $@; +{ row=>$row, fusion_name=>$fusion_name, geneA=>$_->{geneA}, geneB=>$_->{geneB}, score=>$score } } @f;
    eval $blast_sort; die $@ if $@;
    my (%AtoB, %BtoA, %already_approved); my ($final_ofh_writer, $filter_ofh_writer) = (Wr->new(1), $drop);
    eval $blast_loop; die $@ if $@;
    # promiscuity_filter.pl
    @fusions = map { my $f = $_->{_f}; my ($J, $S) = defined($f->{est_J}) ? @$f{qw(est_J est_S)} : @$f{qw(J S)}; +{ %$f, count_J=>$f->{J}, count_S=>$f->{S}, J=>$J, S=>$S, score=>$J*4+$S, sum_JS=>$J+$S } } @FINAL;
    eval $promiscuity_sort; die $@ if $@;
    @f = remove_promiscuous_fusions(\@fusions, $drop, $o{maxProm}, $o{minPct});
    # driver: FFPM column (compute_FFPM: "%.4f" per term), annotation filter, RT-artifact filter, min_FFPM
    for (@f) { $_->{FFPM} = $o{total} > 0 ? sprintf("%.4f", $_->{J} / $o{total} * 1e6) + sprintf("%.4f", $_->{S} / $o{total} * 1e6) : "NA"; ($_->{J}, $_->{S}) = @$_{qw(count_J count_S)}; $_->{row}{_f} = $_; }
    @f = grep { !AnnotFilterRule::examine_fusion_prediction($_->{row}) } @f if $o{annot};
    @f = map { $_->{_f} } rt_filter(map { $_->{row} } @f) if $o{rt};
    @f = grep { $_->{FFPM} >= $o{minFfpm} } @f if $o{total} > 0 && $o{minFfpm} > 0;
}
print join(";", map { my $f = $_; join "|", @$f{qw(fusion_name brkptA brkptB J S)}, map { defined($f->{$_}) ? $f->{$_} : "NA" } qw(ldas est_J est_S FFPM star_score) } @f), "\n";
