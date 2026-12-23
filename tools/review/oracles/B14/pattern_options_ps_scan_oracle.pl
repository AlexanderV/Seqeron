#!/usr/bin/perl
# Oracle for PROTMOTIF-PATTERN-001: FindMotifByProsite(sequence, pattern, PrositeScanOptions).
# Runs prositeToRegexp + scanPattern of the ORIGINAL ps_scan.pl 1.91 for every combination of
# -g (non-greedy), -v (no overlaps), -i (allow includes) and -x (max X: 0, 1, 2, -1 = unlimited).
#
# Usage: perl pattern_options_ps_scan_oracle.pl ps_scan.pl [seed] > hits.tsv
#   ps_scan.pl: see domain_ps_scan_oracle.pl
# Output, one line per (sequence, pattern, options):
#   sequence <tab> pattern <tab> g <tab> v <tab> i <tab> x <tab> start-end,start-end,...  (0-based inclusive)
use strict; use warnings; use Carp qw(cluck confess);
our ($errstr, $errpos);
my ($scan, $seed) = @ARGV;
srand($seed // 14);

open my $s, '<', $scan or die "$scan: $!";
my $src = do { local $/; <$s> };
for my $name (qw(scanPattern prositeToRegexp)) {
    my ($sub) = $src =~ /^(sub \Q$name\E \{.*?^\})/ms or die "$name not found in $scan";
    eval "no strict; no warnings; $sub; 1" or die $@;
}

my @patterns = (
    'A-x(1,3)-C', 'L-x(2,3)-L', '[ST]-x-[RK]', 'N-{P}-[ST]-{P}', '[DE](2,4)-x-K', 'A(1,3)-[ST]',
    '[LIVFM]-x(2,3)-[LIVFM]-x(2,3)-[LIVFM]-x-[LIVFM]', 'C-x(2,4)-C-x(0,3)-H', '<x(0,3)-[ST]-A', '<{C}*>',
    'A-x*-C', 'L-A(2,3)>', 'S-[GA>]', 'B-x(0,2)-Z', '{B}(1,2)-G', '[ST]*-K',
    # terminus inside a bracket: ps_scan resumes on the cut sequence, whose first residue satisfies '<'
    '[<A]-C', '[<A]-x(0,2)-C', '[<GA]-S', '[<A]-x-[C>]', 'x(0,2)-[<A]-S');
my @alphabets = ('ACDEFGHIKLMNPQRSTVWY', 'ACLSTX', 'NDBQEZKXSTPG', 'LIVFMAX', 'CHASX');

for my $n (1 .. 120) {
    my @a = split //, $alphabets[$n % @alphabets];
    my $seq = join '', map { $a[rand @a] } 1 .. 1 + int rand 40;
    for my $pattern (@patterns) {
        for my $g (0, 1) { for my $x (0, 1, 2, -1) {
            my $re = prositeToRegexp($pattern, $g, $x == 0 ? 1 : 0);
            for my $v (0, 1) { for my $i (0, 1) {
                my $hits = scanPattern($re, $seq, ($v ? 1 : 0) | ($i ? 2 : 0), $x);
                print join("\t", $seq, $pattern, $g, $v, $i, $x,
                    join(',', map { ($_->[1] - 1) . '-' . ($_->[2] - 1) } @$hits)), "\n";
            } }
        } }
    }
}
