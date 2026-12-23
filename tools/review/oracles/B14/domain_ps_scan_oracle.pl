#!/usr/bin/perl
# Oracle for PROTMOTIF-DOMAIN-001 (ProteinMotifFinder.FindDomains).
# Runs prositeToRegexp + scanPattern of the ORIGINAL ps_scan.pl (greedy, overlap, no include, as
# `ps_scan -x 0`: X in the sequence matches only x / {..} elements) for the four FindDomains signatures, whose PA lines are read from a real prosite.dat.
#
# Usage: perl domain_ps_scan_oracle.pl ps_scan.pl prosite.dat proteins.fasta > hits.tsv
#   ps_scan.pl : raw.githubusercontent.com/ebi-pf-team/interproscan/master/core/jms-implementation/
#                support-mini-x86-32/bin/prosite/ps_scan.pl
#   prosite.dat: bio.nic.funet.fi/pub/mirrors/ftp.expasy.org/databases/prosite/prosite.dat (release 2026_04 used)
# Output: id <tab> PROSITE accession <tab> start <tab> end   (0-based inclusive, as FindDomains)
use strict; use warnings; use Carp qw(cluck confess);
our ($errstr, $errpos);
my ($scan, $dat, $fasta) = @ARGV;

open my $s, '<', $scan or die "$scan: $!";
my $src = do { local $/; <$s> };
for my $name (qw(scanPattern prositeToRegexp)) {
    my ($sub) = $src =~ /^(sub \Q$name\E \{.*?^\})/ms or die "$name not found in $scan";
    eval "no strict; no warnings; $sub; 1" or die $@;
}

my @acs = qw(PS00028 PS00678 PS00107 PS00017);
my (%pa, $ac);
open my $d, '<', $dat or die "$dat: $!";
while (<$d>) {
    $ac = $1 if /^AC   (PS\d+);/;
    $pa{$ac} .= $1 if /^PA   (\S+)/ && defined $ac;
}
s/\.$// for values %pa;
print STDERR "$_\t$pa{$_}\n" for @acs;
my %re = map { $_ => prositeToRegexp($pa{$_}, 0, 1) } @acs;   # preventX = 1, as -x 0

open my $f, '<', $fasta or die "$fasta: $!";
my (@ids, %seq);
while (<$f>) {
    chomp;
    if (/^>(\S+)/) { push @ids, $1; $seq{$1} = '' } else { $seq{$ids[-1]} .= uc }
}
for my $id (@ids) {
    for my $ac (@acs) {
        print join("\t", $id, $ac, $_->[1] - 1, $_->[2] - 1), "\n"
            for @{ scanPattern($re{$ac}, $seq{$id}, 0, 0) };
    }
}
