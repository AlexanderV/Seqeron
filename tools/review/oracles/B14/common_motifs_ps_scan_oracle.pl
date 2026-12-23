#!/usr/bin/perl
# Oracle for PROTMOTIF-COMMON-001: ProteinMotifFinder.CommonMotifs / FindCommonMotifs.
# 1. Compares every PSnnnnn entry of CommonMotifs (parsed from ProteinMotifFinder.cs) with the ID and PA
#    lines of prosite.dat; prints "PA ok|DIFF <ac>" to stderr.
# 2. Runs prositeToRegexp + scanPattern of the ORIGINAL ps_scan.pl 1.91 (defaults, -x 0) for every entry.
#
# Usage: perl common_motifs_ps_scan_oracle.pl ps_scan.pl prosite.dat ProteinMotifFinder.cs proteins.fasta > hits.tsv
#   ps_scan.pl, prosite.dat: see domain_ps_scan_oracle.pl
# Output, one line per (protein, entry) with hits: sequence <tab> accession <tab> start-end,... (0-based inclusive)
use strict; use warnings; use Carp qw(cluck confess);
our ($errstr, $errpos);
my ($scan, $dat, $cs, $fasta) = @ARGV;
sub slurp { open my $h, '<', $_[0] or die "$_[0]: $!"; local $/; <$h> }

my $src = slurp($scan);
for my $name (qw(scanPattern prositeToRegexp)) {
    my ($sub) = $src =~ /^(sub \Q$name\E \{.*?^\})/ms or die "$name not found in $scan";
    eval "no strict; no warnings; $sub; 1" or die $@;
}

my %entry;
for my $e (split m{^//\r?\n}m, slurp($dat)) {
    my ($ac) = $e =~ /^AC   (\w+);/m or next;
    my ($id) = $e =~ /^ID   (\w+);/m;
    my $pa = join '', $e =~ /^PA   (\S+)/mg;
    $pa =~ s/\.$//;
    $entry{$ac} = [$id, $pa];
}

my @motifs;
my $code = slurp($cs);
while ($code =~ /new\("(\w+)", "(\w+)", "([^"]+)",\s*@"/g) {
    my ($ac, $id, $pattern) = ($1, $2, $3);
    push @motifs, [$ac, prositeToRegexp($pattern, 0, 1)];
    next unless $ac =~ /^PS\d{5}$/;
    my $ref = $entry{$ac} // ['?', '?'];
    print STDERR "PA ", ("$id $pattern" eq "@$ref" ? "ok" : "DIFF"), " $ac $id $pattern | @$ref\n";
}

for my $record (split /^>/m, slurp($fasta)) {
    my ($header, @lines) = split /\r?\n/, $record;
    my $seq = join '', @lines;
    next unless length $seq;
    for my $m (@motifs) {
        my $hits = scanPattern($m->[1], $seq, 0, 0);
        print join("\t", $seq, $m->[0], join(',', map { ($_->[1] - 1) . '-' . ($_->[2] - 1) } @$hits)), "\n" if @$hits;
    }
}
