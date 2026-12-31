#!/usr/bin/perl
# ssrflank.pl - SSRFlank: genome-scale Primer3 input from MISA results
#
# Creates a Primer3 (v2.x) input file from MISA results, writing only the SSR
# plus its flanks as the template, so that it scales to large genomes.
# Use it after SSR identification (MISA) and before primer design (Primer3).
#
# Author: Dr. Himanshu Dubey, CSB-ISBR
# Credits: based on primer3_in.pl by Thomas Thiel, as updated for Primer3 v2 by
# Matt Gitzendanner, University of Florida (p3_in.MAG.pl).
#
# Usage: perl ssrflank.pl [options] <misa_file> <genome_fasta> [flank=250] [min_flank=50]
#
# Options:
#   --skip-mono        make no primers for mononucleotide SSRs (MISA type p1)
#   --settings FILE    read Primer3 settings (TAG=value lines) from FILE
#                      instead of the built-in ones below
#
# The genome may be plain or gzipped (.gz) FASTA.
# With MISA v2.1, misa.ini must contain "GFF: false", or no .misa file is made.
#
# Outputs (named after the .misa file):
#   *.p3in     Primer3 input
#   *.p3map    motif and genomic position of each template
#   *.exclude  SSRs left out, with the reason

use strict;
use warnings;
use Getopt::Long;

my $usage = "Usage: $0 [--skip-mono] [--settings FILE] <misa_file> <genome_fasta> [flank=250] [min_flank=50]\n";
my ($skip_mono, $settings_file);
GetOptions('skip-mono' => \$skip_mono, 'settings=s' => \$settings_file) or die $usage;
die $usage if @ARGV < 2 || @ARGV > 4 || grep { !/^\d+$/ } @ARGV[2 .. $#ARGV];
my ($misa_file, $genome_file, $flank, $min_flank) = @ARGV;
$flank     = 250 unless defined $flank;
$min_flank = 50  unless defined $min_flank;
die "Error: flank ($flank) must not be smaller than min_flank ($min_flank)\n"
    if $flank < $min_flank;

# Settings of p3_in.MAG.pl, except: no N allowed in a primer (was 1), and
# PRIMER_OPT_TM written out (60 is also Primer3's default). Edit here.
my $settings = <<'END';
PRIMER_TASK=generic
PRIMER_PRODUCT_SIZE_RANGE=100-500
PRIMER_MAX_END_STABILITY=250
PRIMER_MAX_SELF_END=3
PRIMER_MAX_POLY_X=3
PRIMER_MAX_END_GC=3
PRIMER_MAX_NS_ACCEPTED=0
PRIMER_MIN_SIZE=19
PRIMER_OPT_SIZE=21
PRIMER_MAX_SIZE=26
PRIMER_MIN_TM=55
PRIMER_OPT_TM=60
PRIMER_MAX_TM=65
PRIMER_PAIR_MAX_DIFF_TM=5
PRIMER_MIN_GC=40
PRIMER_MAX_GC=65
PRIMER_MAX_SELF_ANY=5
END
if (defined $settings_file) {
    open(my $fh, '<', $settings_file) or die "Error: cannot open $settings_file: $!\n";
    $settings = '';
    while (<$fh>) {
        s/[\r\n]+$//;
        $settings .= "$_\n" if /^PRIMER_\w+=/;    # ignores title and blank lines
    }
}

# The target plus one primer on each side must fit in the largest product.
my ($ranges)     = $settings =~ /^PRIMER_PRODUCT_SIZE_RANGE=(.+)$/m;
my ($min_primer) = $settings =~ /^PRIMER_MIN_SIZE=(\d+)/m;
die "Error: settings need PRIMER_PRODUCT_SIZE_RANGE and PRIMER_MIN_SIZE\n"
    unless $ranges && $min_primer;
my ($max_product) = sort { $b <=> $a } $ranges =~ /-(\d+)/g;
die "Error: PRIMER_PRODUCT_SIZE_RANGE must look like 100-500\n" unless $max_product;
my $max_target = $max_product - 2 * $min_primer;

# Index the MISA table by exact sequence ID.
# Columns: ID, SSR nr., SSR type, SSR, size, start, end
my (%ssr, $total);
my $mono = 0;
open(my $misa, '<', $misa_file) or die "Error: cannot open $misa_file: $!\n";
while (<$misa>) {
    s/[\r\n]+$//;
    my ($id, $nr, $type, $motif, $size, $start) = split /\t/;
    next unless defined $start && $start =~ /^\d+$/;    # header line
    # Unpatched MISA v2.1 can write megabases here for overlapping SSRs.
    $motif = substr($motif, 0, 100) . '...[cut]' if length $motif > 2000;
    push @{ $ssr{$id} }, join("\t", $nr, $size, $start, $type, $motif);
    $total++;
}
close $misa;
die "Error: no SSRs found in $misa_file\n" unless $total;

(my $base = $misa_file) =~ s/\.misa$//;
my $genome;
if ($genome_file =~ /\.gz$/) {
    open($genome, '-|', 'gzip', '-dc', $genome_file) or die "Error: cannot run gzip: $!\n";
}
else {
    open($genome, '<', $genome_file) or die "Error: cannot open $genome_file: $!\n";
}
open(my $out,    '>', "$base.p3in")     or die "Error: cannot write $base.p3in: $!\n";
open(my $map,    '>', "$base.p3map")    or die "Error: cannot write $base.p3map: $!\n";
open(my $excl,   '>', "$base.exclude")  or die "Error: cannot write $base.exclude: $!\n";
print $map "SEQUENCE_ID\tseq\ttemplate_start\ttemplate_end\tssr_start\tssr_size\tssr_type\tssr\n";
print $excl "seq\tssr_nr\treason\n";

my ($written, $excluded) = (0, 0);
my ($id, $seq) = (undef, '');
while (my $line = <$genome>) {
    if ($line =~ /^>(.*)/) {
        process();
        my $header = $1;
        $header =~ s/^\s+|\s+$//g;
        my ($first_word) = split /\s+/, $header;
        $header =~ s/\s/_/g;                            # MISA does this too
        $id = exists $ssr{$header} ? $header : $first_word;
        $seq = '';
    }
    elsif (defined $id && exists $ssr{$id}) {
        $line =~ tr/0-9 \t\r\n//d;                      # same clean-up as MISA
        $seq .= $line;
    }
}
process();
close $genome or die "Error: reading $genome_file failed\n";
close $_ or die "Error: write failed: $!\n" for $out, $map, $excl;

my $missing = $total - $written - $excluded - $mono;
print "$total SSRs read, $written records created, $excluded excluded (see $base.exclude)\n";
print "$mono mononucleotide SSRs skipped\n" if $skip_mono;
print "WARNING: $missing SSRs had no matching sequence in $genome_file\n" if $missing;

sub process {
    return unless defined $id && exists $ssr{$id};
    my $len = length $seq;
    my @list = sort { $a->[2] <=> $b->[2] } map { [split /\t/] } @{ delete $ssr{$id} };
    my $longest = 0;
    for (@list) { $longest = $_->[1] if $_->[1] > $longest }

    for my $i (0 .. $#list) {
        my ($nr, $size, $start, $type, $motif) = @{ $list[$i] };    # start is 1-based
        my $end = $start + $size - 1;
        die "Error: SSR ${id}_$nr ends at $end but the sequence has $len bp; wrong genome file?\n"
            if $end > $len;
        if ($skip_mono && $type eq 'p1') { $mono++; next }

        my $left  = $start - 1 < $flank  ? $start - 1  : $flank;
        my $right = $len - $end < $flank ? $len - $end : $flank;

        # Pad the target by up to 3 bp each side so primers do not touch the repeat.
        my $pad_l = $left  < 3 ? $left  : 3;
        my $pad_r = $right < 3 ? $right : 3;
        my $target_len = $pad_l + $size + $pad_r;

        my $reason = $left < $min_flank || $right < $min_flank
                   ? "short_flank(left=$left,right=$right)"
                   : $target_len > $max_target ? "ssr_too_long($size)" : '';
        if ($reason) {
            print $excl "$id\t$nr\t$reason\n";
            $excluded++;
            next;
        }

        my $from = $start - $left;                      # template, 1-based genomic
        my $to   = $end + $right;

        # Other SSRs inside the template: primers must not overlap them.
        my @regions;
        for (my $j = $i - 1; $j >= 0 && $list[$j][2] + $longest > $from; $j--) {
            push @regions, region($list[$j], $from, $to);
        }
        for (my $j = $i + 1; $j <= $#list && $list[$j][2] <= $to; $j++) {
            push @regions, region($list[$j], $from, $to);
        }

        # Primer3 wants <start>,<length>, 0-based and relative to the template.
        print $out "SEQUENCE_ID=${id}_$nr\n",
            'SEQUENCE_TEMPLATE=', substr($seq, $from - 1, $to - $from + 1), "\n",
            'SEQUENCE_TARGET=', $left - $pad_l, ",$target_len\n",
            (@regions ? "SEQUENCE_EXCLUDED_REGION=@regions\n" : ''),
            $settings, "=\n";
        print $map join("\t", "${id}_$nr", $id, $from, $to, $start, $size, $type, $motif), "\n";
        $written++;
    }
}

# Part of an SSR that lies inside the template, as "<start>,<length>" (0-based).
sub region {
    my ($other, $from, $to) = @_;
    my $s = $other->[2];
    my $e = $s + $other->[1] - 1;
    $s = $from if $s < $from;
    $e = $to   if $e > $to;
    return $e < $s ? () : ($s - $from) . ',' . ($e - $s + 1);
}
