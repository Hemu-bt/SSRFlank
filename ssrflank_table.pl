#!/usr/bin/perl
# ssrflank_table.pl - SSRFlank: primer table from Primer3 output
#
# Converts Primer3 (v2.x) output into a tab-separated table, with primer
# positions on the genome. Use it after ssrflank.pl and Primer3.
#
# Author: Dr. Himanshu Dubey, CSB-ISBR
#
# Credits: based on prim_output.pl by Thomas Thiel, as updated for Primer3 v2 by
# Matt Gitzendanner, University of Florida (p3_out.MAG.pl).
#
# Usage: perl ssrflank_table.pl [--pairs N] <primer3_output> <p3map_file>
#
#   --pairs N   primer pairs to report per SSR (default 3)
#
# Outputs (named after the Primer3 output file):
#   *.results.tsv   one row per SSR with primers; positions are 1-based genomic
#   *.failed.tsv    SSRs without primers, with the reason

use strict;
use warnings;
use Getopt::Long;

my $usage = "Usage: $0 [--pairs N] <primer3_output> <p3map_file>\n";
my $pairs = 3;
GetOptions('pairs=i' => \$pairs) or die $usage;
die $usage if @ARGV != 2 || $pairs < 1;
my ($p3_file, $map_file) = @ARGV;

# Template positions and SSR details written by ssrflank.pl
my %map;
open(my $map, '<', $map_file) or die "Error: cannot open $map_file: $!\n";
my $header = <$map>;
die "Error: $map_file is not a .p3map file from ssrflank.pl\n"
    unless defined $header && $header =~ /^SEQUENCE_ID\tseq\ttemplate_start\ttemplate_end\tssr_start\tssr_size\tssr_type\tssr\s*$/;
while (<$map>) {
    s/[\r\n]+$//;
    my ($id, $rest) = split /\t/, $_, 2;
    $map{$id} = $rest;
}
close $map;

(my $base = $p3_file) =~ s/\.(?:p3out|out)$//;
open(my $in,   '<', $p3_file)            or die "Error: cannot open $p3_file: $!\n";
open(my $out,  '>', "$base.results.tsv") or die "Error: cannot write $base.results.tsv: $!\n";
open(my $fail, '>', "$base.failed.tsv")  or die "Error: cannot write $base.failed.tsv: $!\n";

my @ssr_cols = ('ID', 'SSR nr.', 'SSR type', 'SSR', 'size', 'start', 'end');
print $out join("\t", @ssr_cols, map {
    my $n = $_;
    map { "$_$n" } ('FORWARD PRIMER', 'F Tm', 'F GC%', 'F size', 'F start', 'F end',
                    'REVERSE PRIMER', 'R Tm', 'R GC%', 'R size', 'R start', 'R end',
                    'PRODUCT size');
} 1 .. $pairs), "\n";
print $fail join("\t", @ssr_cols, 'reason'), "\n";

my ($ok, $failed) = (0, 0);
my %rec;
while (<$in>) {
    s/[\r\n]+$//;
    if ($_ eq '=') { report(); %rec = (); next }
    my ($tag, $value) = split /=/, $_, 2;
    $rec{$tag} = $value if defined $value;
}
warn "WARNING: $p3_file ends in the middle of a record; Primer3 may have been interrupted\n"
    if %rec;
close $_ or die "Error: write failed: $!\n" for $out, $fail;
print "$ok SSRs with primers (see $base.results.tsv)\n",
      "$failed SSRs without primers (see $base.failed.tsv)\n";

sub report {
    my $id = $rec{SEQUENCE_ID};
    return unless defined $id;
    die "Error: $id is not in $map_file; the two files do not belong together\n"
        unless exists $map{$id};
    my ($seq, $t_start, undef, $start, $size, $type, $motif) = split /\t/, $map{$id};
    my ($nr) = $id =~ /_(\d+)$/;
    my @row = ($seq, $nr, $type, $motif, $size, $start, $start + $size - 1);

    if (!$rec{PRIMER_PAIR_NUM_RETURNED}) {
        print $fail join("\t", @row, $rec{PRIMER_ERROR} || 'no_suitable_primers'), "\n";
        $failed++;
        return;
    }
    # Primer3 positions are 0-based in the template. For the right primer it
    # gives the rightmost base (the 5' end).
    for my $n (0 .. $pairs - 1) {
        if (!defined $rec{"PRIMER_LEFT_${n}_SEQUENCE"}) { push @row, ('') x 13; next }
        my ($l_pos, $l_len) = split /,/, $rec{"PRIMER_LEFT_$n"};
        my ($r_pos, $r_len) = split /,/, $rec{"PRIMER_RIGHT_$n"};
        my $l = $t_start + $l_pos;
        my $r = $t_start + $r_pos;
        push @row,
            @rec{ map { "PRIMER_LEFT_${n}_$_" } qw(SEQUENCE TM GC_PERCENT) },
            $l_len, $l, $l + $l_len - 1,
            @rec{ map { "PRIMER_RIGHT_${n}_$_" } qw(SEQUENCE TM GC_PERCENT) },
            $r_len, $r - $r_len + 1, $r,
            $rec{"PRIMER_PAIR_${n}_PRODUCT_SIZE"};
    }
    print $out join("\t", @row), "\n";
    $ok++;
}
