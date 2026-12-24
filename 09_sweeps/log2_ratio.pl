#!/usr/bin/env perl
use strict;
use warnings;
die "Usage: log2_ratio.pl denominator.windowed.pi numerator.windowed.pi\n" unless @ARGV == 2;
my %den;
for my $file (0, 1) {
    open my $fh, '<', $ARGV[$file] or die $!;
    while (<$fh>) {
        chomp;
        next if /^CHROM/;
        my @fields = split /\t/;
        next unless @fields >= 5 && $fields[4] =~ /^[0-9.eE+-]+$/ && $fields[4] > 0;
        my $key = join "\t", @fields[0..2];
        if (!$file) { $den{$key} = $fields[4]; next; }
        next unless exists $den{$key};
        print $key, "\t", log($fields[4] / $den{$key}) / log(2), "\n";
    }
    close $fh;
}
