#!/usr/bin/env perl
use strict;
use warnings;
while (<>) {
    if (/^#/) { print; next; }
    chomp;
    my @fields = split /\t/, $_, -1;
    die "Invalid VCF line $.\n" if @fields < 8;
    $fields[2] = join "_", @fields[0,1];
    print join("\t", @fields), "\n";
}
