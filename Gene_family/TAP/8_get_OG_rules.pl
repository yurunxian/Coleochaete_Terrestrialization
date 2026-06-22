use strict;
use warnings;

open (OG,"<TAPscan2OG.txt") or die();
open (RULE,"<./database/rules_v82.txt") or die();

my %OG = ();
my %rules = ();

while (<OG>) {
	chomp;
	if (/#/) {next}
	my @tmp = split /\t/,$_;
	push @{$OG{$tmp[0]}},$tmp[1];
}

while (<RULE>) {
	chomp;
	if (/#/) {next}
	my @tmp = split /;/,$_;
	if ($tmp[2] eq "should") {push @{$rules{$tmp[0]}{"0"}},$tmp[1]} else {push @{$rules{$tmp[0]}{"1"}},$tmp[1]}
}

foreach my $i (sort keys %OG) {
	if (! exists $OG{$i}) {@{$OG{$i}} = ()}
	if (! exists $rules{$i}{"0"}) {@{$rules{$i}{"0"}} = ()}
	if (! exists $rules{$i}{"1"}) {@{$rules{$i}{"1"}} = ()}
	print "$i\t",join(", ",@{$OG{$i}}),"\t",join(", ",@{$rules{$i}{"1"}}),"\t",join(", ",@{$rules{$i}{"0"}}),"\n";
}