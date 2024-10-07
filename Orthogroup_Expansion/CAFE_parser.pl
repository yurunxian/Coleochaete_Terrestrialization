use strict;

my $dir = "/data/yurx/work/Terrestrialization_new/Expansion/233";

open (CHANGE,"<$dir/Base_change.tab") or die();
open (P,"<$dir/Base_family_results.txt") or die();
open (TREE,"<$dir/Base_asr.tre") or die();

my %branch = ();
my %significant_family = ();
my %significant_branch = ();
my %expansion = ();
my %contraction = ();

while (<P>) {
	chomp;
	if (/#/) {next}
	my @tmp = split /\s+/,$_;
	if ($tmp[2] eq "y") {$significant_family{$tmp[0]} = $tmp[1]}
}

while (<TREE>) {
	if (/TREE\s+(OG\S+)\s+/) {
		my $OG = $1;
		my @significant = $_ =~ /(<\d+>)\*/gi;
		if (scalar @significant > 0) {@{$significant_branch{$OG}} = sort @significant}
	}
}

while (<CHANGE>) {
	chomp;
	my @tmp = split /\s+/,$_;
	if (/FamilyID/) {
		for (my $i = 1; $i < scalar @tmp; $i++) {
			if ($tmp[$i] =~ /(<\d+>)/) {$branch{$1} = $i}
		}
	}
	else {
		if (! exists $significant_family{$tmp[0]}) {next}
		foreach my $i (@{$significant_branch{$tmp[0]}}) {
			if ($tmp[$branch{$i}] > 0) {push @{$expansion{$i}},$tmp[0]}
			elsif ($tmp[$branch{$i}] < 0) {push @{$contraction{$i}},$tmp[0]}
		}
	}
}

foreach my $i (sort keys %branch) {
	print $i,"\t";
	if (exists $expansion{$i}) {print "Expansion\t",scalar @{$expansion{$i}},"\t",join(", ",@{$expansion{$i}}),"\n"} else {print "0\n"}
	print $i,"\t";
	if (exists $contraction{$i}) {print "Contraction\t",scalar @{$contraction{$i}},join(", ",@{$contraction{$i}}),"\n"} else {print "0\n"}
	print "\n";
}