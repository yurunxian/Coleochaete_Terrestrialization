use strict;

open(OG,"<New_OG.result.tsv") or die();
open(NONPLANT,"<./HGT/New_seq.nonplant") or die();

my %nonplant = ();

while (<NONPLANT>) {
	chomp;
	my @tmp = split /\t/,$_;
	$nonplant{$tmp[1]}++;
}

while (<OG>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[0] eq "Orthogroup") {print $_,"\n"}
	else {
		print $tmp[0];
		for (my $i = 1; $i < @tmp; $i++) {
			my @gene = ();
			foreach my $gene (split /, /,$tmp[$i]) {if (! exists $nonplant{$gene}) {push @gene,$gene}}
			print "\t",join(", ",@gene);
		}
		print "\n";
	}
}