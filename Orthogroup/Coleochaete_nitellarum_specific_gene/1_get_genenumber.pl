use strict;

open (IN,"<Coleochaetophyceae_Orthogroup.tsv") or die();

while (<IN>) {
	if (/Orthogroup/) {print}
	else {
		chomp;
		my @tmp = split /\t/,$_;
		print $tmp[0];
		for (my $i = 1; $i < 28; $i++) {
			if (!$tmp[$i]) {print "\t0"; next}
			if ($tmp[$i] eq "") {print "\t0"}
			else {
				my @gene = split /, /,$tmp[$i];
				print "\t",scalar @gene;
			}
		}
		print "\n";
	}
}