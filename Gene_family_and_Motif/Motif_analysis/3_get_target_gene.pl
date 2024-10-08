use strict;

my %target_gene = ();

foreach my $i (glob '/data/yurx/work/Terrestrialization_new/MEME/dap_data_v4/genes/*') {
	if ($i =~ /genes\/(\S+)/) {
		my $family = $1;
		foreach my $j (glob "/data/yurx/work/Terrestrialization_new/MEME/dap_data_v4/genes/$family/*") {
			if ($j =~ /$family\/(\S+)/) {
				my $experiment = $1;
				my $TF = "";
				if ($experiment =~ /(\S+?)_col/) {$TF = $1}
				open(IN,"</data/yurx/work/Terrestrialization_new/MEME/dap_data_v4/genes/$family/$experiment/chr1-5/chr1-5_GEM_events.nS_targets.txt") or die($TF);
#				print $family,"\t",$TF,"\n";
				while (<IN>) {
					chomp;
					if (/id/) {next}
					my @tmp = split /\t/,$_;
					$target_gene{$TF}{$tmp[1]}++;
				}
			}
		}
	}
}

foreach my $i (sort keys %target_gene) {
	foreach my $j (sort keys %{$target_gene{$i}}) {
		if ($i eq "") {print "At1g64620_100ng20cy_b\t",$j,"\n"}
		else {print $i,"\t",$j,"\n"}
	}
}