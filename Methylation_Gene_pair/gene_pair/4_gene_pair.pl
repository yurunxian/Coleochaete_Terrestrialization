my @stress = ();
my %pair_type = ();
my %TPM = ();

open(IN,"<Coleochaete.avergae.TPM") or die();
open(GENE,"<gene_pair.list") or die();

while (<IN>) {
	chomp;
	my @tmp = split /\t/;
	if (/gene_id/) {
		for (my $i = 1; $i < @tmp; $i++) {push @stress,$tmp[$i]}
	}
	else {
		for (my $i = 1; $i < @tmp; $i++) {$TPM{$tmp[0]}{$stress[$i-1]} = $tmp[$i]}
	}
}

while (<GENE>) {
	chomp;
	my @tmp = split /\t/,$_;
	my @gene = split /-/,$tmp[0];
	if ($tmp[1] ne "") {$pair_type{$gene[0]} = $tmp[1]; $pair_type{$gene[1]} = $tmp[1]}
}

foreach my $i (sort keys %TPM) {
	if (!exists $pair_type{$i}) {$pair_type{$i} = "nonpair"}
	foreach my $j (@stress) {
		if ($TPM{$i}{$j} > 0) {print "$i\t$j\t$pair_type{$i}\t$TPM{$i}{$j}\n";}
	}
}