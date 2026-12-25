open(IN,"<Coleochaete.TPM") or die();
open(GENE,"<gene_pair.list") or die();
my %type = ();
my %TPM = ();
while (<GENE>) {
	chomp;
	my @tmp = split /\t/,$_;
	my @gene = split /-/,$tmp[0];
	if ($tmp[1] eq "++" or $tmp[1] eq "--") {$type{$gene[0]}="parallel"; $type{$gene[1]}="parallel"}
	if ($tmp[1] eq "+-") {$type{$gene[0]}="convergent"; $type{$gene[1]}="convergent"}
	if ($tmp[1] eq "-+") {$type{$gene[0]}="divergent"; $type{$gene[1]}="divergent"}
}
while (<IN>) {
	chomp;
	my @tmp = split /\t/;
	if (/gene_id/) {next}
	else {
		my $sum = 0;
		$TPM{$tmp[0]} = $tmp[2];
#		for (my $i = 1; $i < @tmp; $i++) {$sum+=$tmp[$i]}
#		$TPM{$tmp[0]} = $sum/(scalar(@tmp)-1);
	}
}

my @gene = sort {$TPM{$b} <=> $TPM{$a}} keys %TPM;

print "parallel\tconvergent\tdivergent\tother\n";
for (my $i = 0; $i < scalar keys %TPM; $i+= 45) {
	my ($parallel,$convergent,$divergent,$other) = (0,0,0);
	for (my $j = $i; $j < $i+225; $j++) {
		if ($type{$gene[$j]} eq "parallel") {$parallel++}
		elsif ($type{$gene[$j]} eq "convergent") {$convergent++}
		elsif ($type{$gene[$j]} eq "divergent") {$divergent++}
		else {$other++}
	}
	print $parallel/225,"\t",$convergent/225,"\t",$divergent/225,"\t",$other/225,"\n";
}