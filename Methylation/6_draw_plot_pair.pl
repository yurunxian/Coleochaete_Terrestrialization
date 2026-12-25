#my $class = $ARGV[0];
my $methyl_type = $ARGV[0];
my $pair_type = $ARGV[1];

open(IN,"<gene.5k.$methyl_type.methylation_level.txt") or die();
open(GENE,"<gene_pair.list") or die();
open(OUT,">gene.$methyl_type.$pair_type.txt") or die();
my %plot = ();
my %pair = ();
my $number_all = 0;
while (<GENE>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[1] eq "++" or $tmp[1] eq "--" ) {
#	if ($tmp[1] eq $pair_type) {
		my @gene = split /-/,$tmp[0];
		if ($tmp[1] ne "") {$pair{$gene[0]}++; $pair{$gene[1]}++}
	}
}

while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if (!exists $pair{$tmp[0]}) {next}
	$number_all++;
	for (my $i = 2; $i < @tmp; $i++) {
		my @figure = split /\//,$tmp[$i];
		if ($figure[1] >= 1) {push @{$plot{$i-1}},$figure[0]/$figure[1]}
#		else {push @{$plot{$i-1}},0}
	}
}

foreach my $i (sort {$a <=> $b} keys %plot) {
	my $sum = 0;
	my $number = 1;
	foreach my $j (@{$plot{$i}}) {
		$sum += $j;
		$number++;
	}
	print OUT sprintf("%.8f",$sum/scalar(@{$plot{$i}})),"\n";
}