my $class = $ARGV[0];
my $methyl_type = $ARGV[1];

open(IN,"<$class.5k.$methyl_type.methylation_level.txt") or die();
open(OUT,">$class.5k.$methyl_type.result.txt") or die();
my %plot = ();
my $number_all = 0;
while (<IN>) {
	chomp;
	$number_all++;
	my @tmp = split /\t/,$_;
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