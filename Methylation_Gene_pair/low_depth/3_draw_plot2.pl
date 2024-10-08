
open(IN,"<random.base.txt") or die();
open(TA,">random.base.TA.result.txt") or die();
open(GA,">random.base.GA.result.txt") or die();
open(GAGA,">random.base.GAGA.result.txt") or die();
open(GENE,">random.base.gene.result.txt") or die();
my %GA = ();
my %GAc = ();
my %TA = ();
my %gene = ();
my $number_all = 0;
while (<IN>) {
	chomp;
	$number_all++;
	my @tmp = split /\t/,$_;
	for (my $i = 2; $i < @tmp; $i++) {
		my @figure = split /\//,$tmp[$i];
		push @{$TA{$i-1}},$figure[0];
		push @{$GAc{$i-1}},$figure[1];
		push @{$GA{$i-1}},$figure[2];
		push @{$gene{$i-1}},$figure[3];
	}
}

foreach my $i (sort {$a <=> $b} keys %GA) {
	my $GA = 0;
	my $GAc = 0;
	my $TA = 0;
	my $gene = 0;
	foreach my $j (@{$GA{$i}}) {$GA += $j}
	foreach my $j (@{$TA{$i}}) {$TA += $j}
	foreach my $j (@{$GAc{$i}}) {$GAc += $j}
	foreach my $j (@{$gene{$i}}) {$gene += $j}
	print TA $i,"\t",sprintf("%.8f",$TA/$number_all),"\n";
	print GA $i,"\t",sprintf("%.8f",$GAc/$number_all),"\n";
	print GAGA $i,"\t",sprintf("%.8f",$GA/$number_all),"\n";
	print GENE $i,"\t",sprintf("%.8f",$gene/$number_all),"\n";
}