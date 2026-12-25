my $methyl_type = $ARGV[0];
my $width = 0.05;

open(IN,"<$methyl_type.bedgraph") or die();
open(OUT,">$methyl_type.frequency.txt");
my %frequency = ();
my $all = 0;

while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[3] > 0) {
		$all++;
		$frequency{get_bin($tmp[3])}++;
	}	
}

foreach my $i (sort {$a <=> $b} keys %frequency) {print OUT $i,"\t",sprintf("%.4f",$frequency{$i}/$all),"\n"}

sub get_bin {
	my $number = shift;
	for (my $i = 0; $i < 1; $i+=$width) {
		if ($number > $i and $number <= $i + $width) {
			return $i;
			last;
		}
	}
}