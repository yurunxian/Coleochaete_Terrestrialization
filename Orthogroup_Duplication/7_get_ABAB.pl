open(IN,"<lineage.50.2.1.txt") or die();
my %result = ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[1] eq 6) {
		my $result = "";
		my @species1 = split /-/,$tmp[3];
		my @species2 = split /-/,$tmp[6];
		if ($species1[6] > 0) {$result .= "A"}
		if ($species1[7] > 0) {$result .= "B"}
		if ($species2[6] > 0) {$result .= "A"}
		if ($species2[7] > 0) {$result .= "B"}
		$result{$result} += 1;
	}
}

foreach my $i (sort keys %result) {print $i,"\t",$result{$i},"\n"}