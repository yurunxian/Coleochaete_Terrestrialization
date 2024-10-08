open(FAS,"<Coleochaete.v3.primary.pep") or die();
my $head = "";
my %fasta = ();
while (<FAS>) {
	chomp;
	if (/>(\S+)/) {$head = $1} else {$fasta{$head} += length $_} 
}
open(FAS,"<braker.primary.pep") or die();
while (<FAS>) {
	chomp;
	if (/>(\S+)/) {$head = $1} else {$fasta{$head} += length $_} 
}

open(TAB,"<braker.v3.out") or die();
my %blast = ();
while (<TAB>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[2] >= 90 and $tmp[3] >= 50 and $tmp[9]-$tmp[8]+1 >= $fasta{$tmp[1]} * 0.7) {
		push @{$blast{$tmp[0]}},($tmp[1]."&".$tmp[6]."&".$tmp[7]);
	}
}

foreach my $i (sort keys %blast) {
	if (scalar @{$blast{$i}} > 1) {
		my @part = ();
		my $string = "0" x $fasta{$i};
		foreach my $hit (@{$blast{$i}}) {
			my @tmp = split "&",$hit;
			my $string2 = substr($string,$tmp[1]-1,$tmp[2]-$tmp[1]+1);
			my @cover = $string2 =~ /1/gi;
			if (scalar @cover <= 10) {
				push @part,$tmp[0];
			}
#			print $string,"\n";
			substr($string,$tmp[1]-1,$tmp[2]-$tmp[1]+1) = "1" x ($tmp[2]-$tmp[1]+1);
		}
		my $TPM = 0;
		if (scalar @part > 1) {
			print $i,"\t",join(", ",@part),"\n";
		}
	}
}