open(MAIN,"<maker.primary.gff3") or die();
open(NEW,"<braker.primary.gff3") or die();
open(IN,"<genome.size") or die();
my %genome = ();
my %new = ();
my %new_coord = ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	$genome{$tmp[0]} = "0" x $tmp[1];
}

while (<MAIN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[2] eq "mRNA") {
		substr($genome{$tmp[0]},$tmp[3]-1,$tmp[4]-$tmp[3]+1) = "1" x ($tmp[4]-$tmp[3]+1);
	}
}

while (<NEW>) {
	my @tmp = split /\t/,$_;
	if (@tmp <= 8) {next}
	if ($tmp[2] eq "gene") {
		if ($tmp[8] =~ /ID=(\S+?);/) {
			$head = $1;
			push @{$new{$head}},$_;
			$new_coord{$head} = $tmp[0]."-".$tmp[3]."-".$tmp[4];
		}
	}
	else {
		push @{$new{$head}},$_;
	}
}

foreach my $i (sort keys %new) {
	my @tmp = split "-",$new_coord{$i};
	my @overlap = substr($genome{$tmp[0]},$tmp[1]-1,$tmp[2]-$tmp[1]+1) =~ /1/gi;
	if (@overlap <= 30) {
		print @{$new{$i}};
	}
}