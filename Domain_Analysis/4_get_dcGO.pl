my %GOterm = ();
open(IN,"<database/allPFAM2GO.individual") or die();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[3] > 2) {
		push @{$GOterm{$tmp[0]}},$tmp[1];
	}
}

my %domain = ();

foreach my $i (glob 'Domain_presence/*') {
	if ($i =~ /Domain_\S+\/(\S+?).txt$/) {
		my $species = $1;
		open(IN,"<$i") or die();
		while (<IN>) {
			chomp;
			if (!/PF/) {next}
			my @tmp = split /\t/,$_;
			if ($tmp[1] =~ /,/) {
				foreach my $j (split /, /,$tmp[1]) {$domain{$j}{$species}++}
			}
			else {$domain{$tmp[1]}{$species}++}
		}
	}
}

foreach my $i (sort keys %domain) {
	my $domain = "";
	if ($i =~ /(\S+)\.\S+/) {
		$domain = $1;
	}
	if (scalar keys %{$domain{$i}} > 1) {
#		print $domain,"\t",scalar keys %{$domain{$i}},"\n";
		foreach my $j (@{$GOterm{$domain}}) {print $j,"\t",$domain,"\n"}
	}
}