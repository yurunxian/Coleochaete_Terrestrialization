use Modern::Perl;

my %domain = ();
my @order = ();
foreach my $i (glob '/Domain_recombination/*') {
	if ($i =~ /Domain_\S+\/(\S+?).txt$/) {
		my $species = $1;
		push @order,$species;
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

say "Desc\tDomain\t",join("\t",@order);
foreach my $i (sort keys %domain) {
	my @output = ();
	my $count = 0;
	foreach my $j (@order) {
		if (!exists $domain{$i}{$j}) {$domain{$i}{$j} = 0} else {$count++}
		push @output,$domain{$i}{$j};
	}
	if ($count >= 3) {
		print "(null)\t",$i,"\t";
		print join("\t",@output);
		print "\n";
	}
}