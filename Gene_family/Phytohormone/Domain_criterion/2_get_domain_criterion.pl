use strict;

open(INPUT,"<../Domain_Analysis//Domain_presence.txt") or die();
open(GENE,"<hormone.txt") or die();
open(NAME,"<domain_name.txt") or die();

my %domain = ();
my %name = ();
my @order = ();
my @land = ("Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");

while (<NAME>) {
	chomp;
	my @tmp = split /\t/,$_;
	$name{$tmp[0]} = $tmp[1];
}

while (<INPUT>) {
	chomp;
	my @tmp = split /\t/,$_;
	my $head = $tmp[0];
	$head =~ s/\.p$//gi;
	if ($head =~ /Pp/) {$head =~ s/V3.1.p//gi; $head =~ s/V3.1//gi;}
	if ($head =~ /AagrOXF/) {$head =~ s/_evm.model//gi;}
	if ($head =~ /CYCAS/) {$head =~ s/CYCAS/CYCAS_/gi;}
	$domain{$head} = $tmp[1];
}

while (<GENE>) {
	chomp;
	my @tmp = split /\t/,$_;
	my %gene = ();
	my %domain_count = ();
	my $species_count = 0;
	my @criterion = ();
	if ($tmp[0] eq "Gene") {for (my $i = 1; $i < @tmp; $i++) {push @order,$tmp[$i]}}
	else {for (my $i = 1; $i < @tmp; $i++) {if ($tmp[$i] eq "") {next} @{$gene{$order[$i-1]}} = split /, /,$tmp[$i]}}
	foreach my $sp (@land) {
		if (! exists $gene{$sp}) {next}
		$species_count++;
		foreach my $gene (@{$gene{$sp}}) {
#			if (! exists $domain{$gene}) {print $gene,"\n"}
			if (exists $domain{$gene}) {
				foreach my $domain (split /, /,$domain{$gene}) {
					$domain_count{$domain}{$sp}++;
				}
			}
		}
	}
	foreach my $domain (sort keys %domain_count) {
		if (scalar keys %{$domain_count{$domain}} >= $species_count) {
			push @criterion,$name{$domain};
#			print $tmp[0],"\t",$name{$domain},"\t",join(", ",sort keys %{$domain_count{$domain}}),"\n";
		}
	}
	print $tmp[0],"\t",join(", ",@criterion),"\n";
}