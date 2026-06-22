use strict;

open(INPUT,"<../Domain_Analysis//Domain_presence.txt") or die();
open(GENE,"<hormone.txt") or die();
open(NAME,"<domain_name.txt") or die();
open(CRITERION,"<hormone.domain_criterion.txt") or die();

my %domain = ();
my %name = ();
my %criterion = ();
my @order = ();

while (<NAME>) {
	chomp;
	my @tmp = split /\t/,$_;
	$name{$tmp[0]} = $tmp[1];
}

while (<CRITERION>) {
	chomp;
	my @tmp = split /\t/,$_;
	$criterion{$tmp[0]} = $tmp[1]."\t".$tmp[2];
}

while (<INPUT>) {
	chomp;
	my @tmp = split /\t/,$_;
	my $head = $tmp[0];
	$head =~ s/\.p$//gi;
	if ($head =~ /Pp/) {$head =~ s/V3.1.p//gi; $head =~ s/V3.1//gi;}
	if ($head =~ /AagrOXF/) {$head =~ s/_evm.model//gi;}
	if ($head =~ /CYCAS/) {$head =~ s/CYCAS/CYCAS_/gi;}
	if ($head =~ /kfl/) {$head =~ s/_v1.1//gi;}
	my @domain = ();
	foreach my $i (split /, /, $tmp[1]) {
		push @domain,$name{$i};
	}
	$domain{$head} = join(", ",@domain);
}

while (<GENE>) {
	chomp;
	my @tmp = split /\t/,$_;
	my %gene = ();
	my %final = ();
	my %number = ();
	my %total = ();
	if ($tmp[0] eq "Gene") {for (my $i = 1; $i < @tmp; $i++) {push @order,$tmp[$i]}}
	else {for (my $i = 1; $i < @tmp; $i++) {if ($tmp[$i] eq "") {next} @{$gene{$order[$i-1]}} = split /, /,$tmp[$i]}}
	foreach my $sp (@order) {
		if (! exists $gene{$sp}) {next}
		for (my $i = 0; $i < @{$gene{$sp}}; $i++) {
			my $gene = $gene{$sp}[$i];
			$total{$sp}++;
			if (exists $domain{$gene}) {
				my $judge = domain_x_gene($criterion{$tmp[0]},$domain{$gene});
				if ($judge eq 1) {$number{$sp}++; push @{$final{$sp}},$gene{$sp}[$i]}
#				else {print $gene{$sp}[$i],"\n"}
			}
		}
	}
	print $tmp[0];
#	foreach my $sp (@order) {
#		if (! exists $total{$sp}) {print "\t"}
#		elsif (! exists $number{$sp}) {print "\t0/",$total{$sp}}
#		else {print "\t",$number{$sp},"/",$total{$sp}}
#	}
	foreach my $sp (@order) {
		if (! exists $final{$sp}) {print "\t"}
		else {print "\t",join(", ",@{$final{$sp}})}
	}
	print "\n";
}

sub domain_x_gene {
	my ($criterion,$domain) = @_;
	my @criterion = split /\t/,$criterion;
	my ($number,$total) = (0,0);
	if ($criterion[0] eq "-") {return "1"}
	else {
		foreach my $i (split /, /,$criterion[0]) {
			my $tmp = 0;
			$total++;
			if ($i =~ /\|/) {foreach my $j (split /\|/,$i) {if ($domain =~ /$j/) {$tmp++}}}
			else {if ($domain =~ /$i/) {$tmp++}}
			if ($tmp > 0) {$number++}
		}
		if ($criterion[1] =~ /\S/) {foreach my $i (split /, /,$criterion[1]) {if ($domain =~ /$i/) {$number = 0}}}
		if ($number eq $total) {return "1"}
		else {return "0"}
	}
}