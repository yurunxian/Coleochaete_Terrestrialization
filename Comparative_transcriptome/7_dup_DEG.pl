use strict;

my %species_DEG = ("Marchantia"=>1,"Physcomitrium"=>1,"Arabidopsis"=>1);
my @species_land = ("Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Arabidopsis","Oryza");
my @stress = ("Cold","Drought","Heat","High_light");
my @species = ("Marchantia","Physcomitrium","Arabidopsis");
my %DEG2OG = ();
my %stress = ();

foreach my $sp (@species) {
	open(DEG,"</data/yurx/work/Terrestrialization_new/Comparative_transcriptome/DEG/$sp.DEG") or die();
	my @stress = ();
	while (<DEG>) {
		chomp;
		my @tmp = split /\t/, $_;
		if (/gene_id/) {for (my $i = 1; $i < @tmp; $i++) {push @stress,$tmp[$i]}}
		else {
			for (my $i = 1; $i < @tmp; $i++) {
				if ($tmp[$i] =~ /Up/) {$stress{$stress[$i-1]}{$tmp[0]} = "Up"}
				elsif ($tmp[$i] =~ /Down/) {$stress{$stress[$i-1]}{$tmp[0]} = "Down"}
			}
		}
	}
}

open(IN,"</data/yurx/work/Terrestrialization_new/Orthogroup/lineage.50.2.1.txt") or die();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	my @overlap = ();
	my %species1 = ();
	my %species2 = ();
	my %gene1_motif = ();
	my %gene2_motif = ();
	my @gene1 = split /, /,$tmp[4];
	my @gene2 = split /, /,$tmp[7];
	my %motif_filter = ();
	my %motif_filter2 = ();

	foreach my $i (@gene1) {
		my ($sp,$gene) = get_sp_name($i);
		if ($sp eq "Marchantia" or $sp eq "Physcomitrium" or $sp eq "Arabidopsis") {push @{$species1{$sp}},$gene}
	}
	foreach my $i (@gene2) {
		my ($sp,$gene) = get_sp_name($i);
		if ($sp eq "Marchantia" or $sp eq "Physcomitrium" or $sp eq "Arabidopsis") {push @{$species2{$sp}},$gene}
	}

	foreach my $i (keys %species_DEG) {
		if (exists $species1{$i} and exists $species2{$i}) {push @overlap,$i}
	}
	if ($tmp[1] ne 6 or scalar @overlap < 2) {next}

	my %result = ();
	my %gene1 = ();
	my %gene2 = ();
	foreach my $stress (@stress) {
		my %count1 = ();
		my %count2 = ();
		foreach my $sp (@species) {
			foreach my $gene (@{$species1{$sp}}) {
				if (exists $stress{$stress}{$gene}) {push @{$count1{$sp}},$gene; push @{$gene1{$gene}}, $stress."(".$stress{$stress}{$gene}.")"}
			}
			foreach my $gene (@{$species2{$sp}}) {
				if (exists $stress{$stress}{$gene}) {push @{$count2{$sp}},$gene; push @{$gene2{$gene}}, $stress."(".$stress{$stress}{$gene}.")"}
			}
		}
		if (scalar keys(%count1) * scalar keys(%count2) eq 0 and scalar keys(%count1) + scalar keys(%count2) >= 2) {
			if (scalar keys %count1 >= 2 and scalar keys %count2 eq 0) {push @{$result{"1"}},$stress}
			elsif (scalar keys %count2 >= 2 and scalar keys %count1 eq 0) {push @{$result{"2"}},$stress}
		}

#		if (scalar %count1 * scalar %count2 eq 0 and scalar %count1 + scalar %count2 >= 2) {print $stress,"\t",$tmp[0],"\t",join(", ",@gene1),"\t",join(", ",@gene2),"\n"}
	}


	if (scalar keys %result > 0) {
		print $tmp[0],"\t",$tmp[1],"\t";
		if (exists $result{"1"}) {
			print join(", ",@{$result{"1"}}),"\t";
			foreach my $gene (keys %gene1){print $gene,":",join(", ",@{$gene1{$gene}}),"; "}
			print "\t",$tmp[4],"\t"; 
		}
		else {
			print "-\t";
			foreach my $gene (keys %gene1){print $gene,":",join(", ",@{$gene1{$gene}}),"; "}
			print "\t",$tmp[4],"\t"; 
		}
		if (exists $result{"2"}) {
			print join(", ",@{$result{"2"}}),"\t";
			foreach my $gene (keys %gene2){print $gene,":",join(", ",@{$gene2{$gene}}),"; "}
			print "\t",$tmp[7],"\n"; 
		}
		else {
			print "-\t";
			foreach my $gene (keys %gene2){print $gene,":",join(", ",@{$gene2{$gene}}),"; "}
			print "\t",$tmp[7],"\n"; 
		}
	}
}

sub get_sp_name {
	my $gene = shift;
	if ($gene =~ /^(\S+?)\_(\S+)/) {
		my ($sp,$name) = ($1,$2);
		$name =~ s/\.\d+//gi;
		return $sp,$name;
	}
}