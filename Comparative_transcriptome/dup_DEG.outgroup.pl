use strict;
require 5.10.0;

my %species_DEG = ("Marchantia"=>1,"Physcomitrium"=>1,"Arabidopsis"=>1);
my @species_land = ("Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Arabidopsis","Oryza");
my @stress = ("Cold","Drought","Heat","High_light","UVB");
my @type = ("Cold (Up)","Drought (Up)","Heat (Up)","High_light (Up)", "UVB (Up)","Cold (Down)","Drought (Down)","Heat (Down)","High_light (Down)","UVB (Down)");
my @species = ("Marchantia","Physcomitrium","Arabidopsis","Oryza");
my @algae = ("Mesostigma","Mesotaenium","Coleochaete","Penium","Zygnema");
my %statistics = ();
my %statistics_OG = ();
my %DEG2OG = ();
my %stress = ();

foreach my $sp (@species) {
	open(DEG,"<./DEG/$sp.DEG") or die();
	my @stress_tmp = ();
	while (<DEG>) {
		chomp;
		my @tmp = split /\t/, $_;
		if (/gene_id/) {for (my $i = 1; $i < @tmp; $i++) {push @stress_tmp,$tmp[$i]}}
		else {
			for (my $i = 1; $i < @tmp; $i++) {				
				if ($tmp[$i] > 0) {
					my $type = $stress_tmp[$i-1]." (Up)";
					$stress{$type}{$tmp[0]} = "Up";
				}
				elsif ($tmp[$i] < 0) {
					my $type = $stress_tmp[$i-1]." (Down)";
					$stress{$type}{$tmp[0]} = "Down";
				}
			}
		}
	}
}

foreach my $sp (@algae) {
	open(DEG,"<./DEG/$sp.DEG") or die();
	my @stress_tmp = ();
	while (<DEG>) {
		chomp;
		my @tmp = split /\t/, $_;
		if (/gene_id/) {for (my $i = 1; $i < @tmp; $i++) {push @stress_tmp,$tmp[$i]}}
		else {
			if ($sp eq "Mesostigma") {$tmp[0] =~ s/\./_/gi}
			for (my $i = 1; $i < @tmp; $i++) {				
				if ($tmp[$i] > 0) {
					my $type = $stress_tmp[$i-1]." (Up)";
					$stress{$type}{$tmp[0]} = "Up";
				}
				elsif ($tmp[$i] < 0) {
					my $type = $stress_tmp[$i-1]." (Down)";
					$stress{$type}{$tmp[0]} = "Down";
				}
			}
		}
	}
}

open(IN,"<lineage.50.2.1.outgroup.txt") or die();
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
	my %outgroup = ();

	foreach my $i (split(/, /,$tmp[8])) {
		my ($sp,$gene) = get_sp_name($i);
		if ($gene =~ /pm/) {$gene .= ".1"}
		push @{$outgroup{$sp}},$gene;
	}

	foreach my $i (@gene1) {
		my ($sp,$gene) = get_sp_name($i);
		if ($sp eq "Marchantia" or $sp eq "Physcomitrium" or $sp eq "Arabidopsis" or $sp eq "Oryza") {push @{$species1{$sp}},$gene}
	}
	foreach my $i (@gene2) {
		my ($sp,$gene) = get_sp_name($i);
		if ($sp eq "Marchantia" or $sp eq "Physcomitrium" or $sp eq "Arabidopsis" or $sp eq "Oryza") {push @{$species2{$sp}},$gene}
	}

	foreach my $i (keys %species_DEG) {
		if (exists $species1{$i} and exists $species2{$i}) {push @overlap,$i}
	}
	if ($tmp[1] ne 6 or scalar @overlap < 2) {next}

	my %result = ();
	my %gene1 = ();
	my %gene2 = ();
	my %outgroup_gene = ();
	foreach my $stress (@type) {
		my %count1 = ();
		my %count2 = ();
		my %count_outgroup = ();
		foreach my $sp (@species) {
			foreach my $gene (@{$species1{$sp}}) {
				if (exists $stress{$stress}{$gene}) {push @{$count1{$sp}},$gene; push @{$gene1{$gene}}, $stress."(".$stress{$stress}{$gene}.")"}
			}
			foreach my $gene (@{$species2{$sp}}) {
				if (exists $stress{$stress}{$gene}) {push @{$count2{$sp}},$gene; push @{$gene2{$gene}}, $stress."(".$stress{$stress}{$gene}.")"}
			}
		}

		foreach my $sp (@algae) {
			foreach my $gene (@{$outgroup{$sp}}) {
				if (exists $stress{$stress}{$gene}) {push @{$count_outgroup{$sp}},$gene; push @{$outgroup_gene{$gene}}, $stress."(".$stress{$stress}{$gene}.")"}
			}
		}

		if (scalar keys(%count1) eq 1 or scalar keys(%count2) eq 1 or scalar keys(%count_outgroup) eq 1) {next}
			if (scalar keys %count1 >= 2) {push @{$result{"1"}},$stress}
			if (scalar keys %count2 >= 2) {push @{$result{"2"}},$stress}
			if (scalar keys(%count_outgroup) >= 2) {push @{$result{"outgroup"}},$stress}
	}

	if (scalar keys %result > 0) {
		print $tmp[0],"\t";
		if (exists $result{"outgroup"}) {
			print join(", ",@{$result{"outgroup"}}),"\t";
			foreach my $gene (keys %outgroup_gene){print $gene,":",join(", ",@{$outgroup_gene{$gene}}),"; "}
			print "\t",$tmp[8],"\t"; 
		}		
		else {
			print "-\t";
			foreach my $gene (keys %outgroup_gene){print $gene,":",join(", ",@{$outgroup_gene{$gene}}),"; "}
			print "\t",$tmp[8],"\t"; 
		}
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