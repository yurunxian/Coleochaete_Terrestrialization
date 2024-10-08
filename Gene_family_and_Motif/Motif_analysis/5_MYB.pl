use strict;

my @species = ("Chlamydomonas","Ulva","Volvox","Mesostigma","Chlorokybus","Klebsormidium","Chara","Coleochaete","Spirogloea","Penium","Mesotaenium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Arabidopsis","Oryza");
my @cluster = ("cluster_02_4","cluster_02_5","cluster_02_6","cluster_02_7","cluster_02_8","cluster_02_9","cluster_07_4","cluster_11","cluster_45","cluster_49");
#my @cluster = ("cluster_02","cluster_07_4","cluster_11","cluster_45","cluster_49");
my @species_order = ();
my %MYB = ();
my %result = ();
my %gene_number = ();
my %gene_family = ();

open(IN,"<MYB.txt") or die();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	$tmp[1] =~ s/\..+//gi;
	$MYB{$tmp[1]} = $tmp[0];
}

open(GENE,"<Gene_family.txt");
while (<GENE>) {
	chomp;
	my @tmp = split /\t/,$_;
	if (/Pathway/) {
		for (my $i = 5; $i < @tmp; $i++) {push @species_order,$tmp[$i]}
	}
	else{
		for (my $i = 5; $i < @tmp; $i++) {
			if ($tmp[$i] =~ /, /) {
				my @tmp2 = split /, /,$tmp[$i];
				foreach my $j (@tmp2) {push @{$gene_family{$tmp[3]}{$species_order[$i-5]}},$j}
			}
			elsif ($tmp[$i] =~ /\S+/) {push @{$gene_family{$tmp[3]}{$species_order[$i-5]}},$tmp[$i]}
		}
	}

}

foreach my $sp (@species) {
	open(MEME,"</data/yurx/work/Terrestrialization_new/MEME/motif/$sp.motif") or die();
	my %tmp = ();
	while (<MEME>) {
		chomp;
		my @tmp = split /\t/,$_;
		$gene_number{$sp}++;
		if ($tmp[1] =~ /,/) {
			foreach my $i (split /, /, $tmp[1]) {
				$i =~ s/\..+//gi;
				if (exists $MYB{$i}) {
					if (! exists $tmp{$tmp[0]}{$MYB{$i}}) {$result{$tmp[0]}{$MYB{$i}}++; $tmp{$tmp[0]}{$MYB{$i}}++}
				}
			}
		}
		else {
			$tmp[1] =~ s/\..+//gi;
			if (exists $MYB{$tmp[1]}) {
				if (! exists $tmp{$tmp[0]}{$MYB{$tmp[1]}}) {$result{$tmp[0]}{$MYB{$tmp[1]}}++; $tmp{$tmp[0]}{$MYB{$tmp[1]}}++}
			}
		}
	}
}

print "Species\t",join("\t",@cluster),"\tGene_number\n";
foreach my $sp (@species) {
	print $sp;
	my %species_motif = ();
	my $number = 0;
	foreach my $family (sort keys %gene_family) {
#		print $sp,"\t",$family,"\t",scalar @{$gene_family{$family}{$sp}},"\n";
		if (!exists $gene_family{$family}{$sp}) {next}
		foreach my $gene (sort @{$gene_family{$family}{$sp}}) {
			foreach my $motif (sort keys %{$result{$gene}}) {$species_motif{$motif}++}
			$number++;
		}
	}
	foreach my $i (@cluster) {
		if (exists $species_motif{$i}) {print "\t",$species_motif{$i}}
		else {print "\t0"}
	}
	print "\t",$number,"\n";
}



#print "Species\t",join("\t",@cluster),"\tGene_number\n";
#foreach my $sp (@species) {
#	print $sp;
#	foreach my $i (@cluster) {
#		if (exists $result{$sp}{$i}) {print "\t",$result{$sp}{$i}}
#		else {print "\t0"}
#	}
#	print "\t",$gene_number{$sp},"\n";
#}