use strict;

my %species = ("Chlamydomonas"=>"algae","Ulva"=>"algae","Volvox"=>"algae","Chlorokybus"=>"algae","Klebsormidium"=>"algae","Chara"=>"algae","Coleochaete"=>"algae",
	"Spirogloea"=>"algae","Penium"=>"algae","Mesotaenium"=>"algae","Zygnema"=>"algae","Marchantia"=>"land","Physcomitrium"=>"land","Sphagnum"=>"land","Anthoceros"=>"land",
	"Adiantum"=>"land","Cycas"=>"land","Arabidopsis"=>"land","Oryza"=>"land");
my @species = ("Chlamydomonas","Ulva","Volvox","Mesostigma","Chlorokybus","Klebsormidium","Chara","Coleochaete","Spirogloea","Penium","Mesotaenium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Arabidopsis","Oryza");
my @species_DEG = ("Marchantia","Physcomitrium","Arabidopsis");
my %DEG = ();
my %motif = ();
my %motif_freq = ();
my %motif_final = ();
my %motif_cluster = ();

system("rm /data/yurx/work/Terrestrialization_new/Gene_family/motif/*.cluster.");

open(CLUSTER,"</data/yurx/work/Terrestrialization_new/MEME/MEME_cluster.manual_check.txt") or die();
while (<CLUSTER>) {
	chomp;
	my @tmp = split /\t/, $_;
	$motif_cluster{$tmp[1]} = $tmp[0];
}

foreach my $sp (@species_DEG) {
	open(DEG,"</data/yurx/work/Terrestrialization_new/Comparative_transcriptome/DEG/$sp.DEG") or die();
	while (<DEG>) {
		my @tmp = split /\t/, $_;
		$DEG{$tmp[0]}++;
	}
}

foreach my $sp (@species) {
	open(MEME,"</data/yurx/work/Terrestrialization_new/MEME/motif/$sp.motif") or die();
	while (<MEME>) {
		chomp;
		my @tmp = split /\t/,$_;
		if ($tmp[1] =~ /,/) {
			foreach my $i (split /, /, $tmp[1]) {push @{$motif{$tmp[0]}},$motif_cluster{$i}}
#			foreach my $i (split /, /, $tmp[1]) {push @{$motif{$tmp[0]}},$i}
		}
		else {push @{$motif{$tmp[0]}},$motif_cluster{$tmp[1]}}
#		else {push @{$motif{$tmp[0]}},$tmp[1]}
	}
}

open (IN,"<Gene_family.txt") or die();
while (<IN>) {
	chomp;
	if (/Orthogroup/) {next}
	else{
		my @gene_family = ();
		my @tmp = split /\t/,$_;
		my @order = ();
		my @gene_motif_filter = ();
		my %gene_DEG = ();
		my %gene_motif = ();
		my $gene_family = $tmp[0];
		my %gene_sp = ();
		$gene_family =~ s/\//_/gi;
		open(FAS,"</data/yurx/work/Terrestrialization_new/Gene_family/Gene_tree/$gene_family/$gene_family.align.trim.fa") or die("$gene_family\n");
		while (<FAS>) {
			if (/>(\S+?)_(\S+)/) {
				my ($sp,$gene) = ($1,$2);
				my $gene_tmp = $gene;
				push @order, $gene;				
				if ($sp eq "Marchantia" or $sp eq "Arabidopsis" or $sp eq "Coleochaete"or $sp eq "Zygnema") {$gene_tmp =~ s/\.\d//gi;}
				if ($sp eq "Mesostigma") {$gene_tmp =~ s/1_1_/1_1./gi}
				if (exists $DEG{$gene_tmp}) {$gene_DEG{$sp}{$gene}++}
				if (exists $motif{$gene}) {foreach my $i (@{$motif{$gene}}) {$gene_motif{$i}{$gene}++}}
				$gene_sp{$gene} = $sp;
			}
		}

		if (scalar keys %gene_DEG eq 0) {next}

		foreach my $i (sort keys %gene_motif) {
			my %dedup = ();
			my $land_DEG = 0;
			my $algae = 0;
			my $land = 0;
			foreach my $sp (sort keys %gene_DEG) {
				foreach my $j (sort keys %{$gene_DEG{$sp}}) {
					if (exists $gene_motif{$i}{$j}) {
						if ($species{$sp} eq "land"){$land_DEG++}
						last;
					}
				}
			}
			foreach my $j (sort keys %{$gene_motif{$i}}) {
				if ($species{$gene_sp{$j}} eq "algae") {$algae++}
				if (! exists $dedup{$gene_sp{$j}} and $species{$gene_sp{$j}} eq "land") {$land++;$dedup{$gene_sp{$j}}++}
#				print $gene_sp{$j},"\t",$species{$gene_sp{$j}},"\n";
			}
#			print $gene_family,"\t",$algae,"\t",$land,"\n";
			if ($land >= 4 and $land_DEG >=2) {
				push @gene_motif_filter,$i;
				$motif_final{$i}++;
				$motif_freq{$gene_family}{$i} = $land;
			}
		}

		if (scalar @gene_motif_filter > 0) {
#			print $gene_family,"\t",join(", ",sort keys %gene_DEG),"\n";
		}
		else {next}

		open(OUT,">/data/yurx/work/Terrestrialization_new/Gene_family/motif/$gene_family.cluster.txt") or die();
		print OUT "species\tgene\t",join("\t",@gene_motif_filter),"\n";
		foreach my $gene (@order) {
			print OUT $gene_sp{$gene},"\t",$gene,"\t";
			foreach my $i (@gene_motif_filter) {
				if (exists $gene_motif{$i}{$gene}) {print OUT "√\t"}
				else {print OUT "\t"}
			}
			print OUT "\n";
		}
	}
}

print "Gene family";
foreach my $j (sort keys %motif_final){print "\t",$j}
print "\n";

foreach my $i (sort keys %motif_freq) {
	print $i;
	foreach my $j (sort keys %motif_final){
		if (! exists $motif_freq{$i}{$j}) {$motif_freq{$i}{$j} = 0}
		print "\t",$motif_freq{$i}{$j};
	}
	print "\n";
}
