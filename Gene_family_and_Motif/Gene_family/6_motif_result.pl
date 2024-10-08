use strict;

my %species = ("Chlamydomonas"=>"algae","Ulva"=>"algae","Volvox"=>"algae","Chlorokybus"=>"algae","Klebsormidium"=>"algae","Chara"=>"algae","Coleochaete"=>"algae",
	"Spirogloea"=>"algae","Penium"=>"algae","Mesotaenium"=>"algae","Zygnema"=>"algae","Marchantia"=>"land","Physcomitrium"=>"land","Sphagnum"=>"land","Anthoceros"=>"land",
	"Adiantum"=>"land","Cycas"=>"land","Arabidopsis"=>"land","Oryza"=>"land");
my @species = ("Chlamydomonas","Ulva","Volvox","Mesostigma","Chlorokybus","Klebsormidium","Chara","Coleochaete","Spirogloea","Penium","Mesotaenium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Arabidopsis","Oryza");
my %motif = ();
my %motif_cluster = ();
my %motif_cluster_group = ();
my %motif_name = ();
my %DEG = ();
my %gene_family = ();
my %TF = ();

open(TF,"</data/yurx/work/Terrestrialization_new/MEME/DAP_seq_target_gene.txt") or die();
while (<TF>) {
	chomp;
	my @tmp = split /\t/,$_;
	$TF{$tmp[0]}{$tmp[1]}++;
}

open(CLUSTER,"</data/yurx/work/Terrestrialization_new/MEME/MEME_cluster.manual_check.txt") or die();
while (<CLUSTER>) {
	chomp;
	my @tmp = split /\t/, $_;
	push @{$motif_cluster_group{$tmp[0]}},$tmp[1];
	$motif_cluster{$tmp[1]} = $tmp[0];
	$motif_name{$tmp[1]} = $tmp[2];
}

open(DEG,"</data/yurx/work/Terrestrialization_new/Comparative_transcriptome/DEG/Arabidopsis.DEG") or die();
while (<DEG>) {
	my @tmp = split /\t/, $_;
	$DEG{$tmp[0]}++;
}

open(MEME,"</data/yurx/work/Terrestrialization_new/MEME/motif/Arabidopsis.motif") or die();
while (<MEME>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[1] =~ /,/) {
		foreach my $i (split /, /, $tmp[1]) {push @{$motif{$tmp[0]}},$i}
	}
	else {push @{$motif{$tmp[0]}},$tmp[1]}
}

open (IN,"<Gene_family.txt") or die();
print "Gene family\tType\tMotif\tEvidence\n";
while (<IN>) {
	chomp;
	if (/Orthogroup/) {next}
	my @tmp = split /\t/,$_;
	my @order = ();
	my %earliest_clade = ();
	my %number_land_clade = ();
	my @land_motif = ();
	my %Arabidopsis = ();
	my $type = $tmp[1];
	my $gene_family = $tmp[0];
	$gene_family =~ s/\//_/gi;
	open(MOTIF,"</data/yurx/work/Terrestrialization_new/Gene_family/motif/$gene_family.cluster.txt") or next;
	while (<MOTIF>) {
		chomp;
		my @tmp2 = split /\t/,$_;
		if (/species/) {for (my $i = 2; $i < @tmp2; $i++) {push @order,$tmp2[$i]}}
		else {
			for (my $i = 2; $i < @tmp2; $i++) {
				if ($tmp2[$i] eq "") {next}
				if (! exists $earliest_clade{$order[$i-2]}) {$earliest_clade{$order[$i-2]} = $species{$tmp2[0]}}
				if ($species{$tmp2[0]} eq "land") {$number_land_clade{$tmp2[0]}++}
				if ($tmp2[0] eq "Arabidopsis") {push @{$Arabidopsis{$order[$i-2]}},$tmp2[1]}
			}
		}
	}

	#only process land plant-specific motifs
	foreach my $i (sort keys %earliest_clade) {if ($earliest_clade{$i} eq "land") {push @land_motif,$i}}
	if (scalar @land_motif eq 0) {next}

	foreach my $motif (sort @land_motif) {
		if (! exists $Arabidopsis{$motif}) {next}
		my %DAPseq = ();
		foreach my $gene (@{$Arabidopsis{$motif}}) {
			my @motif_tmp = ();
#			my %cluster_tmp = ();
#			foreach my $i (@{$motif{$gene}}) {foreach my $j (@{$motif_cluster_group{$motif_cluster{$i}}}) {$cluster_tmp{$j}++}}
#			foreach my $i (sort keys %cluster_tmp) {
			#get evidence from DAP-seq data
			foreach my $i (@{$motif{$gene}}) {
				if ($motif_cluster{$i} eq $motif and exists $TF{$motif_name{$i}}) {
					push @motif_tmp,$motif_name{$i};
					my $gene_tmp = $gene;
					$gene_tmp =~ s/\.\d+//gi;
					if (exists $TF{$motif_name{$i}}{$gene_tmp} and exists $DEG{$gene_tmp}) {push @{$DAPseq{$motif_name{$i}}},$gene_tmp}
				}
			}
#			print $gene_family,"\t",$motif,"\t",$gene,"\t",join(",",@motif_tmp),"\n";
		}

		if (scalar %DAPseq eq 0) {print $gene_family,"\t",$type,"\t",$motif,"\t\n";}
		else {
			print $gene_family,"\t",$type,"\t",$motif,"\t";
			foreach my $i (sort keys %DAPseq) {print $i,": ",join(",",@{$DAPseq{$i}}),"; "}
			print "\n";
		}
	}
}