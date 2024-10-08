use strict;

my @species = ("Chlamydomonas","Ulva","Volvox","Mesostigma","Chlorokybus","Klebsormidium","Chara","Coleochaete","Spirogloea","Penium","Mesotaenium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Arabidopsis","Oryza");
my @species_DEG = ("Mesostigma","Coleochaete","Penium","Mesotaenium","Zygnema","Marchantia","Physcomitrium","Arabidopsis");
my $gene_family = "AOC";
my @gene_list = ();
my %motif = ();
my %DEG = ();
my %motif_freq = ();
my %motif_cluster = ();

open(TREE,"<$gene_family.txt") or die();

open(CLUSTER,"</data/yurx/work/Terrestrialization_new/MEME/MEME_cluster.txt") or die();
while (<CLUSTER>) {
	chomp;
	my @tmp = split /\t/, $_;
	if ($tmp[1] =~ /,/) {foreach my $i (split /,/,$tmp[1]) {$motif_cluster{$i} = $tmp[0]}}
	else {$motif_cluster{$tmp[1]} = $tmp[0]}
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
		}
		else {push @{$motif{$tmp[0]}},$motif_cluster{$tmp[1]}}
	}
}

while (<TREE>) {
	chomp;
	my @gene = $_ =~ /[^;,(:']+_[^,;(:']+/gi;
	foreach my $gene (@gene) {
		if ($gene !~ /\s+/) {push @gene_list,$gene}
	}
}

foreach my $i (@gene_list) {
	my ($species,$gene) = get_sp_name($i);
	if (exists $motif{$gene}) {
		foreach my $motif (@{$motif{$gene}}) {
			if (! exists $motif_freq{$motif}{$species}) {$motif_freq{$motif}{$species}++}
		}
	}
}

foreach my $motif (sort {scalar %{$motif_freq{$b}} <=> scalar %{$motif_freq{$a}}} keys %motif_freq) {
	print $motif,"\t",scalar %{$motif_freq{$motif}},"\t";
	print sort(keys %{$motif_freq{$motif}}),"\n";
}

sub get_sp_name {
	my $gene = shift;	
	if ($gene =~ /^(\S+?)_(\S+)/) {return $1,$2}
}