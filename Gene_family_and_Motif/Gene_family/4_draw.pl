use strict;

open(IN,"<family_order.txt") or die();
open(DEG,"<family2DEG.txt") or die();
open(TYPE,"<Gene_type.txt") or die();

my @species = ("Chlamydomonas","Ulva","Volvox","Mesostigma","Chlorokybus","Klebsormidium","Chara","Coleochaete","Spirogloea","Penium","Mesotaenium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Arabidopsis","Oryza");
my @species_DEG = ("Mesostigma","Coleochaete","Penium","Mesotaenium","Zygnema","Marchantia","Physcomitrium","Arabidopsis");
my %gene_family = ();
my %DEG = ();
my %type = ();
my %function = ();
my @order = ();

while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if (/Orthogroup/) {next}
	else {
		my $gene_family = $tmp[0];
		$gene_family =~ s/\//_/gi;
		push @order, $gene_family;
		open(FAS,"</data/yurx/work/Terrestrialization_new/Gene_family/Gene_tree/$gene_family/$gene_family.align.trim.fa") or die();
		while (<FAS>) {
			if (/>(\S+?)_/) {$gene_family{$gene_family}{$1}++}
		}
	}
}

while (<TYPE>) {
	chomp;
	my @tmp = split /\t/,$_;
	$type{$tmp[3]} = $tmp[-1];
	$function{$tmp[3]} = $tmp[0];
}

while (<DEG>) {
	my $number = 0;
	chomp;
	if (/Mesostigma/ or /Gene family/) {next}
	my @tmp = split /\t/,$_;
	my $gene_family = $tmp[0];
	$gene_family =~ s/\//_/gi;
	for (my $i = 1; $i < @tmp-2; $i+=2){
#		print $species_DEG[$number],"\t",$tmp[$i],"\t",$tmp[$i+1],"\n";
		if ($tmp[$i] ne "-" or $tmp[$i+1] ne "-") {$DEG{$gene_family}{$species_DEG[$number]} = "red"}
		$number++;
	}
}

print "gene_family\tspecies\tnumber\tDEG\n";
foreach my $gene_family (@order) {
	foreach my $sp (@species) {
		if (! exists $gene_family{$gene_family}{$sp}) {next; $gene_family{$gene_family}{$sp} = 0}
		if (! exists $DEG{$gene_family}{$sp}) {$DEG{$gene_family}{$sp} = "black"}
		if ($gene_family{$gene_family}{$sp} > 10) {$gene_family{$gene_family}{$sp} = 10}
		print $gene_family,"\t",$sp,"\t",$gene_family{$gene_family}{$sp},"\t",$DEG{$gene_family}{$sp},"\n";
	}
	print $gene_family,"\t",$type{$gene_family},"\t1\tgreen\n";
	if ($function{$gene_family} =~ /\//) {
		my @tmp = split /\//,$function{$gene_family};
		foreach my $i (@tmp) {
			print $gene_family,"\t",$i,"\t1\tblue\n";
		}
	}
	else {print $gene_family,"\t",$function{$gene_family},"\t1\tblue\n";}
}