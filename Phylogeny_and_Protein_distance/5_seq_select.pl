use strict;
use Modern::Perl;
use Array::Utils qw(:all);
use List::MoreUtils qw(:all);

my @order = ("Ulva","Volvox","Chlamydomonas","Chlorokybus","Mesostigma","Klebsormidium","Chara","Coleochaete","Mesotaenium",
	"Spirogloea","Penium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my $dir = "OG";

open(OG,"<low_copy_OG.list") or die();
my @OG = ();
while (<OG>) {
	if (/^(\S+)/) {push @OG,$1}
}

foreach my $OG (@OG) {
	if (! -e "$dir/$OG") {
		system("mkdir $dir/$OG");
	}
	if (! -s "$dir/$OG/$OG.trim.fas") {
		system("cp /data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$OG/$OG.trim.fas $dir/$OG/");
	}
	if (! -s "$dir/$OG/$OG.tree.stat") {
		system("cp /data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$OG/$OG.trim.fas.raxml.support $dir/$OG/");
		system("perl AfterPhylo.pl -average $dir/$OG/$OG.trim.fas.raxml.support > $dir/$OG/$OG.tree.stat");
	}
	open(IN,"<$dir/$OG/$OG.cds.trim.fas") or die();
	my %fasta = ();
	my %fasta_new = ();
	my %gene_name = ();
	my $head = "";
	my %species = ();
	my $length = 0;
	my @redundancy = ();
	while (<IN>) {
		chomp;
		if (/>(\S+)/) {$head = $1;$species{get_sp_name($1)}++;$gene_name{get_sp_name($1)} = $1}
		else {$fasta{$head} .= $_}
	}

	#remove bad OG
	my $bad = 0;
	open(IN,"<$dir/$OG/$OG.tree.stat") or die();
	while (<IN>) {if (/Average score:\s+(\d+\.*\d+)\./) {if ($1 < 50) {$bad++}}}
	foreach my $gene (sort keys %fasta) {$length = length $fasta{$gene}; if ($length < 300) {$bad++;last}}
	if (scalar keys %fasta < 17) {$bad++}
	if ($bad > 0) {system("rm -rf OG/$OG")}

	#remove redundancy
	my @all_gene = sort keys %fasta;
	foreach my $sp (sort keys %species) {
		if ($species{$sp} > 1) {push @redundancy,$sp}
		else {$fasta_new{$sp} = $fasta{$gene_name{$sp}}}
	}
	foreach my $sp (@redundancy) {
		my @gene = grep {$_ =~ /^$sp/} keys %fasta;
		my @other_gene = array_minus(@all_gene,@gene);
		my %identity = ();
		foreach my $gene1 (@gene) {
			foreach my $gene2 (@other_gene) {
				$identity{$gene1} += get_pair_identity($fasta{$gene1},$fasta{$gene2});
			}
		}
		my @identity_order = sort {$identity{$b} <=> $identity{$a}} keys %identity;
		$fasta_new{$sp} = $fasta{$identity_order[0]};
#		say $OG,"\t",$identity_order[0],"\t",$identity{$identity_order[0]};
	}

	#output
	if ($bad eq 0) {
		say $OG;
		open(OUT,">$dir/$OG/$OG.cds.single_copy.fa") or die();
		open(OUTA,">$dir/$OG/$OG.cds.single_copy.all.fa") or die();
		foreach my $sp (@order) {
			if (exists $fasta_new{$sp}) {
				print OUT ">$sp\n",$fasta_new{$sp},"\n";
				print OUTA ">$sp\n",$fasta_new{$sp},"\n";
			}
			else{print OUTA ">$sp\n","-" x $length,"\n";}
		}
	}
}

sub get_sp_name {
	my $gene = shift;
	if ($gene =~ /^(\S+?)\_/) {return $1}
}

sub get_pair_identity {
	my ($gene1,$gene2) = @_;
	my @gene1 = split "",$gene1;
	my @gene2 = split "",$gene2;
	my $length = 0;
	my $count = 0;
	for (my $i = 0; $i < scalar @gene1; $i++) {
		if ($gene1[$i] ne "-" and $gene2[$i] ne "-") {
			$length++;
			if ($gene1[$i] eq $gene2[$i]) {$count++}
		}
	}
	return sprintf("%.2f",$count/$length * 100);
}