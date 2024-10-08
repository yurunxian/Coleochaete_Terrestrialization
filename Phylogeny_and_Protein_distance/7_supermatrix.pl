use strict;

my @order = ("Ulva","Volvox","Chlamydomonas","Chlorokybus","Mesostigma","Klebsormidium","Chara","Coleochaete","Mesotaenium",
	"Spirogloea","Penium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my %fasta = ();
my $head = "";
foreach my $i (glob 'OG/*') {
	if ($i =~ /OG\/(OG\S+)/) {
		my $OG = $1;
		open(IN,"<OG/$OG/$OG.cds.single_copy.all.fa");
		while (<IN>) {
			chomp;
			if (/>(\S+)/) {$head = $1}
			else {$fasta{$head} .= $_}
		}
	}
}

foreach my $sp (@order) {
	print ">$sp\n",$fasta{$sp},"\n";
}