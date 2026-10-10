use strict;

open (IN,"<OG.list") or die();

my @order = ("Ulva","Volvox","Chlamydomonas","Chlorokybus","Mesostigma","Klebsormidium","Chara","Coleochaete","Mesotaenium",
	"Spirogloea","Penium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my %align = ();

while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if (/#/) {next}
#	if ($tmp[1] ne "low-copy") {next}
	my $OG = $tmp[0];
	my $head = "";
	my %fasta = ();
	open (FAS,"<./alignment/$OG/$OG.final.fas");
	my $length = 0;
	while (<FAS>) {
		chomp;
		if (/>(\S+)/) {$head = $1}
		else {$fasta{$head} .= $_}
	}
	foreach my $i (sort keys %fasta) {$length = length $fasta{$i}}
	foreach my $i (@order) {
		if (exists $fasta{$i}) {$align{$i} .= $fasta{$i}}
		else {$align{$i} .= "-" x $length}
	}
}

foreach my $i (@order) {
	print ">$i\n",$align{$i},"\n";
}