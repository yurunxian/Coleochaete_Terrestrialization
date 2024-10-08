use strict;

my @order = ("Ulva","Volvox","Chlamydomonas","Chlorokybus","Mesostigma","Klebsormidium","Chara","Coleochaete","Mesotaenium",
	"Spirogloea","Penium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my %fasta = ();
my $head = "";
my $outdir = "OG";
foreach my $i (reverse glob 'OG/*') {
	if ($i =~ /OG\/(OG\S+)/) {
		my $OG = $1;
		if (! -s "$outdir/$OG/$OG.single_copy.fa.out") {
			system("modeltest-ng -i $outdir/$OG/$OG.single_copy.fa --force -h uigf −f ef -T raxml -p 4 -d aa");
		}
		if (! -s "$outdir/$OG/$OG.single_copy.fa.raxml.support") {
			open(MODEL,"<$outdir/$OG/$OG.single_copy.fa.out") or die();
			my $raxml_model = "";
			while (<MODEL>) {
				chomp;
				if (/raxml-ng --msa.+ --model (\S+)/) {$raxml_model = $1}
			}
			system("~/software/raxml-ng -all --msa $outdir/$OG/$OG.single_copy.fa --model $raxml_model --tree pars{10} --bs-trees 100 --threads 8 --redo --data-type AA");
		}
		if (! -s "$outdir/$OG/$OG.single_copy.fa.contree") {
			open(MODEL,"<$outdir/$OG/$OG.single_copy.fa.out") or die();
			my $iqtree_model = "";
			while (<MODEL>) {
				chomp;
				if (/iqtree -s.+ -m (\S+)/) {$iqtree_model = $1}
			}
			if ($iqtree_model =~ /JTT-DCMUT/) {$iqtree_model = "JTT+G4"}
			if ($iqtree_model =~ /STMTREV/) {$iqtree_model = "JTT+G4"}
			system("iqtree2 -s $outdir/$OG/$OG.single_copy.fa -T 4 -B 1000 --redo -m $iqtree_model");
		}
	}
}

foreach my $sp (@order) {
	print ">$sp\n",$fasta{$sp},"\n";

}