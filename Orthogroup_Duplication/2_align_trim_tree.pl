use strict;
#use Modern::Perl;

my %species_gene = ("Ulva"=>"UM","Volvox"=>"Vocar","Chlamydomonas"=>"Cre","Chlorokybus"=>"Chrsp","Mesostigma"=>"Mesvi","Klebsormidium"=>"kfl",
	"Chara"=>"g","Coleochaete"=>"Coln","Mesotaenium"=>"ME","Spirogloea"=>"SM","Penium"=>"pm","Zygnema"=>"Zci","Marchantia"=>"Mp","Physcomitrium"=>"Pp","Sphagnum"=>"Sphfalx",
	"Anthoceros"=>"AagrOXF","Adiantum"=>"Adc","Cycas"=>"CYCAS","Oryza"=>"LOC_","Arabidopsis"=>"AT");
my @species_rv = ("Ulva","Volvox","Chlamydomonas","Chlorokybus","Mesostigma","Klebsormidium","Chara","Coleochaete","Mesotaenium","Spirogloea","Penium","Zygnema",
	"Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my $orthogroup = $ARGV[0];
if ($orthogroup eq "") {die()}

my $outdir = "/data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3";
my $orthofinder_dir = "/data/yurx/work/Terrestrialization_new/Orthofinder/all_I1.3/Orthogroup_Sequences";

#prepare the sequences
if (! -e "$outdir/$orthogroup/") {
   system("mkdir $outdir/$orthogroup/");
   system("cp $orthofinder_dir/$orthogroup.fa $outdir/$orthogroup/$orthogroup.fa");
   system("cd-hit -i $outdir/$orthogroup/$orthogroup.fa -c 0.99 -o $outdir/$orthogroup/$orthogroup.nr.fa");
}

#align the sequences
if (! -s "$outdir/$orthogroup/$orthogroup.fas") {
	open(IN,"<$outdir/$orthogroup/$orthogroup.nr.fa");
	open(OUT,">$outdir/$orthogroup/$orthogroup.nr.rename.fa");
	my %fasta;
	my $head;
	while (<IN>) {
		chomp;
		if (/>(\S+)/) {
			$head = $1;
			foreach my $key (keys %species_gene){
				my $value = $species_gene{$key};
				if ($head =~ /^$value/) {
					my $new = "$key\_$value";
					$head =~ s/^$value/$new/;
					last;
				}
			}
		}
		else{my $string = $_; $string =~ s/U/N/gi; $fasta{$head} .= $string}
	}
	my @fasta_head = ();
	foreach my $species (@species_rv) {
		foreach my $key (grep {$_ =~ /$species/} keys %fasta) {
			push @fasta_head,$key;
			print OUT ">",$key,"\n",$fasta{$key},"\n";
		}
	}
	system("mafft --thread 8 --maxiterate 1000 --localpair $outdir/$orthogroup/$orthogroup.nr.rename.fa > $outdir/$orthogroup/$orthogroup.fas");
}

#trim the alignment 
if (! -s "$outdir/$orthogroup/$orthogroup.trim.fas") {
	system("trimal -in $outdir/$orthogroup/$orthogroup.fas -fasta -gappyout -out $outdir/$orthogroup/$orthogroup.trimal.fas");
	open(GB,"<$outdir/$orthogroup/$orthogroup.trimal.fas") or die();
	open(GBO,">$outdir/$orthogroup/$orthogroup.trim.fas") or die();
	my %fasta_trimal;
	my $head = "";
	while (<GB>) {
		chomp;
		if (/>(\S+)/) {$head = $1} else {$fasta_trimal{$head} .= $_}
	}
	foreach my $key (sort {$a cmp $b} keys %fasta_trimal){
		my $length = length($fasta_trimal{$key});
		my $gap = 0;
		if (my @tmp = $fasta_trimal{$key} =~ /-/gi) {$gap = scalar(@tmp)}
		if ($gap/$length <= 0.5) {print GBO ">",$key,"\n",$fasta_trimal{$key},"\n"}
	}
}

#find the best model
if (! -s "$outdir/$orthogroup/$orthogroup.trim.fas.out") {
	system("modeltest-ng -i $outdir/$orthogroup/$orthogroup.trim.fas --force -h uigf −f ef -T raxml -p 4 -d aa");
}

#construct the phylogeny tree with RAxML-NG
if (! -s "$outdir/$orthogroup/$orthogroup.trim.fas.raxml.support") {
	open(MODEL,"<$outdir/$orthogroup/$orthogroup.trim.fas.out") or die();
	my $raxml_model = "";
	while (<MODEL>) {
		chomp;
		if (/raxml-ng --msa.+ --model (\S+)/) {$raxml_model = $1}
	}
	system("~/software/raxml-ng -all --msa $outdir/$orthogroup/$orthogroup.trim.fas --model $raxml_model --tree pars{10} --bs-trees 100 --threads 8 --redo --data-type AA");
}

#construct the phylogeny tree with IQtree2
if (! -s "$outdir/$orthogroup/$orthogroup.trim.fas.contree") {
	open(MODEL,"<$outdir/$orthogroup/$orthogroup.trim.fas.out") or die();
	my $iqtree_model = "";
	while (<MODEL>) {
		chomp;
		if (/iqtree -s.+ -m (\S+)/) {$iqtree_model = $1}
	}
	if ($iqtree_model =~ /JTT-DCMUT/) {$iqtree_model = "JTT+G4"}
	if ($iqtree_model =~ /STMTREV/) {$iqtree_model = "JTT+G4"}
#	system("iqtree2 -s $outdir/$orthogroup/$orthogroup.trim.fas -T 4 -B 1000 --redo -m $iqtree_model");
}