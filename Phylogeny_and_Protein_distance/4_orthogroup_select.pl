use strict;

my $dir = "OG";
my %species_gene = ("Ulva"=>"UM","Volvox"=>"Vocar","Chlamydomonas"=>"Cre","Chlorokybus"=>"Chrsp","Mesostigma"=>"Mesvi","Klebsormidium"=>"kfl",
	"Chara"=>"GBG","Coleochaete"=>"Coln","Mesotaenium"=>"ME","Spirogloea"=>"SM","Penium"=>"pm","Zygnema"=>"jgi","Marchantia"=>"Mapoly","Physcomitrium"=>"Pp","Sphagnum"=>"Sphfalx",
	"Anthoceros"=>"AagrOXF","Adiantum"=>"Adc","Cycas"=>"CYCAS","Oryza"=>"LOC_","Arabidopsis"=>"AT");

my %fasta = ();
my $head = "";
foreach my $i (glob '/data/yurx/work/Terrestrialization_new/cds/*') {
	my $sp = "";
	if ($i =~ /cds\/(\S+)\.cds/) {$sp = $1}
	print $sp ,"\n";
	open(IN,"</data/yurx/work/Terrestrialization_new/cds/$sp.cds") or die();
	while (<IN>) {
		chomp;
		if (/>(\S+)/) {
			$head = $1;
			if ($sp eq "Volvox" or $sp eq "Physcomitrium" or $sp eq "Marchantia" or $sp eq "Sphagnum" or $sp eq "Chlamydomonas") {
				$head .= ".p";
			}
			if ($sp eq "Penium") {
				$head .= ".1";
			}
			my $value = $species_gene{$sp};
			if ($head =~ /^$value/) {
				my $new = "$sp\_$value";
				$head =~ s/^$value/$new/;
			}
		}
		else {if (/(\S+)/) {$fasta{$head} .= $1}}
	}
}


open(DUP,"<lineage.50.2.0.txt") or die();
my %dup = ();
while (<DUP>) {
	if (/^(\S+)/) {$dup{$1} = 1}
}

open(IN,"<Orthogroups.GeneCount.tsv") or die();
while (<IN>) {
	chomp;
	if (/Orthogroup/) {next}
	my @tmp = split /\t/,$_;
	my $OG = $tmp[0];
	if (exists $dup{$tmp[0]}) {next}
	my $total = 0;
	my $sp = 0;
	for (my $i = 1; $i < scalar @tmp; $i++) {
		if ($tmp[$i] > 0) {
			$total += $tmp[$i];
			$sp++;
		}
	}
	if ($sp >= 17 and $total/$sp <= 1.5) {
		print $OG,"\t$sp\t$total\n";
		if (-s "/data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$OG/$OG.fas") {
			if (! -e "OG/$OG") {system("mkdir OG/$OG")}
			if (! -e "OG/$OG/$OG.fas") {system("cp /data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$OG/$OG.fas OG/$OG/$OG.fas")}
			open (FAS,"<$dir/$OG/$OG.fas") or die();
			open (OUT,">$dir/$OG/$OG.cds.fas") or die();
			while (<FAS>) {
				chomp;
				if (/>(\S+)/) {
					my $gene = $1;
					if (exists $fasta{$gene}) {
						if (length($fasta{$gene}) % 3 > 0) {
							if ($1 =~ /Cycas/) {
								my $cut = length($fasta{$gene}) % 3;
								print $gene,"\t",$cut,"\n";
								substr($fasta{$gene},-$cut,$cut) = "";
							}
						}
						print OUT ">$gene\n",$fasta{$gene},"\n";
					}
					else {print "$1\tERROR!\n"}
#					print OUT ">$1\n",$fasta{$1},"\n";
				}
			}
			system("perl pal2nal.pl $dir/$OG/$OG.fas $dir/$OG/$OG.cds.fas -output fasta > $dir/$OG/$OG.cds.align.fas");
			system("trimal -in $dir/$OG/$OG.cds.align.fas -fasta -gappyout -out $dir/$OG/$OG.cds.trimal.fas");
			
			open(GB,"<$dir/$OG/$OG.cds.trimal.fas") or die();
			open(GBO,">$dir/$OG/$OG.cds.trim.fas") or die();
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
	}
}
