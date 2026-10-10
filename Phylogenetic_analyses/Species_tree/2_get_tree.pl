use strict;

my @order = ("Ulva","Volvox","Chlamydomonas","Chlorokybus","Mesostigma","Klebsormidium","Chara","Coleochaete","Mesotaenium",
	"Spirogloea","Penium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my %rank = ("Ulva"=>"0","Volvox"=>"0","Chlamydomonas"=>"0","Chlorokybus"=>"1","Mesostigma"=>"1","Klebsormidium"=>"2",
	"Chara"=>"3","Coleochaete"=>"4","Mesotaenium"=>"5","Spirogloea"=>"5","Penium"=>"5","Zygnema"=>"5","Marchantia"=>"6","Physcomitrium"=>"6","Sphagnum"=>"6",
	"Anthoceros"=>"6","Adiantum"=>"7","Cycas"=>"7","Oryza"=>"7","Arabidopsis"=>"7");

open (IN,"<OG.list");
my @in = <IN>;

my ($start,$end) = ($ARGV[0],$ARGV[1]);

for (my $i = $start; $i < $end; $i++) {
	if ($in[$i] =~ /#/) {next}
	elsif ($in[$i] =~ /^(\S+)/) {
		my $OG = $1;
		my %fasta = ();
		my %species = ();
		my ($sp,$gene) = ("","");
		my $head = "";
		if (! -e "./alignment/$OG") {system("mkdir ./alignment/$OG")}
		open (FAS,"</data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$OG/$OG.trim.fas") or die();
		while (<FAS>) {
			chomp;
			if (/>(\S+?)_(\S+)/) {($sp,$gene) = ($1,$2)}
			else {$fasta{$sp}{$gene} .= $_}
		}

		if (! -s "./alignment/$OG/$OG.gene") {
			open (LIST,">./alignment/$OG/$OG.gene");
			foreach my $sp (@order) {
				if (! exists $fasta{$sp}) {next}
				push @{$species{$rank{$sp}}},$sp;
				my %gap = ();
				foreach my $i (sort keys %{$fasta{$sp}}) {
					my $string = $fasta{$sp}{$i};
					my @gap = $string =~ /-/gi;
					$gap{$i} = scalar @gap;
				}
				my @final = sort {$gap{$a} <=> $gap{$b}} keys %gap;
				print LIST "$sp\_",$final[0],"\n";
			}
		}

		if (! -s "./alignment/$OG/$OG.final.fas") {
			open (OUT,">./alignment/$OG/$OG.final.fas");
			system("seqtk subseq /data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$OG/$OG.fas ./alignment/$OG/$OG.gene > ./alignment/$OG/$OG.fas");
			system("trimal -in ./alignment/$OG/$OG.fas -fasta -gt 0.3 > ./alignment/$OG/$OG.trim.fas");
			open (TRIM,"<./alignment/$OG/$OG.trim.fas");
			while (<TRIM>) {
				if (/>(\S+?)_/) {print OUT ">$1\n"}
				else {print OUT $_}
			}
			system("rm ./alignment/$OG/$OG.trim.fas");
		}

		if (! -s "./alignment/$OG/$OG.final.fas.out") {
			system("modeltest-ng -i ./alignment/$OG/$OG.final.fas --force -h uigf −f ef -T raxml -p 4 -d aa");
		}

		#construct the phylogeny tree with RAxML-NG
		if (! -s "./alignment/$OG/$OG.final.fas.raxml.support") {
			open(MODEL,"<./alignment/$OG/$OG.final.fas.out") or die();
			my $raxml_model = "";
			while (<MODEL>) {
				chomp;
				if (/raxml-ng --msa.+ --model (\S+)/) {$raxml_model = $1}
			}
			my @rank = sort keys %species;
			system("~/software/raxml-ng -all --msa ./alignment/$OG/$OG.final.fas --model $raxml_model --tree pars{10} --bs-trees 100 --threads 12 --redo --data-type AA");
			system("cp ./alignment/$OG/$OG.final.fas.raxml.support ./alignment/$OG/$OG.final.tree");
			system("rm ./alignment/$OG/*raxml*");
			system("rm ./alignment/$OG/$OG.final.fas.log");
			system("rm ./alignment/$OG/$OG.final.fas.ckp");
			system("rm ./alignment/$OG/$OG.final.fas.tree");
		}
	}
}