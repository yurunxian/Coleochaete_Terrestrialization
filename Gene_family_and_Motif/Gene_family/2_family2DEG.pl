use strict;

open(IN,"<Gene_family.txt") or die();

my %gene_family = ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if (/Orthogroup/) {next}
	else {
		my $gene_family = $tmp[0];
		$gene_family =~ s/\//_/gi;
		open(FAS,"</data/yurx/work/Terrestrialization_new/Gene_family/Gene_tree/$gene_family/$gene_family.align.trim.fa") or die();
		while (<FAS>) {
			if (/>(\S+)/) {
				my $head = $1;
				if ($head =~ /^(\S+?)_(\S+)/) {
					my ($sp,$gene) = ($1,$2);
					if ($sp eq "Marchantia" or $sp eq "Arabidopsis" or $sp eq "Coleochaete"or $sp eq "Zygnema") {$gene =~ s/\.\d//gi;}
					if ($sp eq "Mesostigma") {$gene =~ s/1_1_/1_1./gi}
					push @{$gene_family{$gene_family}{$sp}},$gene;
				}
			}
		}
	}
}

my @species = ("Mesostigma","Coleochaete","Penium","Mesotaenium","Zygnema","Marchantia","Physcomitrium","Arabidopsis");
my %species = ("Mesostigma"=>"algae","Coleochaete"=>"algae","Penium"=>"algae","Mesotaenium"=>"algae","Zygnema"=>"algae",
	"Marchantia"=>"land","Physcomitrium"=>"land","Arabidopsis"=>"land");
my %stress = ();
my %DEG2OG = ();
foreach my $sp (@species) {
	open(DEG,"</data/yurx/work/Terrestrialization_new/Comparative_transcriptome/DEG/$sp.DEG") or die();
	my @stress = ();
	while (<DEG>) {
		chomp;
		my @tmp = split /\t/, $_;
		if (/gene_id/) {
			for (my $i = 1; $i < @tmp; $i++) {push @stress,$tmp[$i]}
		}
		else {
			for (my $i = 1; $i < @tmp; $i++) {
				if ($tmp[$i] !~ /-/) {
					push @{$stress{$tmp[0]}{$tmp[$i]}}, $stress[$i-1];
#					print $tmp[0],"\t",$tmp[$i],"\t", $stress[$i-1],"\n";
				}
			}
		}
	}
}


print "\t",join("\t\t",@species),"\n";
print "Gene family\t","Up\tDown\t"x(scalar @species),"\n";

foreach my $i (sort keys %gene_family) {
	my %present = ();
	my %DEG = ();
	my $type = "Type V";
	print $i,"\t";
	foreach my $sp (@species) {
		if (! exists $gene_family{$i}{$sp}) {print "\t\t"; next}
		else {
			$present{$species{$sp}}++;
			my %up = ();
			my %down = ();
			foreach my $gene (sort @{$gene_family{$i}{$sp}}) {
				if (exists $stress{$gene}{"Up"}) {foreach my $stress (sort @{$stress{$gene}{"Up"}}) {$up{$stress}++}}
				if (exists $stress{$gene}{"Down"}) {foreach my $stress (sort @{$stress{$gene}{"Down"}}) {$down{$stress}++}}
			}
			if (scalar %up > 0 or scalar %down > 0) {$DEG{$species{$sp}}++}
			if (scalar %up eq 0) {$up{"-"}++}
			if (scalar %down eq 0) {$down{"-"}++}
			print join(", ",sort keys %up),"\t";
			print join(", ",sort keys %down),"\t";
		}
	}
	if (! exists $present{"algae"}) {$present{"algae"} = 0}
	if (! exists $DEG{"algae"}) {$DEG{"algae"} = 0}
	if ($present{"algae"} eq 0 and $DEG{"land"} >= 2) {$type = "Type I"}
	if ($present{"algae"} > 0 and $DEG{"algae"} eq 0 and $DEG{"land"} >= 2) {$type = "Type II"}
	if ($present{"algae"} > 0 and $DEG{"algae"} eq 1 and $DEG{"land"} >= 2) {$type = "Type III"}
	if ($present{"algae"} > 0 and $DEG{"algae"} >= 2 and $DEG{"land"} >= 2) {$type = "Type IV"}
	print "\t$type\n";
}