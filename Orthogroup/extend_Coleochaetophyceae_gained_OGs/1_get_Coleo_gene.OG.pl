use strict;

open(IN,"<Zygn_LandPlant.list") or die();
open(OG,"</data/yurx/work/Terrestrialization_new/Orthofinder/all_I1.3/Orthogroups/Orthogroups.Coleochaete.tsv") or die();
open(BLASTP,"<Coleochaete.Zygn_LandPlant.diamond") or die();
open(HMM,"<Coleochaete.hmmsearch") or die();
open(FILTER,"<conserved.OG.tsv") or die();

my @Cscutata = ("ACOI-737", "ACOI-2467", "Helsinki", "SAG-26.98", "UTEX-2790", "ACOI-2635", "SAG-32.97", "ACOI-2636", "ACOI-2634", "SAG-3.91", "UTEX-1291", "UTEX-2785", "Coleochaete", "NIES-3719", "UTEX-610", "UTEX-2784", "LB422", "UTEX-2567", "SAG-N2022.005", "SAG-50.90", "ACOI-45", "ACOI-1602", "NIES-4262", "ACOI-1849", "SAG-N2022.004", "SAG-3.90", "SAG-110.80");
my @Z_LP = ("Spirogloea","Penium","Mesotaenium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my %list = ();
my @species = ();
my %species = ();
my %filter = ();
my %gene = ();
my %OG = ();
my %blastp = ();
my %hmm = ();
my %all = ();

while (<IN>) {if (/(\S+)/) {$list{$1}++}}

while (<OG>) {
	chomp;
	my @tmp = split /\t/,$_;
	if (/Orthogroup/) {@species = @tmp}
	else {
		if (exists $list{$tmp[0]}) {
			for (my $i = 1; $i < @tmp; $i++) {
				if ($tmp[$i] ne "") {
					foreach my $gene (split /, /,$tmp[$i]) {$OG{$gene} = $tmp[0]; $species{$gene} = $species[$i]}
					$gene{$tmp[0]}{$species[$i]} = $tmp[$i];
				}
			}
		}
	}
}

while (<FILTER>) {
	chomp;
	my @tmp = split /\t/,$_;
	for (my $i = 1; $i < @tmp; $i++) {
		foreach my $gene (split /, /,$tmp[$i]) {$filter{$gene}++}
	}
}

while (<BLASTP>) {
	chomp;
	my @tmp = split /\t/,$_;
	if (! exists $blastp{$tmp[0]}) {$blastp{$tmp[0]} = $OG{$tmp[1]}}
}

while (<HMM>) {
	chomp;
	my @tmp = split /\s+/,$_;
	$tmp[3] =~ s/\.trim//g;
	$hmm{$tmp[0]}{$tmp[3]}=1;
}

foreach my $gene (sort keys %blastp) {
	if (exists $hmm{$gene}{$blastp{$gene}} and ! exists $filter{$gene}) {
		push @{$all{$blastp{$gene}}}, $gene;
	}
}

foreach my $OG (sort keys %list) {
	if (exists $all{$OG}) {
		my %tmp = ();
		print $OG;
		foreach my $gene (@{$all{$OG}}) {my $sp = get_sp($gene); push @{$tmp{$sp}},$gene}
		foreach my $sp (@Cscutata) {
			if (exists $tmp{$sp}) {print "\t",join(", ",@{$tmp{$sp}})}
			else {print "\t"}
		}
		foreach my $sp (@Z_LP) {print "\t",$gene{$OG}{$sp}}
		print "\n";
	}
}

sub get_sp {
	my $tmp = shift;
	if ($tmp =~ /^(\S+?)_/) {return $1}
	elsif ($tmp =~ /Coln/) {return "Coleochaete"}
}