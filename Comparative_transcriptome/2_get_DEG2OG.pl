use strict;
use List::MoreUtils qw(uniq);
use Array::Utils qw(:all);

open(IN,"<Orthogroups.trans.txt") or die();
my @order = ();
my %orthogroup = ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if (/Orthogroup/) {
		for (my $i = 1; $i < @tmp; $i++) {
			push @order,$tmp[$i];
		}
	}
	else {
		for (my $i = 1; $i < @tmp; $i++) {
			if ($tmp[$i] !~ /,/) {
				my $string = $tmp[$i];
				if ($string !~ /pm/) {
					$string =~ s/\.\d$//gi;
				}
				$orthogroup{$string} = $tmp[0];
			}
			else{
				my @tmp2 = split /, /,$tmp[$i];
				foreach my $j (@tmp2) {
					my $string = $j;
				if ($string !~ /pm/) {
					$string =~ s/\.\d$//gi;
				}
					$orthogroup{$string} = $tmp[0];
				}
			}
		}
	}
}

my @species = ("Mesostigma","Coleochaete","Penium","Mesotaenium","Zygnema","Marchantia","Physcomitrium","Arabidopsis");
my %DEG2OG = ();
foreach my $sp (@species) {
	open(IN,"</data/yurx/work/Terrestrialization_new/Comparative_transcriptome/DEG/$sp.DEG") or die();
	my @stress = ();
	my %stress = ();
	while (<IN>) {
		chomp;
		my @tmp = split /\t/, $_;
		if (/gene_id/) {
			for (my $i = 1; $i < @tmp; $i++) {
				push @stress,$tmp[$i];
			}
		}
		else {
			for (my $i = 1; $i < @tmp; $i++) {
				if ($tmp[$i] =~ /Up/) {
					$stress{$stress[$i-1]}{$tmp[0]}++;
				}
			}
		}
	}
	foreach my $i (@stress) {
		my $string = $sp."-".$i;
		$string =~ s/[\r\n]//gi;
		@{$DEG2OG{$string}} = ();
		foreach my $gene (sort keys %{$stress{$i}}){
			if (exists $orthogroup{$gene}) {
				push @{$DEG2OG{$string}},$orthogroup{$gene};
			}
		}
	}
}

foreach my $i (sort keys %DEG2OG) {
	@{$DEG2OG{$i}} = uniq(@{$DEG2OG{$i}});
	print $i,"\t",join("\t",sort @{$DEG2OG{$i}}),"\n";
}
