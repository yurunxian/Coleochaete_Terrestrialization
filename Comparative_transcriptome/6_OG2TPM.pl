use strict;
use List::MoreUtils qw(uniq);
use Array::Utils qw(:all);

my @species = ("Mesostigma","Coleochaete","Penium","Mesotaenium","Zygnema","Marchantia","Physcomitrium","Arabidopsis");
my %sample = ();
my %TPM = ();
my @order = ();
my %orthogroup = ();

my $OG = "OG0001052";
my $stress = "High_light";

open(IN,"<Orthogroups.trans.txt") or die();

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
				push @{$orthogroup{$tmp[0]}{$order[$i-1]}}, $string;
			}
			else{
				my @tmp2 = split /,\s+/,$tmp[$i];
				foreach my $j (@tmp2) {
					my $string = $j;
					if ($string !~ /pm/) {
						$string =~ s/\.\d$//gi;
					}
					push @{$orthogroup{$tmp[0]}{$order[$i-1]}}, $string;
				}
			}
		}
	}
}

foreach my $sp (@species) {
	open(IN,"</data/yurx/work/Terrestrialization_new/Comparative_transcriptome/Sample/$sp.Sample.txt") or die();
	while (<IN>) {
			if (/(\S+)\s+(\S+)/) {
			push @{$sample{$sp}{$1}},$2;
		}
	}
}

foreach my $sp (@species) {
	open(IN,"</data/yurx/work/Terrestrialization_new/Comparative_transcriptome/TPM/$sp.TPM") or die();
	my @sample = ();
	while (<IN>) {
		my @tmp = split /\t/,$_;
		if (/gene_id/) {
			for (my $i = 1; $i < @tmp; $i++) {
				push @sample,$tmp[$i];
			}
		}
		else {
			for (my $i = 1; $i < @tmp; $i++) {
				$TPM{$tmp[0]}{$sample[$i-1]} = $tmp[$i];
			}
		}
	}
}

print "gene\tTPM\n";
my $number = 0;
foreach my $sp (@species) {
	my @tmp = uniq(@{$orthogroup{$OG}{$sp}});
	foreach my $gene (sort @tmp) {
		if ($gene eq "" or ! exists $sample{$sp}{$stress}) {next}
		$number++;
		foreach my $i (@{$sample{$sp}{"Control"}}) {
			print "$number-",$gene,"-Control\t",$TPM{$gene}{$i},"\n";
		}
		foreach my $i (@{$sample{$sp}{$stress}}) {
			print "$number-",$gene,"-$stress\t",$TPM{$gene}{$i},"\n";
		}
	}
}