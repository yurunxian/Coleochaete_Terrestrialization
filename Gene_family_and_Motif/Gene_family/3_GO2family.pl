use strict;
use List::MoreUtils qw(uniq);
use Array::Utils qw(:all);

open(IN,"<Stress_family.txt") or die();
open (ARA,"</data/yurx/work/Terrestrialization/GOenrichment/GO_database/Arabidopsis.GO.txt") or die();
open (PHY,"</data/yurx/work/Terrestrialization/GOenrichment/GO_database/Physcomitrium.GO.txt") or die();
open (MARCH,"</data/yurx/work/Terrestrialization/GOenrichment/GO_database/Marchantia.GO.txt") or die();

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

my %GO = ();
while (<ARA>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[1] =~ /(\S+)/) {push @{$GO{$tmp[0]}},$1}
}
while (<PHY>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[1] =~ /(\S+)/) {push @{$GO{$tmp[0]}},$1}
}
while (<MARCH>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[1] =~ /(\S+)/) {push @{$GO{$tmp[0]}},$1}
}

my %gene_family_GO = ();
foreach my $i (sort keys %gene_family) {
	my %all = ();
	foreach my $gene (@{$gene_family{$i}{"Arabidopsis"}}) {
		if (exists $GO{$gene}) {
			foreach my $GO (@{$GO{$gene}}) {$all{$GO}++}
		}
	}
	foreach my $gene (@{$gene_family{$i}{"Marchantia"}}) {
		if (exists $GO{$gene}) {
			foreach my $GO (@{$GO{$gene}}) {$all{$GO}++}
		}
	}
	foreach my $gene (@{$gene_family{$i}{"Physcomitrium"}}) {
		if (exists $GO{$gene}) {
			foreach my $GO (@{$GO{$gene}}) {$all{$GO}++}
		}
	}
	foreach my $GO (sort keys %all) {push @{$gene_family_GO{$i}}, $GO}
}

my @group = sort keys %gene_family;

for (my $i = 0; $i < @group; $i++) {
	print $group[$i];
	for (my $j = 0; $j < @group; $j++) {
		my @intersect = intersect(@{$gene_family_GO{$group[$i]}}, @{$gene_family_GO{$group[$j]}});
		my @union = (@{$gene_family_GO{$group[$i]}},@{$gene_family_GO{$group[$j]}});
		@union = uniq(@union);
		if (scalar @union eq 0) {print "\t0"; next}
		if ($i eq $j) {print "\t0"}
#		elsif (scalar(@intersect)/scalar(@union) > 0.5) {print "\t0.5"}
		else {print "\t",scalar(@intersect)}
#		else {print "\t",scalar(@intersect)/scalar(@union)}
	}
	print "\n";
}