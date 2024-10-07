use strict;
use List::MoreUtils qw(uniq); 

open (IN,"<Orthogroup1.3.tsv") or die();
open (ARA,"</data/yurx/work/Terrestrialization_new/GeneOntology/dataset/Arabidopsis.GO.txt") or die();
open (PHY,"</data/yurx/work/Terrestrialization_new/GeneOntology/dataset/Physcomitrium.GO.txt") or die();
open (MARCH,"</data/yurx/work/Terrestrialization_new/GeneOntology/dataset/Marchantia.GO.txt") or die();
open (CHLA,"</data/yurx/work/Terrestrialization_new/GeneOntology/dataset/Chlamydomonous.GO.txt") or die();
open (GO,"</data/yurx/work/Terrestrialization_new/GeneOntology/dataset/0_GO_dataset.txt") or die();
my %namespace = ();
while (<GO>) {
	chomp;
	my @tmp = split /\t/;
	$namespace{$tmp[0]} = $tmp[2];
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
while (<CHLA>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[1] =~ /(\S+)/) {push @{$GO{$tmp[0]}},$1}
}

while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	my @GO = ();
	my @gene = ();
	if ($tmp[1] =~ /,/) {@gene = split ", ",$tmp[1]} else {push @gene,$tmp[1]}
	foreach my $i (@gene) {if ($i =~ /(\S+)/) {if (exists $GO{$1}) {push @GO,@{$GO{$1}}} }}
	@gene = ();
	if ($tmp[2] =~ /,/) {@gene = split ", ",$tmp[13]} else {push @gene,$tmp[13]}
	foreach my $i (@gene) {if ($i =~ /(\S+)\.\d/) {if (exists $GO{$1}) {push @GO,@{$GO{$1}}} }}
	@gene = ();
	if ($tmp[3] =~ /,/) {@gene = split ", ",$tmp[14]} else {push @gene,$tmp[14]}
	foreach my $i (@gene) {if ($i =~ /(\S+)/) {if (exists $GO{$1}) {push @GO,@{$GO{$1}}} }}
	@gene = ();
	if ($tmp[4] =~ /,/) {@gene = split ", ",$tmp[19]} else {push @gene,$tmp[19]}
	foreach my $i (@gene) {if ($i =~ /(\S+)\.\d/) {if (exists $GO{$1}) {push @GO,@{$GO{$1}}} }}
	if (scalar @GO > 0) {
		@GO = uniq(@GO);
		foreach my $i (sort @GO) {
#			if ($namespace{$i} eq "cellular_component") {
				print $i,"\t",$tmp[0],"\n";
#			}
		}
	}
}