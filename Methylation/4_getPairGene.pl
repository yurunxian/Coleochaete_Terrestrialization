use strict;
use warnings;

#my $species = $ARGV[0];
open(IN,"<$ARGV[0]") or die();
#open(OUT,">./pair/$species.gene_pair") or die();

my $head = "";
my %gene_order = ();
my %orientation = ();
my %gene_coordinate = ();
my %gene_coordinate_tmp = ();
my %pair_gene_orientation = ();
my %pair_gene_distance = ();
my %pair_gene = ();
my ($parallel,$divergent,$convergent) = (0,0,0);
my $pair_number = 0;

while (<IN>) {
	if (/#/) {next}
	my @tmp = split /\s+/,$_;
	if (scalar @tmp <5) {next}
	if ($tmp[2] eq "gene") {
		if ($tmp[8] =~ /ID=(\S+?);/) {
			$head = $1;
			push @{$gene_order{$tmp[0]}},$head;
			$orientation{$head} = $tmp[6];
		}
	}
	elsif ($tmp[2] eq "CDS") {
		push @{$gene_coordinate_tmp{$head}}, $tmp[3];
		push @{$gene_coordinate_tmp{$head}}, $tmp[4];
	}
}

foreach my $gene (sort keys %gene_coordinate_tmp) {
	my @tmp = sort {$a <=> $b} @{$gene_coordinate_tmp{$gene}};
	$gene_coordinate{$gene} = $tmp[0]."-".$tmp[-1];
}

foreach my $chr (sort keys %gene_order) {
	my %gene = ();
	foreach my $j (@{$gene_order{$chr}}) {
		if (exists $gene_coordinate{$j}) {if ($gene_coordinate{$j} =~ /(\S+)-/) {$gene{$j} = $1}}
	}
	my @gene = sort {$gene{$a} <=> $gene{$b}} keys %gene;
	for (my $j = 0; $j < @gene; $j+=1) {
		if ($j+1 >= scalar @gene) {last}
		my %start = ();
		my %end = ();
		if ($gene_coordinate{$gene[$j]} =~ /^(\S+)-(\S+)/) {$start{$gene[$j]} = $1; $end{$gene[$j]} = $2}
		if ($gene_coordinate{$gene[$j+1]} =~ /^(\S+)-(\S+)/) {$start{$gene[$j+1]} = $1; $end{$gene[$j+1]} = $2}
		my $first = $start{$gene[$j+1]}-$end{$gene[$j]};
		$pair_gene_orientation{$gene[$j]."-".$gene[$j+1]} = $orientation{$gene[$j]}.$orientation{$gene[$j+1]};
		$pair_gene_distance{$gene[$j]."-".$gene[$j+1]} = $first;
	}
}

foreach my $i (sort keys %pair_gene_distance) {
	if ($pair_gene_distance{$i} < 3000 and $pair_gene_distance{$i} >= -30) {
		print $i,"\t",$pair_gene_orientation{$i},"\t",$pair_gene_distance{$i},"\n";
		$pair_number++;
		if ($i =~ /(\S+)-(\S+)/) {$pair_gene{$1}++;$pair_gene{$2}++}
		if ($pair_gene_orientation{$i} eq "++" or $pair_gene_orientation{$i} eq "--") {$parallel++}
		elsif ($pair_gene_orientation{$i} eq "+-") {$convergent++}
		else {$divergent++}
	}
}

print scalar keys %orientation,"\t",$pair_number," (",scalar keys %pair_gene,")\t",$parallel," (",sprintf("%.1f",$parallel/$pair_number*100),")\t",$convergent," (",sprintf("%.1f",$convergent/$pair_number*100),")\t",$divergent," (",sprintf("%.1f",$divergent/$pair_number*100),")\n";