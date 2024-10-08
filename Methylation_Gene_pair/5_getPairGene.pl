use strict;
#use warnings;

open(IN,"<$ARGV[0]") or die(); #gff file

my %gene_order = ();
my %orientation = ();
my %gene_coordinate = ();
my %pair_gene_orientation = ();
my %pair_gene_distance = ();
my ($parallel,$divergent,$convergent) = (0,0,0);
my $pair_number = 0;

while (<IN>) {
	my @tmp = split /\s+/,$_;
	if ($tmp[2] eq "gene") {
		if ($tmp[8] =~ /ID=(\S+);/) {
			push @{$gene_order{$tmp[0]}},$1;
			$orientation{$1} = $tmp[6];
			$gene_coordinate{$1} = $tmp[3]."-".$tmp[4];
		}
	}
}

foreach my $i (sort keys %gene_order) {
	my %gene = ();
	foreach my $j (@{$gene_order{$i}}) {
		if (exists $gene_coordinate{$j}) {if ($gene_coordinate{$j} =~ /(\S+)-/) {$gene{$j} = $1}}
	}
	my @gene = sort {$gene{$a} <=> $gene{$b}} keys %gene;
	for (my $j = 0; $j < @gene; $j+=0) {
		if ($j+2 >= scalar @gene) {last}
#		print $gene[$j],"\t",$gene[$j+1],"\t",$gene[$j+2],"\n";
		my %start = ();
		my %end = ();
		if ($gene_coordinate{$gene[$j]} =~ /^(\S+)-(\S+)/) {$start{$gene[$j]} = $1; $end{$gene[$j]} = $2}
		if ($gene_coordinate{$gene[$j+1]} =~ /^(\S+)-(\S+)/) {$start{$gene[$j+1]} = $1; $end{$gene[$j+1]} = $2}
		if ($gene_coordinate{$gene[$j+2]} =~ /^(\S+)-(\S+)/) {$start{$gene[$j+2]} = $1; $end{$gene[$j+2]} = $2}
		my $first = $start{$gene[$j+1]}-$end{$gene[$j]};
		my $second = $start{$gene[$j+2]}-$end{$gene[$j+1]};
		$pair_number++;
		if ($first <= $second) {
			$pair_gene_orientation{$gene[$j]."-".$gene[$j+1]} = $orientation{$gene[$j]}.$orientation{$gene[$j+1]};
			$pair_gene_distance{$gene[$j]."-".$gene[$j+1]} = $first;
			$j += 2;
		}
		else{
			$pair_gene_orientation{$gene[$j+1]."-".$gene[$j+2]} = $orientation{$gene[$j+1]}.$orientation{$gene[$j+2]};
			$pair_gene_distance{$gene[$j+1]."-".$gene[$j+2]} = $second;
			$j += 3;
		}
	}
}

foreach my $i (sort keys %pair_gene_distance) {
	if ($pair_gene_distance{$i} < 3000 and $pair_gene_distance{$i} >= -30) {
		print $i,"\t",$pair_gene_orientation{$i},"\t",$pair_gene_distance{$i},"\n";
		if ($pair_gene_orientation{$i} eq "++" or $pair_gene_orientation{$i} eq "--") {$parallel++}
		elsif ($pair_gene_orientation{$i} eq "+-") {$convergent++}
		else {$divergent++}
	}
}

print $ARGV[1],"\t",$pair_number,"\t",$parallel,"\t",$convergent,"\t",$divergent,"\n";