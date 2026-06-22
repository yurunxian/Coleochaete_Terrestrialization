use strict;
use List::Util 'sum';

my %clade = ("Ulva"=>1,"Volvox"=>1,"Chlamydomonas"=>1,"Chlorokybus"=>2,"Mesostigma"=>2,"Klebsormidium"=>3,"Chara"=>4,"Coleochaete"=>5,"Spirogloea"=>6,"Penium"=>6,"Mesotaenium"=>6,"Zygnema"=>6,"Marchantia"=>7,"Physcomitrium"=>7,"Sphagnum"=>7,"Anthoceros"=>7,"Adiantum"=>8,"Cycas"=>8,"Oryza"=>8,"Arabidopsis"=>8);
my @orthogroup = ();
my $input_sp = $ARGV[0];
my $window = 50;
my $step = 10;
my $phylo = $clade{$input_sp};

open (OUT,">result.$input_sp.txt") or die();
open (ORTHO,"<Orthogroup.3sp.list") or die();
while (<ORTHO>) {
	if (/(\S+)/) {push @orthogroup,$1}
}

foreach my $OG (@orthogroup) {
	open (IN,"<../Orthogroup_Duplication/alignment_tree_file/$OG/$OG.fas") or next;
	my $head = "";
	my $length = 0;
	my $number_land = 0;
	my $number_alga = 0;
	my %fasta = ();
	my %fasta_alga = ();
	my %fasta_land = ();
	my %pos_land = ();
	my %pos_alga = ();
	my @pos_final = ();
	my %gap_land = ();
	my %gap_alga = ();
	while (<IN>) {
		chomp;
		if (/>(\S+)/) {$head = $1}
		else {$fasta{$head} .= $_}
	}
	foreach my $seq (sort keys %fasta) {
		if ($seq =~ /(\S+?)_/) {
			my $sp = $1;
			if (!exists $clade{$sp}) {next}
			if ($clade{$sp} eq 1) {next}
			if ($length eq 0) {$length = length $fasta{$seq}}
			if ($clade{$1} eq $phylo) {if ($sp eq $input_sp) {$fasta_alga{$sp}{$seq} = $fasta{$seq}}}
			else {$fasta_land{$sp}{$seq} = $fasta{$seq}}
		}
	}
	$number_alga = scalar(keys %{$fasta_alga{$input_sp}});
	if ($number_alga eq 0) {next}

	#define the gapped or non-gapped position across the whole alignment
	for (my $i = 0; $i < $length; $i++) {
		my %tmp = ();
		my %species = ();
		my $gap = 0;
		$number_land = 0;
		foreach my $sp (sort keys %fasta_land) {
			foreach my $seq (sort keys %{$fasta_land{$sp}}) {
				$number_land++;
				my $string = substr($fasta_land{$sp}{$seq},$i,1);
				if ($string eq "-") {$gap++}
				else {
					if (! exists $species{$sp}) {
						$species{$clade{$sp}}++;
					}
					$tmp{$string}++;
				}
			}
		}
		if ($number_land eq 0) {next}
		my @tmp = sort {$tmp{$b} <=> $tmp{$a}} keys %tmp;
		if ($gap/$number_land < 0.3) {
			if ($tmp{$tmp[0]}/($number_land-$gap) >= 0.5) {
				if (exists $species{$phylo-1} and $species{$phylo-1} >= 1 and exists $species{$phylo+1} and $species{$phylo+1} >= 1) {
					$pos_land{$i} = $tmp{$tmp[0]};
				}
			}
		}
		else{$gap_land{$i}++}
	}
	for (my $i = 0; $i < $length; $i++) {
		my %tmp = ();
		my %species = ();
		my $gap = 0;
		$number_alga = 0;
		foreach my $sp (sort keys %fasta_alga) {
			foreach my $seq (sort keys %{$fasta_alga{$sp}}) {
				$number_alga++;
				my $string = substr($fasta_alga{$sp}{$seq},$i,1);
				if ($string eq "-") {$gap++}
				else {
					if (! exists $species{$sp}) {$species{$sp}++}
					$tmp{$string}++;
				}
			}
		}
		my @tmp = sort {$tmp{$b} <=> $tmp{$a}} keys %tmp;
		if ($gap/$number_alga < 0.3) {
			if ($tmp{$tmp[0]}/($number_alga-$gap) >= 0.5) {$pos_land{$i} = "-"}
		}
	}

	#calculate non-gap ratio for each gene
	my %result;
	for (my $i = 0; $i < $length; $i += $step) {
		my @gap_land = ();
		my %gap_alga = ();
		foreach my $sp (sort keys %fasta_land) {
			foreach my $seq (sort keys %{$fasta_land{$sp}}) {
				my %tmp = ();
				my $non_gap = 0;
				for (my $j = $i; $j < $i + $window; $j++) {
					if (substr($fasta_land{$sp}{$seq},$j,1) ne "-") {$tmp{$j}++}
					else {$tmp{$j} += 0}
				}
				foreach my $pos (sort keys %tmp) {if ($tmp{$pos} > 0) {$non_gap++}}
				push @gap_land,$non_gap; 
			}
		}
		foreach my $sp (sort keys %fasta_alga) {
			foreach my $seq (sort keys %{$fasta_alga{$sp}}) {
				my %tmp = ();
				my $non_gap = 0;
				for (my $j = $i; $j < $i + $window; $j++) {
					if (substr($fasta_alga{$sp}{$seq},$j,1) ne "-") {$tmp{$j}++}
					else {$tmp{$j} += 0}
				}
				foreach my $pos (sort keys %tmp) {if ($tmp{$pos} > 0) {$non_gap++}}
				$gap_alga{$seq} = $non_gap;
#				print "$sp\t$seq\t$i\t$gap_alga{$seq}\n"
			}
		}

		#filter the results and prepare the output
		my $pos_land = 0;
		my $window_tmp = $window;
		for (my $k = $i; $k < $i + $window; $k++) {if (exists $pos_land{$k} and $pos_land{$k} ne "-") {$pos_land++}}
		for (my $k = $i; $k < $i + $window; $k++) {if (exists $gap_land{$k}) {$window_tmp -= 1}}
		if ($window_tmp < 30) {next}
		if ($pos_land/$window_tmp < 0.3) {next}
		$pos_land=$pos_land/$window_tmp;
		if (sum(@gap_land) eq 0) {next}
		if (sum(@gap_land)/scalar(@gap_land) < 30) {next}
		foreach my $seq (sort keys %gap_alga) {
			if ($gap_alga{$seq} < 5) {
				push @{$result{$seq}},$i;
			}
		}
	}
	if (scalar keys %result > 0) {
		foreach my $seq (sort keys %result) {
			print OUT "$OG\t$seq\t",join(", ",@{$result{$seq}}),"\n"
		}
	}
}