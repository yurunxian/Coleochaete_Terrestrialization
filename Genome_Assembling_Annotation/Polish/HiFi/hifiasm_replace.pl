use strict;
use warnings;

open(IN,"<UL_all.2.txt") or die();
open(MAP,"<UL_all.revio.asm20.txt") or die();
open(HIFIASM,"<revio.hg.asm.bp.p_ctg.gfa.fasta") or die();
open(NEXTDENOVO,"<UL_all.ngs.fasta") or die();
open(OUT,">UL_all.ngs.hifi.fasta") or die();

my $match_threshold = 3000;
my $head = "";
my %filter = ();
my %hifiasm_contig = ();
my %nextdenovo_contig = ();
my %UL_info = ();
my %UL_contig = ();
my %final = ();

while (<HIFIASM>) {
	chomp;
	if (/>(\S+)/) {$head = $1}
	else {$hifiasm_contig{$head} .= $_}
}

while (<NEXTDENOVO>) {
	chomp;
	if (/>(\S+)/) {$head = $1}
	else {$nextdenovo_contig{$head} .= $_}
}

while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	$UL_info{$tmp[0]} = $tmp[1];
}

while (<MAP>) {
	chomp;
	my @tmp = split /\t/,$_;
	my ($q_contig,$q_length,$q_start,$q_end,$strand) = ($tmp[0],$tmp[1],$tmp[2],$tmp[3],$tmp[4]);
	my ($t_contig,$t_start,$t_end) = ($tmp[5],$tmp[7],$tmp[8]);
	if ($t_end-$t_start+1 < $match_threshold) {next}
	push @{$filter{$t_contig}},[$t_start,$t_end,$q_contig,$q_length,$q_start,$q_end,$strand];
}

foreach my $i (sort keys %UL_info) {
#	print $i,"\n";
	@{$filter{$i}} = sort {$a->[0] <=> $b->[0] or $a->[1] <=> $b->[1]} @{$filter{$i}};
	foreach my $j (@{$filter{$i}}){
		my @tmp = @$j;
		push @{$final{$i}},[$i,$tmp[0],$tmp[1],$tmp[2],$tmp[3],$tmp[4],$tmp[5],$tmp[6]];
	}
}


print length $hifiasm_contig{"ptg010289l"},"\n";

foreach my $i (sort keys %UL_info) {
	print $i ,"\t";
	my $ref_seq = $nextdenovo_contig{$i};
	my %contig = ();
	my %hit = ();
	my %mark = ();
	foreach my $j (@{$final{$i}}){
		my @hit = @$j;
#		if (! exists $hifiasm{$hit[3]}) {$hifiasm{$hit[3]} = $hit[4]}
#		print join("\t",@hit),"\n";
		my $length = $hit[2]-$hit[1]+1;
		$hit{$j} = $length;
	}
	foreach my $j (@{$final{$i}}){
		my @hit = @$j;
		my $length = $hit[2]-$hit[1]+1;
		my $string = substr($ref_seq,$hit[1],$length);
		my @cover = $string =~ /[ATCG]/g;
		if ($length-scalar(@cover) < $match_threshold) {next}
		for (my $pos = $hit[1]; $pos < $hit[2]; $pos++) {
			if (! exists $contig{$pos}) {$contig{$pos} = $j}
			else {
				if ($hit{$contig{$pos}} < $length) {
					$mark{$j} = 1;
					$mark{$contig{$pos}} = 0;
					$contig{$pos} = $j;
				}
				else {
					$mark{$j} = 0;
					$mark{$contig{$pos}} = 1;
				}
#				else {$overlap{$hit[3]}++}
			}
		}
	}
	my $length = length $ref_seq;
	foreach my $j (reverse @{$final{$i}}){
		if ((! exists $mark{$j})or($mark{$j} eq 1)) {
			my @hit = @$j;
#			print join("\t",@hit),"\n";
			if ($hit[7] eq "+") {
				substr($ref_seq,$hit[1],$hit[2]-$hit[1]) = substr($hifiasm_contig{$hit[3]},$hit[5],$hit[6]-$hit[5]);
#				substr($nextdenovo_contig{$hit[0]},$hit[1]-1,$hit[2]-$hit[1]+1) = substr($nextdenovo_contig{$hit[0]},$hit[1]-1,$hit[2]-$hit[1]+1);
			}
			elsif ($hit[7] eq "-") {
				substr($ref_seq,$hit[1],$hit[2]-$hit[1]) = revcom(substr($hifiasm_contig{$hit[3]},$hit[5],$hit[6]-$hit[5]));
#				substr($nextdenovo_contig{$hit[0]},$hit[1]-1,$hit[2]-$hit[1]+1) = revcom(substr($nextdenovo_contig{$hit[0]},$hit[1]-1,$hit[2]-$hit[1]+1));
			}
#			print length $ref_seq,"\n";
			$length += ($hit[6]-$hit[5]-$hit[2]+$hit[1]);
			if ($length ne length $ref_seq) {
				die($length."\t".length $ref_seq);
			}
		}
	}
	print OUT ">$i\n",$ref_seq,"\n";
	my @tmp = $ref_seq =~ /[atcg]/g;
	print length $ref_seq,"\t",sprintf("%.2f",scalar(@tmp)/length($ref_seq)*100),"%\n";
}

#foreach my $i (sort keys %overlap) {
#	print $i,"\t",$hifiasm{$i},"\t",$overlap{$i},"\n";
#}

sub revcom {
	my $string = shift;
	my $revcom = reverse($string);
	$revcom =~ tr/ACGTacgt/TGCAtgca/;
	return $revcom;
}

sub small_letter {
	my $string = shift;
	$string =~ tr/A-Z/a-z/;
	return $string;
}