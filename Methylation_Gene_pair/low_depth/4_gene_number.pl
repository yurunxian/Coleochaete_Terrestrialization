use strict;
use warnings;
use IO::Handle;
use IO::File;

open(FAS,"<../Coleochaete.genome.v2.fasta") or die();
open(GENE,"<../gene_pair/gene_pair.list") or die();
open(BED,"<../gene.bed");
open(REGION,"<random.bed");

my %gene_fasta = ();
my %parallel_fasta = ();
my %divergent_fasta = ();
my %convergent_fasta = ();
my %nonpair_fasta = ();
my %pair_type = ();
my $head = "";
while (<FAS>) {
	chomp;
	if (/>(\S+)/) {$head = $1}
	else {
		$gene_fasta{$head} .= $_;
		$parallel_fasta{$head} .= $_;
		$divergent_fasta{$head} .= $_;
		$convergent_fasta{$head} .= $_;
		$nonpair_fasta{$head} .= $_;
	}
}

while (<GENE>) {
	chomp;
	my @tmp = split /\t/,$_;
	my @gene = split /-/,$tmp[0];
	if ($tmp[1] ne "") {$pair_type{$gene[0]} = $tmp[1]; $pair_type{$gene[1]} = $tmp[1]}
}

while (<BED>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($pair_type{$tmp[4]} eq "++" or $pair_type{$tmp[4]} eq "--") {
		substr($parallel_fasta{$tmp[0]},$tmp[1]-1,$tmp[2]-$tmp[1]+1) = "x" x ($tmp[2]-$tmp[1]+1);
	}
	elsif ($pair_type{$tmp[4]} eq "+-") {
		substr($convergent_fasta{$tmp[0]},$tmp[1]-1,$tmp[2]-$tmp[1]+1) = "x" x ($tmp[2]-$tmp[1]+1);
	}
	elsif ($pair_type{$tmp[4]} eq "-+") {
		substr($divergent_fasta{$tmp[0]},$tmp[1]-1,$tmp[2]-$tmp[1]+1) = "x" x ($tmp[2]-$tmp[1]+1);
	}
	elsif (! exists $pair_type{$tmp[4]}) {
		substr($nonpair_fasta{$tmp[0]},$tmp[1]-1,$tmp[2]-$tmp[1]+1) = "x" x ($tmp[2]-$tmp[1]+1);
	}
	substr($gene_fasta{$tmp[0]},$tmp[1]-1,$tmp[2]-$tmp[1]+1) = "x" x ($tmp[2]-$tmp[1]+1);
}

print "chr\tstart\tend\tstrand\tgene\tparallel\tconvergent\tdivergent\tnonpair\n";
while (<REGION>) {
	chomp;
	my @tmp = split /\t/,$_;
	my $gene_string = substr($gene_fasta{$tmp[0]},$tmp[1]-5001,$tmp[2]-$tmp[1]+10001);
	my $parallel_string = substr($parallel_fasta{$tmp[0]},$tmp[1]-5001,$tmp[2]-$tmp[1]+10001);
	my $convergent_string = substr($convergent_fasta{$tmp[0]},$tmp[1]-5001,$tmp[2]-$tmp[1]+10001);
	my $divergent_string = substr($divergent_fasta{$tmp[0]},$tmp[1]-5001,$tmp[2]-$tmp[1]+10001);
	my $nonpair_string = substr($nonpair_fasta{$tmp[0]},$tmp[1]-5001,$tmp[2]-$tmp[1]+10001);
	my ($gene,$parallel,$convergent,$divergent,$nonpair) = (get_number($gene_string),get_number($parallel_string),get_number($convergent_string),get_number($divergent_string),get_number($nonpair_string));
	print $_,"\t",$gene,"\t",$parallel,"\t",$convergent,"\t",$divergent,"\t",$nonpair,"\n";
}

sub get_number {
	my $string = shift;
	my @result = $string =~ /x+[ATCG]+x+/gi;
	my @result2 = $string =~ /x+/gi;
	my $result = scalar(@result)+1;
	if (scalar(@result) == 0 and scalar(@result2) == 1) {$result = 1}
	elsif (scalar(@result) == 0 and scalar(@result2) == 0) {$result = 0}
	return scalar(@result2);
}