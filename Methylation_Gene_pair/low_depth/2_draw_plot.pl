use strict;
use warnings;
use IO::Handle;
use IO::File;

my $window = 100;
my $step = 20;
my $flanking = 5000;
my $gene_body = 5000;
my %gene_fasta = ();

open(FAS,"<../Coleochaete.genome.v2.fasta") or die();
my %fasta = ();
my $head = "";
while (<FAS>) {
	chomp;
	if (/>(\S+)/) {$head = $1}
	else {$fasta{$head} .= $_; $gene_fasta{$head} .= $_;}
}

open(GENE,"<../gene.bed");
while (<GENE>) {
	my @tmp = split /\t/,$_;
	substr($gene_fasta{$tmp[0]},$tmp[1]-1,$tmp[2]-$tmp[1]+1) = "x" x ($tmp[2]-$tmp[1]+1);
}

open(GENE,"<random.bed");
open(OUT,">random.base.txt");
OUT ->autoflush(1);
while (<GENE>) {
	chomp;
	my @tmp = split /\t/,$_;

	print OUT $tmp[4],"\t",$tmp[3];

	if ($tmp[3] eq "+") {
		for (my $i = $tmp[1]-$flanking; $i < $tmp[1]-$window; $i+=$step) {
			my $string = substr($fasta{$tmp[0]},$i,$window);
			my $string_gene = substr($gene_fasta{$tmp[0]},$i,$window);
			my ($TA,$GAc,$GA) = get_base_content($string);
			my $gene = get_gene_content($string_gene);
			print OUT "\t$TA","/$GAc","/$GA","/$gene";
		}

		my $length = $tmp[2]-$tmp[1]+1;
		my $multiple = ($length/$window)/($gene_body/$window);
		for (my $i = $tmp[1]; $i < $tmp[2]-($window*$multiple); $i+= $step*$multiple) {
			my $string = substr($fasta{$tmp[0]},$i,$window);
			my $string_gene = substr($gene_fasta{$tmp[0]},$i,$window);
			my ($TA,$GAc,$GA) = get_base_content($string);
			my $gene = get_gene_content($string_gene);
			print OUT "\t$TA","/$GAc","/$GA","/$gene";
		}

		for (my $i = $tmp[2]; $i < $tmp[2]+$flanking-$window; $i+=$step) {
			my $string = substr($fasta{$tmp[0]},$i,$window);
			my $string_gene = substr($gene_fasta{$tmp[0]},$i,$window);
			my ($TA,$GAc,$GA) = get_base_content($string);
			my $gene = get_gene_content($string_gene);
			print OUT "\t$TA","/$GAc","/$GA","/$gene";
		}
	}
	print OUT "\n";
}

sub revcom {
	my $string = shift;
	my $revcom=reverse($string);
	$revcom =~ tr/ACGTacgt/TGCAtgca/;
	return $revcom;
}

sub get_base_content {
	my $string = shift;
	my @TA = $string =~ /[TA]/gi;
	my @GA = $string =~ /GA/gi;
	my @GAc = $string =~ /[GA]/gi;
	my @CT = $string =~ /CT/gi;
	if (scalar(@GA) > scalar(@CT)) {return scalar(@TA)/(length($string)+1),scalar(@GAc)/(length($string)+1),scalar(@GA)/(length($string)+1)}
	else {return 1-(scalar(@TA)/(length($string)+1)),1-scalar(@GAc)/(length($string)+1),scalar(@CT)/(length($string)+1)}
}

sub get_gene_content {
	my $string = shift;
	my @gene = $string =~ /x/gi;
	return scalar(@gene)/(length($string)+1);
}