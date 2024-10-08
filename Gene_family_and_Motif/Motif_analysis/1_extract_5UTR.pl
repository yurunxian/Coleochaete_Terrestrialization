use strict;

my $species = $ARGV[0];

open(GENOME,"</data/yurx/work/Terrestrialization_new/database/genome/$species.fasta") or die();
open(GFF,"</data/yurx/work/Terrestrialization_new/database/gff/$species.gff3") or die();

my %fasta = ();
my %UTR = ();
my $length = 3000;
my $head = ();

while (<GENOME>) {
	chomp;
	if (/>(\S+)/) {$head = $1}
	else {$fasta{$head} .= $_}
}

while (<GFF>) {
	my @tmp = split /\t/,$_;
	my $gene = "";
	my $chr = $tmp[0];
	if ($tmp[2] ne "CDS" and $tmp[2] ne "gene") {next}
	if ($tmp[8] =~ /Parent=(\S+?);/) {$gene = $1}
	if ($gene eq "" or exists $UTR{$gene}) {next}
	if ($tmp[6] eq "+") {$UTR{$gene} = substr($fasta{$chr},$tmp[3]-$length-1,$length)}
	elsif ($tmp[6] eq "-") {$UTR{$gene} = revcom(substr($fasta{$chr},$tmp[4],$length))}
	print ">$gene\t5UTR\t$tmp[6]\t$length\n",$UTR{$gene},"\n";
}

sub revcom {
	my $string = shift;
	my $revcom=reverse($string);
	$revcom =~ tr/ACGTacgt/TGCAtgca/;
	return $revcom;
}