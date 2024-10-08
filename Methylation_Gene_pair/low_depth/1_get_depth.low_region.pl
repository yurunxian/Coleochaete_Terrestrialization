use strict;

my $depth_av_cutoff = 15;
my $depth_high_cutoff = 35;
my @contig = ();
my %contig = ();
open(IN,"<hifi.N50.depth") or die();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[2] <= 1) {push @{$contig{$tmp[0]}},$tmp[1]}
}
#foreach my $i (@contig){print $i,"\t",scalar @{$contig{$i}},"\n"}

open(OUT,">low_depth.bed") or die();
foreach my $i (keys %contig){
	if (scalar @{$contig{$i}} < 1000) {next}
	my $first = 0;
	my $last = 0;
	my $begin = 0;
	foreach my $n (@{$contig{$i}}) {
		$first = $n;
		if ($first ne $last) {
			if ($begin eq 0) {$begin = $first}
			if ($first-$last >= 5000) {
				if ($last-$begin >= 1000) {print OUT $i,"\t",$begin,"\t",$last,"\n"}
				$begin = $first;
			}
		}
		$last = $n;
	}
	if ($last-$begin >= 1000) {print OUT $i,"\t",$begin,"\t",$last,"\n"}
}
#open(OUT,">QMZ_1.depth.high.txt") or die();
#print join "\n",@result;