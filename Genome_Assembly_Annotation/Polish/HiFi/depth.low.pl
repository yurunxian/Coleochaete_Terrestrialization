use strict;

my $depth_av_cutoff = 15;
my $depth_high_cutoff = 35;
my @contig = ();
my %contig = ();
open(LIST,"<UL_all.ngs.hifi.hifi.depth") or die();
while (<LIST>) {
	chomp;
	my @tmp = split /\t/;
	if ($tmp[2] < 5 ) {push @{$contig{$tmp[0]}},$tmp[1]}
}

#foreach my $i (@contig){print $i,"\t",scalar @{$contig{$i}},"\n"}

my @result = ();
open(OUT,">revio.depth.low.txt") or die();
foreach my $i (keys %contig){
	if (scalar @{$contig{$i}} < 1000) {next}
	my $first = 0;
	my $last = 0;
	my $begin = 0;
	foreach my $n (@{$contig{$i}}) {
		$first = $n;
		if ($first ne $last) {
			if ($begin eq 0) {$begin = $first}
			if ($first-$last >= 500) {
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