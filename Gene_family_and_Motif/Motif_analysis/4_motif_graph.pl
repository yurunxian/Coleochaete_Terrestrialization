use strict;

open(IN,"<motif_gain.txt") or die();
my %graph = ();
my %code = ();
my $number = 0;
while (<IN>) {
	chomp;
	if (/Stress/) {next}
	my @tmp = split /\t/,$_;
	if ($tmp[0] =~ /\//) {
		my @stress = split /\//,$tmp[0];
		foreach my $i (@stress) {$graph{$i}{$tmp[3]}++; if (! exists $code{$i}){$code{$i} = $number; $number++}}
	}
	else {$graph{$tmp[0]}{$tmp[3]}++; if (! exists $code{$tmp[0]}){$code{$tmp[0]} = $number; $number++}}
	if (! exists $code{$tmp[3]}){$code{$tmp[3]} = $number; $number++}
}
print "source\ttarget\tweight\n";
foreach my $i (sort keys %graph) {
	foreach my $j (sort keys %{$graph{$i}}) {
#		print $code{$i},"\t",$code{$j},"\t",$graph{$i}{$j},"\n";
		print $i,"\t",$j,"\t",$graph{$i}{$j},"\n";
	}
}

#foreach my $i (sort keys %code) {print "$i\t$code{$i}\n"}