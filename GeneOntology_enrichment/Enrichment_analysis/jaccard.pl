use strict;

open (IN,"<ZygnemaLoss.enrichment") or die();

my @GO = ();
my %pvalue = ();
my %number = ();
my %list = ();

while (<IN>) {
	$_ =~ s/[\r\n]+//g;
	my @tmp = split /\t/,$_;
	push @GO,$tmp[0];
	$pvalue{$tmp[0]} = $tmp[5];
	$number{$tmp[0]} = $tmp[2];
	@{$list{$tmp[0]}} = split /, /, $tmp[6];
#	print $tmp[0],"\t",$tmp[2],"\t",$tmp[5],"\n";
}

print "from\tto\tweight\n";
for (my $i = 0; $i < @GO; $i++) {
	for (my $j = $i+1; $j < @GO; $j++) {
		my $jaccard = get_jaccard(\@{$list{$GO[$i]}},\@{$list{$GO[$j]}});
		if ($jaccard < 0.8) {
#			print $GO[$i],"\t",$GO[$j],"\t",$jaccard,"\t",join(", ",@{$list{$GO[$i]}}),"\t",join(", ",@{$list{$GO[$j]}}),"\n";
			print $GO[$i],"\t",$GO[$j],"\t",$jaccard,"\n";
		}
		
	}
}

sub get_jaccard {
	my ($i,$j) = @_;
	my %GO_tmp = ();
	foreach my $OG (@$i) {$GO_tmp{$OG}++}
	foreach my $OG (@$j) {$GO_tmp{$OG}++}
	my @intersect = grep {$GO_tmp{$_} > 1} keys %GO_tmp;
	my @union = keys %GO_tmp;
	return 1-(scalar(@intersect)/scalar(@union));
}