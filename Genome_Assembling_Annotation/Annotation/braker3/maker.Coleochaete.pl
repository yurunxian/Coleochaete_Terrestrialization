open (IN,"<Coleochaete.maker.out") or die();
open (TAB,"<maker.Coleochaete.out") or die();
my %CM = ();
my %MC = ();
my %score = ();

while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[2] > 80 and $tmp[3] > 50) {$CM{$tmp[0]} = $tmp[1]; $score{$tmp[0]} = $tmp[2]}
}

while (<TAB>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[2] > 80 and $tmp[3] > 50) {$MC{$tmp[0]} = $tmp[1]}
}

foreach my $gene (sort keys %CM) {
#	print $gene,"\t",$CM{$gene},"\t",$score{$gene},"\n";
	if ($MC{$CM{$gene}} eq $gene) {
		print $gene,"\t",$CM{$gene},"\t",$score{$gene},"\n";
	}
#	else {print $gene,"\t",$CM{$gene},"\t",$score{$gene},"\n"}
}