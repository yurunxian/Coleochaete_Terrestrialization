open(MAP,"<UL_all.ngs.hifi.ngs.fasta") or die();
my $total = 0;
my $cover = 0;
while (<MAP>) {
	chomp;
	if (/>/) {next}
	$total += length $_;
	my @tmp = $_ =~ /[atcg]/g;
	$cover += scalar @tmp;
}

print $total,"\n",$cover,"\n",sprintf("%.2f",$cover/$total*100),"\n";