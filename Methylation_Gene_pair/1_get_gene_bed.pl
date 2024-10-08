open(IN,"<Coleochaete.gff3") or die();
my $head = "";
my $strand = "";
my $start = "";
my $end = "";
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[2] eq "gene") {
		if ($tmp[8] =~ /ID=(\S+);/) {
			$head = $1;
			print $tmp[0],"\t",$tmp[3],"\t",$tmp[4],"\t",$tmp[6],"\t",$head,"\n";
		}
	}
}