open (IN,"<addition2.filter2.txt");
my $exon = 0;
my $CDS = 0;
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[2] eq "mRNA") {
		$exon = 0;
		$CDS = 0;
	}
	elsif ($tmp[2] eq "exon") {
		$exon++;
		$tmp[8] =~ s/:exon:\d+/:exon:$exon/gi;
	}
	elsif ($tmp[2] eq "CDS") {
		$CDS++;
		$tmp[8] =~ s/:cds;/:cds:$CDS;/gi;
	}
	print join("\t",@tmp),";\n";
}