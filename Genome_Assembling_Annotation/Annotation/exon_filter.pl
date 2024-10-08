open(IN,"<addition2.filter.txt") or die();
my %gene = ();
my %gene_gff = ();
my $head = "";
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[2] eq "gene") {
		if ($tmp[8] =~ /ID=(\S+?);/) {
			$head = $1;
		}
	}
	if ($tmp[2] eq "CDS") {
		$gene{$head}++;
	}
	push @{$gene_gff{$head}},$_;
}
my $sum = 0;
my $number = 0;
foreach my $i (sort keys %gene) {
#	$sum += $gene{$i};
#	$number++;
	if ($gene{$i} > 2) {
		print join("\n",@{$gene_gff{$i}});
	}
	print "\n";
}

#print $sum/$number,"\n";