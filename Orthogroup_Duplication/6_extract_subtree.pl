open(IN,"<subtree.txt") or die();

while (<IN>) {
	chomp;
	if (! /\S+/) {next}
	my $head = "";
	my @tmp = split /\t/,$_;
	my @gene = ();
	my %sequence = ();
	my %blast = ();
	my %fasta = ();
	open(BLAST,"</data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$tmp[1]/$tmp[1].nr.rename.fa.blast") or die("$tmp[1]\n");
	open(FAS,"</data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$tmp[1]/$tmp[1].nr.rename.fa") or die();
	open(OUT,">/data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$tmp[1]/$tmp[0].fasta") or die();
	if ($tmp[2] !~ /\//) {push @gene,$tmp[2]}
	else {@gene = split /\//,$tmp[2]}
	while (<BLAST>) {
		my @line = split /\t/,$_;
		push @{$blast{$line[0]}},$line[1];
	}
	while (<FAS>) {
		chomp;
		if (/>(\S+)/) {$head = $1}
		else {$fasta{$head} .= $_}
	}
	foreach my $gene (@gene) {
		if (exists $blast{$gene}) {
			foreach my $i (@{$blast{$gene}}) {$sequence{$i}++}
		}
	}
	foreach my $gene (sort keys %sequence) {print OUT ">$gene\n",$fasta{$gene},"\n"}
	system("mafft --thread 8 --maxiterate 1000 --localpair /data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$tmp[1]/$tmp[0].fasta > /data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$tmp[1]/$tmp[0].fas");
	
}


#ERF95	OG0000010	AT3G23220