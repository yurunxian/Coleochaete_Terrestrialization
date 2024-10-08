my $outdir = "OG";

foreach my $i (glob '/data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/*') {
	if ($i =~ /tree_1.3\/(OG\S+)/) {
		my @seq = ();
		my $OG = $1;
		my %fasta = ();
		my %fasta2 = ();
		my %result = ();
		my $length = 0;
		open(IN,"</data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$OG/$OG.trim.fas") or next;
		while (<IN>) {
			chomp;
			if (/>(\S+)/) {push @seq,$1}
			else {$fasta{$seq[-1]} .= $_; $length += length $_}
		}
		$length /= scalar keys %fasta;
		foreach my $seq (sort keys %fasta) {
			my @gap = $fasta{$seq} =~ /-/gi;
			if (scalar @gap / $length >= 0.6) {$fasta2{$seq} = $fasta{$seq}}
		}

		if (! -e "$outdir/$OG/") {
			system("mkdir $outdir/$OG/");
		}

		if (! -s "$outdir/$OG/$OG.subgroup") {
			system("perl 2_subgroup_select.pl $OG > $outdir/$OG/$OG.subgroup");
		}

		my $number = 0;
		open (IN,"<$outdir/$OG/$OG.subgroup");
		while (<IN>) {
			chomp;
			$number++;
			my @tmp = split /, /,$_;
			open(OUT,">$outdir/$OG/$OG.subgroup$number.select.fas");
			foreach my $i (@tmp){
				if ($i =~ /Ulva/ or $i =~ /Volvox/ or $i =~ /Chlamydomonas/ or $i =~ /Sphagnum/ or $i =~ /Anthoceros/ or $i =~ /Cycas/ or $i =~ /Oryza/) {next}
				print OUT ">$i\n",$fasta{$i},"\n";
			}
		}

	}	
}