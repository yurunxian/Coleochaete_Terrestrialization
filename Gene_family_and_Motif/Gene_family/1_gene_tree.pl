
my $outdir = "/data/yurx/work/Terrestrialization_new/Gene_family/Gene_tree";
my $head = "";
my @order = ();
my %gene_family = ();
my %fasta = ();

open(IN,"<Gene_family.txt") or die();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if (/Orthogroup/) {
		for (my $i = 2; $i < @tmp; $i++) {
			push @order,$tmp[$i];
		}
	}
	else {
		for (my $i = 2; $i < @tmp; $i++) {
			if ($tmp[$i] !~ /,/) {push @{$gene_family{$tmp[0]}{$order[$i-2]}},$tmp[$i]}
			else{
				my @tmp2 = split /, /,$tmp[$i];
				foreach my $j (@tmp2) {push @{$gene_family{$tmp[0]}{$order[$i-2]}},$j}
			}
		}
	}
}

foreach my $sp (@order) {
	open(FAS,"</data/yurx/work/Terrestrialization_new/database/pep/$sp.pep") or die($sp,"\n");
	while (<FAS>) {
		chomp;
		if (/>(\S+)/) {$head = $1}
		else {$fasta{$head} .= $_}
	}
}

foreach my $i (sort keys %gene_family) {
	my $gene_family = $i;
	$gene_family =~ s/\//_/gi;
	if (! -e "$outdir/$gene_family/") {
		system("mkdir $outdir/$gene_family/");
		open(OUT,">$outdir/$gene_family/$gene_family.fa") or die();
		foreach my $sp (@order) {
			foreach my $gene (@{$gene_family{$i}{$sp}}) {
				if (exists $fasta{$gene}) {print OUT ">$sp\_$gene\n",$fasta{$gene},"\n"}
			}
		}
	}
	if (! -s "$outdir/$gene_family/$gene_family.align.fa") {
		system("mafft --thread 8 --maxiterate 1000 --localpair $outdir/$gene_family/$gene_family.fa > $outdir/$gene_family/$gene_family.align.fa");
	}
	if (! -s "$outdir/$gene_family/$gene_family.align.trim.fa") {
		system("trimal -in $outdir/$gene_family/$gene_family.align.fa -fasta -gappyout -out $outdir/$gene_family/$gene_family.align.trimal.fa");
		open(GB,"<$outdir/$gene_family/$gene_family.align.trimal.fa") or die();
		open(GBO,">$outdir/$gene_family/$gene_family.align.trim.fa") or die();
		my %fasta_trimal;
		my $seq_head = "";
		my @seq_order = ();
		while (<GB>) {
			chomp;
			if (/>(\S+)/) {$seq_head = $1; push @seq_order,$seq_head} else {$fasta_trimal{$seq_head} .= $_}
		}
		foreach my $key (@seq_order){
			my $length = length($fasta_trimal{$key});
			my $gap = 0;
			if (my @tmp = $fasta_trimal{$key} =~ /-/gi) {$gap = scalar(@tmp)}
			if ($gap/$length <= 0.5) {print GBO ">",$key,"\n",$fasta_trimal{$key},"\n"}
		}
	}
	if (! -s "$outdir/$gene_family/$gene_family.align.trim.fa.out") {
		system("modeltest-ng -i $outdir/$gene_family/$gene_family.align.trim.fa --force -h uigf −f ef -T raxml -p 4 -d aa");
	}
	if (! -s "$outdir/$gene_family/$gene_family.align.trim.fa.raxml.support") {
		open(MODEL,"<$outdir/$gene_family/$gene_family.align.trim.fa.out") or die();
		my $raxml_model = "";
		while (<MODEL>) {
			chomp;
			if (/raxml-ng --msa.+ --model (\S+)/) {$raxml_model = $1}
		}
		system("~/software/raxml-ng -all --msa $outdir/$gene_family/$gene_family.align.trim.fa --model $raxml_model --tree pars{10} --bs-trees 100 --threads 12 --redo --data-type AA");
	}
}