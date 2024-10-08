
my $head = "";
my %gff = ();
my %gff_pos = ();
my %gff_chromo = ();
my @chromosome_order = ("Scaffold_1","Scaffold_2","Scaffold_3","Scaffold_4","Scaffold_5","Scaffold_6","Scaffold_7","Scaffold_8","Scaffold_9","Scaffold_10","Scaffold_11","Scaffold_12","Scaffold_13","Scaffold_14","Scaffold_15","Scaffold_16","Scaffold_17","Scaffold_18","Scaffold_19","Scaffold_20","Scaffold_21","Scaffold_22","Scaffold_23","Scaffold_24","Scaffold_25","Scaffold_26","Scaffold_27","Scaffold_28","Scaffold_29","Scaffold_30","Scaffold_31","Scaffold_32","Scaffold_33","Scaffold_34","Scaffold_35","Scaffold_36");
my %add = ();
my %delete = ();
my %genelist = ();
open(IN,"<braker.maker.genelist") or die();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	my $maker = "";
	if ($tmp[1] =~ /(\S+)-t\S+/) {
		$maker = $1;
	}
	$genelist{$tmp[0]} = $maker;
	if ($tmp[0] =~ /(\S+)-R\S+/) {
		$genelist{$1} = $maker;
	}
}
open(IN,"<braker.delete") or die();
while (<IN>) {
	chomp;
	if (/(\S+)/) {
		if (exists $genelist{$1}) {
			$delete{$genelist{$1}}++;
		}
	}
}
open(IN,"<braker.replace") or die();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[0] =~ /(\S+)\.t/) {
		$add{$1}++;
	}
	my @tmp2 = split ", ",$tmp[1];
	foreach my $i (@tmp2) {
		$delete{$i}++;
	}
}
open(IN,"<braker.addition") or die();
while (<IN>) {
	chomp;
	if (/(\S+)/) {
		$add{$1}++;
	}
}

open (IN,"<maker.gff3") or die();
while (<IN>) {
	chomp;
	if ($_ !~ /\S+/) {next}
	my @tmp = split /\t/,$_;
	if ($tmp[2] eq "gene") {
		if ($tmp[8] =~ /ID=(\S+?);/) {
			$head = $1;
			if (!exists $delete{$head}) {
				$tmp[1] = "maker";
				$gff_pos{$head} = $tmp[3];
				push @{$gff_chromo{$tmp[0]}},$head;
				push @{$gff{$head}},join("\t",@tmp);
			}
		}
	}
	else{
		if (!exists $delete{$head}) {
			$tmp[1] = "maker";
			push @{$gff{$head}},join("\t",@tmp);
		}
	}
}

open (IN,"<braker.gff3") or die();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[2] eq "gene") {
		if ($tmp[8] =~ /ID=(\S+?);/) {
			$head = $1;
			if (exists $add{$head}) {
				$tmp[1] = "braker";
				$gff_pos{$head} = $tmp[3];
				push @{$gff_chromo{$tmp[0]}},$head;
				push @{$gff{$head}},join("\t",@tmp);
			}
		}
	}
	else{
		if (exists $add{$head}) {
			$tmp[1] = "braker";
			push @{$gff{$head}},join("\t",@tmp);
		}
	}
}

my $number = 1;
foreach my $chr (@chromosome_order) {
#	print $chr,"\n";
	foreach my $i (sort {$gff_pos{$a} <=> $gff_pos{$b}} @{$gff_chromo{$chr}}) {
#		print $chr,"\t",$gff_pos{$i},"\t",$i,"\n";
		foreach my $line (@{$gff{$i}}) {
			my $string = get_number($number);
			$line =~ s/$i/$string/gi;
			print $line,"\n";
		}
		$number++;
	}
}

sub get_number {
	my $number = shift;
	return "Coln_v3_". "0" x (8 - length $number).$number;
}