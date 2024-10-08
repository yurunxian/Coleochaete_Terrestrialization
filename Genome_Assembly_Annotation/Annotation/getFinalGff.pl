my @order = ("Scaffold_1","Scaffold_2","Scaffold_3","Scaffold_4","Scaffold_5","Scaffold_6","Scaffold_7","Scaffold_8","Scaffold_9","Scaffold_10","Scaffold_11","Scaffold_12","Scaffold_13","Scaffold_14","Scaffold_15","Scaffold_16","Scaffold_17","Scaffold_18","Scaffold_19","Scaffold_20","Scaffold_21","Scaffold_22","Scaffold_23","Scaffold_24","Scaffold_25","Scaffold_26","Scaffold_27","Scaffold_28","Scaffold_29","Scaffold_30","Scaffold_31","Scaffold_32","Scaffold_33","Scaffold_34","Scaffold_35","Scaffold_36");

open (IN,"<Coleochaete.20240812.gff3") or die();
my %gene = ();
my %gene_mRNA = ();
my %gene_coord = ();
my %mRNA = ();
my %mRNA_exon = ();
my %mRNA_CDS = ();
my %mRNA_5UTR = ();
my %mRNA_3UTR = ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	my $ID = "";
	my $parent = "";
	if ($tmp[8] =~ /ID=(\S+?);/) {$ID = $1}
	if ($tmp[8] =~ /Parent=(\S+?);/) {$parent = $1}
	if ($tmp[2] eq "gene") {
		$gene{$ID} = $_;
		$gene_coord{$tmp[0]}{$ID} = $tmp[3];
	}
	elsif ($tmp[2] eq "mRNA") {
		$mRNA{$ID} = $_;
		push @{$gene_mRNA{$parent}},$ID;
	}
	elsif ($tmp[2] eq "exon") {
		push @{$mRNA_exon{$parent}},$_;
	}
	elsif ($tmp[2] eq "CDS") {
		push @{$mRNA_CDS{$parent}},$_;
	}
	elsif ($tmp[2] eq "five_prime_UTR") {
		push @{$mRNA_5UTR{$parent}},$_;
	}
	elsif ($tmp[2] eq "three_prime_UTR") {
		push @{$mRNA_3UTR{$parent}},$_;
	}
}

foreach my $i (@order) {
	my %chromosome = %{$gene_coord{$i}};
	my @gene = ();
	my %remove = ();
	foreach my $gene (sort {$chromosome{$a} <=> $chromosome{$b}} keys %chromosome) {
		push @gene,$gene;
	}
	for (my $j = 0; $j < @gene; $j++) {
		my @gene_set = ($gene[$j],$gene[$j+1],$gene[$j+2],$gene[$j+3],$gene[$j+4]);
		for (my $m = 0; $m < @gene_set; $m++) {
			for (my $n = 0; $n < @gene_set; $n++) {
				my @gene_1 = split "\t",$gene{$gene_set[$m]};
				my @gene_2 = split "\t",$gene{$gene_set[$n]};
#				print $gene{$gene_set[$m]},"\n",$gene{$gene_set[$n]},"\n\n";
				if ($gene_1[3] > $gene_2[3] and $gene_1[4] < $gene_2[4]) {
					$remove{$gene_set[$m]}++;
				}
			}
		}
	}
	foreach my $gene (sort keys %remove) {
		my $judge = 0;
		foreach my $mRNA (@{$gene_mRNA{$gene}}) {
			if (scalar @{$mRNA_CDS{$mRNA}} > 1) {
				$judge++
			}
		}
		if ($judge eq 0) {
			$gene{$gene} .= "remove";
		}
	}
}

my $number0 = 0;
foreach my $i (@order) {
	my %chromosome = %{$gene_coord{$i}};
	$number0++;
	my $number = 0;
	foreach my $gene (sort {$chromosome{$a} <=> $chromosome{$b}} keys %chromosome) {
		if ($gene{$gene} =~ /remove/) {next}
		$number++;
		my $new_name = get_gene_name($number0,$number);
		print "###\n";
		$gene{$gene} =~ s/Name=\S+//gi;
		$gene{$gene} =~ s/$gene/$new_name/gi;
		print $gene{$gene},"\n";
		foreach my $mRNA (@{$gene_mRNA{$gene}}) {
			$mRNA{$mRNA} =~ s/Name=\S+//gi;
			$mRNA{$mRNA} =~ s/$gene/$new_name/gi;
			$mRNA{$mRNA} =~ s/-t/./gi;
			print $mRNA{$mRNA},"\n";
			if (exists $mRNA_5UTR{$mRNA}) {foreach my $utr5 (@{$mRNA_5UTR{$mRNA}}) {$utr5 =~ s/$gene/$new_name/gi; $utr5 =~ s/-t/./gi; print $utr5,"\n"}}
			foreach my $exon (@{$mRNA_exon{$mRNA}}) {$exon =~ s/$gene/$new_name/gi; $exon =~ s/-t/./gi; print $exon,"\n"}
			foreach my $CDS (@{$mRNA_CDS{$mRNA}}) {$CDS =~ s/$gene/$new_name/gi; $CDS =~ s/-t/./gi; print $CDS,"\n"}
			if (exists $mRNA_3UTR{$mRNA}) {foreach my $utr3 (@{$mRNA_3UTR{$utr3}}) {$utr3 =~ s/$gene/$new_name/gi; $utr3 =~ s/-t/./gi; print $utr3,"\n"}}
#			last;
		}
	}	
	print "###\n";
}

sub get_gene_name {
	my ($number0,$number) = @_;
	$number0 = ("0" x (2-length($number0))) . $number0;
	$number = ("0" x (4-length($number))) . $number . "0";
	return "Coln$number0"."G$number";
}