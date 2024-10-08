open(IN,"<Coleochaete.v3.primary.pep") or die();
my %gene = ();
while (<IN>) {if(/>(\S+)-/){$gene{$1}++}}

open(IN,"<Coleochaete.stringtie") or die();
my %TPM = ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[8] =~ /gene_id "(\S+)";.+TPM "(\S+)";/) {$TPM{$1} = $2}
}

open(IN,"</data/yurx/work/Terrestrialization/Orthogroup/Orthogroups.1.3.list") or die();
my %conserve = ();
while (<IN>) {if(/(\S+)/){$conserve{$1}++}}

open(IN,"</data/yurx/work/Terrestrialization/Orthogroup/Orthogroups.1.3.tsv") or die();
my %homolog = ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if (! exists $conserve{$tmp[0]}) {next}
	my $string = $tmp[10];
	if ($string =~ /,/) {
		foreach my $i (split /, /,$string) {$homolog{$i} = 1}
	}
	else {$homolog{$string} = 1}
}

open(IN,"<v3.v1.out") or die();
my %orthogroup = ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	my $string = $tmp[0];
	$string =~ s/-t\S+//gi;
	$string =~ s/\.t\S+//gi;
	if (!exists $orthogroup{$string}) {$orthogroup{$string} = $tmp[1]}
}

open(IN,"<v1.v3.out") or die();
my %orthogroup2 = ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	my $string = $tmp[1];
	$string =~ s/-t\S+//gi;
	$string =~ s/\.t\S+//gi;
	if (!exists $orthogroup2{$tmp[0]}) {$orthogroup2{$tmp[0]} = $string}
}

my %orthogroup_final = ();
foreach my $i (sort keys %orthogroup) {
	if ($orthogroup2{$orthogroup{$i}} eq $i and exists $homolog{$orthogroup{$i}}) {$orthogroup_final{$i}++}
}

open(IN,"<conflict.txt") or die();
my %conflict = ();
while (<IN>) {if(/(\S+)/){$conflict{$1}++}}

open(IN,"<isoseq.cds.minimap2") or die();
my %isoseq = ();
while (<IN>) {
	my @tmp = split /\t/,$_;
	if ($tmp[8]-$tmp[7]+1 >= $tmp[6] * 0.7) {
		my $string = $tmp[5];
		$string =~ s/-t\S+//gi;
		$string =~ s/\.t\S+//gi;
		$isoseq{$string}++;
	}
}

open(IN,"<jbrowse/Coleochaete.v3.primary.gff3") or die();
my %location = ();
while (<IN>) {
	my @tmp = split /\t/,$_;
	if ($tmp[2] eq "gene") {
		if ($tmp[8] =~ /ID=(\S+?);/) {
			my $string = $1;
			$string =~ s/-t\S+//gi;
			$string =~ s/\.t\S+//gi;
			$location{$string} = $tmp[0].":".$tmp[3]."..".$tmp[4];
		}
	}
}


print "Gene\tLocation\tRNAseq\tIsoseq\tConflit\n";
foreach my $i (sort keys %homolog) {
	if (exists $orthogroup_final{$orthogroup2{$i}}) {
		print $orthogroup2{$i},"\t";
		if (exists $location{$orthogroup2{$i}}) {print $location{$orthogroup2{$i}},"\t"} else{print "0\t"}
		if (exists $TPM{$orthogroup2{$i}}) {print sprintf("%.2f",$TPM{$orthogroup2{$i}}),"\t"} else{print "0\t"}
		if (exists $isoseq{$orthogroup2{$i}}) {print "yes\t"} else{print "-\t"}
		if (exists $conflict{$orthogroup2{$i}}) {print "yes\n"} else{print "-\n"}
	}
}