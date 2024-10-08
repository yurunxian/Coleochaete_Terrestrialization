open(NGS,"<UL_all.ngs.fasta") or die();
open(ASSEMBLY,"<UL_all.ngs.hifi.fasta") or die();
open(MINIMAP,"<revio.depth.low.minimap") or die();
open(IN,"<UL_all.txt") or die();
open(OUT,">UL_all.ngs.hifi.ngs.fasta") or die();

my $head = "";
my %filter = ();
my %ngs_contig = ();
my %assembly_contig = ();
my %UL_info = ();
my %filter = ();
my %final = ();

while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	$UL_info{$tmp[0]} = $tmp[1];
}

while (<NGS>) {
	chomp;
	if (/>(\S+)/) {$head = $1}
	else {$ngs_contig{$head} .= small_letter($_)}
}

while (<ASSEMBLY>) {
	chomp;
	if (/>(\S+)/) {$head = $1}
	else {$assembly_contig{$head} .= $_}
}

while (<MINIMAP>) {
	chomp;
	my @tmp = split /\t/,$_;
	my @low = split /[:-]/,$tmp[0];
	my $contig = $tmp[5];
	if ((($tmp[3]-$tmp[2])/($low[2]-$low[1]) >= 0.90)and($low[0] eq $contig)) {
		if (abs($tmp[2]+$low[1]-$tmp[7]) <= 100000) {
			push @{$filter{$contig}},[$tmp[7],$tmp[8],$tmp[2]+$low[1]-1,$tmp[3]+$low[1]-1];
		}
	}
}

foreach my $i (sort keys %UL_info) {
#	print $i,"\n";
	@{$filter{$i}} = sort {$a->[2] <=> $b->[2]} @{$filter{$i}};
	foreach my $j (@{$filter{$i}}){
		my @tmp = @$j;
		push @{$final{$i}},[$tmp[0],$tmp[1],$tmp[2],$tmp[3]];
	}
}

foreach my $i (sort keys %UL_info) {
	print $i ,"\n";
	my $ref_seq = $assembly_contig{$i};
	if (! exists $final{$i}) {
		print OUT ">$i\n",$ref_seq,"\n";
		next;
	}
	foreach my $j (reverse @{$final{$i}}){
		my @hit = @$j;
		my $replace_seq = substr($ngs_contig{$i},$hit[0],$hit[1]-$hit[0]);
		print join("\t",@hit),"\n";
		substr($ref_seq,$hit[2],$hit[3]-$hit[2]) = $replace_seq;
	}
	print OUT ">$i\n",$ref_seq,"\n";
}

sub small_letter {
	my $string = shift;
	$string =~ tr/A-Z/a-z/;
	return $string;
}