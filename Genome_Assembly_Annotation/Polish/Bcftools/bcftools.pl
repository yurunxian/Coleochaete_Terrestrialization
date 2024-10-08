open(IN,"<Coleochaete.genome.fasta") or die();
open(VCF,"<snp.vcf") or die();
open(OUT,">Coleochaete.genome.v2.fasta") or die();
my $head = "";
my %fasta = ();
my @fasta = ();
my %vcf = ();
while (<IN>) {
	chomp;
	if (/>(\S+)/) {$head = $1;push @fasta,$1}
	else {$fasta{$head} .= $_}
}
while (<VCF>) {
	chomp;
	if (not /Scaffold_/) {next}
	my @tmp = split /\t/,$_;
	if (length $tmp[3] <= 5 and length $tmp[4] <= 5) {
		if (abs(length($tmp[4])-length($tmp[3])) <= 2) {
			$vcf{$tmp[0]}{$tmp[1]} = lower_letter($tmp[3])."-".upper_letter($tmp[4]);
#			print $tmp[0],"\t",$tmp[1],"\t",$vcf{$tmp[0]}{$tmp[1]},"\n";
		}
	}
}

foreach my $i (@fasta) {
	print $i,"\t";
	foreach my $j (sort {$b <=> $a} keys %{$vcf{$i}}) {
#		print $i,"\t",$j,"\t",$vcf{$i}{$j},"\n";
		my @tmp = split "-",$vcf{$i}{$j};
		my $string = substr($fasta{$i},$j-1,length($tmp[0]));
		if ($string =~ /[A-Z]/) {next}
		else {substr($fasta{$i},$j-1,length($tmp[0])) = $tmp[1]}
#		print upper_letter($tmp[0]),"\t",$string,"\n";
	}
#	my @tmp = $fasta{$i} =~ /[a-z]/g;
#	print scalar @tmp,"\n";
	print OUT ">$i\n",upper_letter($fasta{$i}),"\n";

}

sub upper_letter {
	my $string = shift;
	$string =~ tr/a-z/A-Z/;
	return $string;
}

sub lower_letter {
	my $string = shift;
	$string =~ tr/A-Z/a-z/;
	return $string;
}