print "##gff-version 3\n";
open(IN,"<sample_mydb_pasa2.assemblies.fasta.transdecoder.genome.gff3") or die();
my $head = "";
my $score = 0;
my $parent = "";
my $number = 0;
my $number2 = 0;
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[2] eq "gene") {
		$tmp[1] = "est2genome";
		my $string = $tmp[8];
		my $scaffold = $tmp[0];
		$string =~ s/ID=GENE.asmbl_\d+~~asmbl_/ID=$scaffold:hit:/gi;
		$string =~ s/\.p/\./gi;
		$tmp[8] = $string;
		$tmp[2] = "expressed_sequence_match";
		print join("\t",@tmp),"\n";
	}
	if ($tmp[2] eq "CDS") {
		$tmp[1] = "est2genome";
		my $string = $tmp[8];
		my $scaffold = $tmp[0];
		$string =~ s/ID=cds.asmbl_/ID=$scaffold:hsp:/gi;
		$string =~ s/Parent=asmbl_/Parent=$scaffold:hit:/gi;
		$string =~ s/\.p/\./gi;
		$tmp[8] = $string;
		$tmp[2] = "match_part";
		print join("\t",@tmp),"\n";
	}
}