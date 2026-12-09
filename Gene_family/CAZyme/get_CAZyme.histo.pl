use strict;

my @Coleochaete = ("UTEX_2790","ACOI-2635","SAG_32.97","ACOI-2634","ACOI-2636","UTEX_1291","SAG_3.91","UTEX_2785","NIES-3719","Coleochaete","UTEX_610","UTEX_2784","UTEX_2567","LB422","SAG_N2022.005","SAG_50.90","ACOI-1602","ACOI-45","NIES-4262","ACOI-1849","SAG_N2022.004","SAG_3.90","SAG_110.80");

my %all = ();
my %all_SP = ();
my %tmhmm = ();
my %target = ();
my %fasta = ();
my $head = "";
my %PCWDE = ();
my %signal = ();

open(PCWDE,"<PCWDE.txt");
while (<PCWDE>) {
	if (/(\S+)/) {$PCWDE{$1}++}
}

open(FAS,"<all.fasta");
while (<FAS>) {
	chomp;
	if (/>(\S+)/) {$head = $1} else {$fasta{$head} .= $_}
}

open(TMHMM,"<all.tmhmm.TMhelix");
while (<TMHMM>) {
	chomp;
	my @tmp = split /\s+/,$_;
	if (exists $fasta{$tmp[0]}) {
		substr($fasta{$tmp[0]},$tmp[3]-1,($tmp[4]-$tmp[3]+1)) = "0" x ($tmp[4]-$tmp[3]+1);
	}
}

open(TARGETP,"<PCWDE.targetP.tsv");
while (<TARGETP>) {
	chomp;
	my @tmp = split /\t/,$_;
#	if ($tmp[1] eq "SP") {$target{$tmp[0]}++}
	if ($tmp[1] eq "SP" and $_ =~ /CS pos:\s+(\S+)-(\S+)\./) {if (substr($fasta{$tmp[0]},$1-1,$2-$1+1) !~ /0/) {$target{$tmp[0]}++}}
}

open(SIGNAL,"<PCWDE.signalP.tsv");
while (<SIGNAL>) {
	chomp;
	my @tmp = split /\s+/,$_;
#	if ($tmp[1] eq "SP" and ! exists $tmhmm{$tmp[0]}) {$signal{$tmp[0]}++}
#	if ($tmp[1] eq "SP") {$signal{$tmp[0]}++}
	if ($tmp[1] eq "SP" and $_ =~ /CS pos: (\S+)-(\S+)\./) {if (substr($fasta{$tmp[0]},$1-1,$2-$1+1) !~ /0/) {$signal{$tmp[0]}++}}
}

foreach my $sp (@Coleochaete) {
	open(IN,"<./output_0.7/$sp/overview.tsv");
	while (<IN>) {
		chomp;
		my @tmp = split /\t/,$_;
		if (/#/) {next}
		if ($tmp[2] ne "-") {
			my $PCWDE = 0;
			foreach my $i (split /\+/,$tmp[2]) {
				my $family = "";
				if ($i =~ /(\S+)\(/) {$family = $1}
				$family =~ s/_\d+//gi;
				if (exists $PCWDE{$family}) {$PCWDE++}
			}
#			foreach my $i (split /\|/,$tmp[2]) {
#				$i =~ s/_\d+//gi;
#				if (exists $PCWDE{$i}) {$PCWDE++}
#			}
#			if ($PCWDE eq 0) {next}
			if (exists $signal{$tmp[0]} and exists $target{$tmp[0]}) {
				$all_SP{$sp}{$tmp[0]}++;
			}
			$all{$sp}{$tmp[0]}++;
		}
	}
}

#print "Gene\t",join("\t",@Coleochaete),"\n";
foreach my $sp (@Coleochaete) {
	print $sp;
	if (exists $all{$sp}) {print "\t",scalar keys %{$all{$sp}},"\t",scalar keys %{$all_SP{$sp}}} else {print "\t"}
	#if (exists $all{$sp}) {print "\t",join(", ",sort keys %{$all_SP{$sp}})} else {print "\t"}
	print "\n";
}
