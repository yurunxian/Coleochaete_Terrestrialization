open(FAS,"<Coleochaete.genome.v4.fasta") or die();
my %fasta = ();
my @fasta = ();
my $head = "";
while (<FAS>) {
	chomp;
	if (/>(\S+)/) {$head = $1;push @fasta,$1}
	else {$fasta{$head} .= $_}
}
my %type = ();
open(IN,"<ref.m.bed") or die();
my %methylation = ();
while (<IN>) {
	chomp;
	my @tmp = split /\s+/,$_;
	if ($tmp[9] >= 30) {
		my $string = "";
		if ($tmp[5] eq "-") {$string = revcom(substr($fasta{$tmp[0]},$tmp[1]-2,3))}
		else {
			$string = substr($fasta{$tmp[0]},$tmp[1],3);
		}
		$methylation{$tmp[0]}{$tmp[1]} = get_methylaton_type($string);
#		print $tmp[0],"\t",$tmp[1]+1,"\t",$tmp[2]+1,"\t",get_methylaton_type($string),"\n";
#		$type{get_methylaton_type($string)}++;
	}
}
#print "CG\t",$type{"CG"},"\n";
#print "CHG\t",$type{"CHG"},"\n";
#print "CHH\t",$type{"CHH"},"\n";

foreach my $i (@fasta){
	foreach my $j (sort {$a <=> $b} keys %{$methylation{$i}}) {
		print $i,"\t",$j,"\t",$j+1,"\t",$methylation{$i}{$j},"\n";
	}
}

sub get_methylaton_type {
	my $string = shift;
	if ($string =~ /^CG/i) {return "CG"}
	elsif ($string =~ /^C[ATC]G/i) {return "CHG"}
	else {return "CHH"}
}

sub revcom {
	my $string = shift;
	my $revcom=reverse($string);
	$revcom =~ tr/ACGTacgt/TGCAtgca/;
	return $revcom;
}