use strict;

open (GENE,"<gene.bed") or die();
open (GENOME,"<Coleochaete.fasta") or die();

my $flanking = 3000;
my $head = "";
my %fasta = ();
my %length = ();

while (<GENOME>) {
	chomp;
	if (/>(\S+)/) {$head = $1}
	else {$fasta{$head} .= $_; $length{$head} += length($_)}
}

while (<GENE>) {
	chomp;
	my @tmp = split /\t/,$_;
	my $string = substr($fasta{$tmp[0]},$tmp[1]-1,$tmp[2]-$tmp[1]+1);
	my $upstream = "";
	my $downstream = "";
	if ($tmp[1] <= $flanking) {$upstream = ("N" x $tmp[1]-$flanking+1). substr($fasta{$tmp[0]},0,$tmp[1]-1)}
	else {$upstream = substr($fasta{$tmp[0]},$tmp[1]-$flanking-1,$flanking)}
	if ($length{$tmp[0]} - $tmp[2] < $flanking) {$downstream = substr($fasta{$tmp[0]},$tmp[2],$length{$tmp[0]}-$tmp[2]) . ("N" x $flanking-($length{$tmp[0]}+$tmp[2]))}
	else {$downstream = substr($fasta{$tmp[0]},$tmp[2],$flanking)}
	print ">",$tmp[4],"\n";
	if ($tmp[]) {
		# body...
	}
}