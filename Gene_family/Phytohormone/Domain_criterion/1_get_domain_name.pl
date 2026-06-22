use strict;

open(IN,"<../Domain_Analysis/database/Pfam/Pfam-A.hmm");
my $head = "";

while (<IN>) {
	chomp;
	if (/^NAME\s+(\S+)/) {$head = $1}
	if (/^ACC\s+(\S+)/) {print $1,"\t",$head,"\n"}
}