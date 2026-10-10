use strict;

open (OG,"<OG.list") or die();

while (<OG>) {
	if (/(\S+)/) {
		my $OG = $1;
		system("perl /data/yurx/work/Terrestrialization/Phylogeny/AfterPhylo.pl -average /data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3/$OG/$OG.trim.fas.raxml.support > tmp.tree.stat");
		open(IN,"<tmp.tree.stat") or die();
		my $score = 0;
		while (<IN>) {if (/Average score:\s+(\d+\.*\d+)\./) {$score = $1}}
		print $OG,"\t",$score,"\n";
	}
}