use strict;

foreach my $i (glob './alignment/*') {
	if ($i =~ /(OG\S+)/) {
		my $OG = $1;
		if (! -s "./tree_root/$OG.root.tree") {
			system("java -jar ~/work/Amphorogynaceae/Tree_0414/Notung-3.0_24-beta.jar -g alignment/$OG/$OG.final.tree --speciestag prefix -s species.tree --root --treeoutput newick --nolosses --silent");
			system("sed -r \"s/n[0-9]+;/;/gi\" $OG.final.tree.root.0.nwk > ./tree_root/$OG.root.tree");
			system("rm $OG.final.tree.root.0.nwk");
		}
	}
}