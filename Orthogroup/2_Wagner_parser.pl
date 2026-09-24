use strict;

my %ancestor = ("Physcomitrium" => "7",
			"Sphagnum" => "7",
			"Marchantia" => "8",
			"Anthoceros" => "9",
			"Arabidopsis" => "10",
			"Oryza" => "10",
			"Cycas" => "11",
			"Adiantum" => "12",
			"Zygnema" => "4",
			"Mesotaenium" => "4",
			"Penium" => "5",
			"Spirogloea" => "6",
			"Coleochaete" => "15",
			"Chara" => "16",
			"Klebsormidium" => "17",
			"Chlorokybus" => "3",
			"Mesostigma" => "3",
			"Volvox" => "1",
			"Chlamydomonas" => "1",
			"Ulva" => "2",
			"1" => "2",
			"2" => "19",
			"3" => "18",
			"4" => "5",
			"5" => "6",
			"6" => "14",
			"7" => "8",
			"8" => "9",
			"9" => "13",
			"10" => "11",
			"11" => "12",
			"12" => "13",
			"13" => "14",
			"14" => "15",
			"15" => "16",
			"16" => "17",
			"17" => "18",
			"18" => "19");
my %node = ("Physcomitrium" => "Physcomitrium",
			"Sphagnum" => "Sphagnum",
			"Marchantia" => "Marchantia",
			"Anthoceros" => "Anthoceros",
			"Arabidopsis" => "Arabidopsis",
			"Oryza" => "Oryza",
			"Cycas" => "Cycas",
			"Adiantum" => "Adiantum",
			"Zygnema" => "Zygnema",
			"Mesotaenium" => "Mesotaenium",
			"Penium" => "Penium",
			"Spirogloea" => "Spirogloea",
			"Coleochaete" => "Coleochaete",
			"Chara" => "Chara",
			"Klebsormidium" => "Klebsormidium",
			"Chlorokybus" => "Chlorokybus",
			"Mesostigma" => "Mesostigma",
			"Volvox" => "Volvox",
			"Chlamydomonas" => "Chlamydomonas",
			"Ulva" => "Ulva",
			"1" => "node18",
			"2" => "node17",
			"3" => "node16",
			"4" => "node15",
			"5" => "node14",
			"6" => "node13",
			"7" => "node9",
			"8" => "node8",
			"9" => "node7",
			"10" => "node12",
			"11" => "node11",
			"12" => "node10",
			"13" => "node6",
			"14" => "node5",
			"15" => "node4",
			"16" => "node3",
			"17" => "node2",
			"18" => "node1");

my @node = ("node1", "node2", "node3", "node4", "node5", "node6", "node7", "node8", "node9", "node10", "node11", "node12", "node13", "node14", "node15", "node16", "node17", "node18", "Ulva", "Volvox", "Chlamydomonas", "Chlorokybus", "Mesostigma", "Klebsormidium", "Chara", "Coleochaete", "Spirogloea", "Penium", "Mesotaenium", "Zygnema", "Anthoceros", "Marchantia", "Sphagnum", "Physcomitrium", "Adiantum", "Cycas", "Oryza", "Arabidopsis");
my @order = ();
my %result = ();

open (IN,"<Wagner.3sp.Coleochaetophyceae.txt") or die();
while (<IN>) {
	$_ =~ s/[\r\n]+//gi;
	my @tmp = split /\s+/;
	if ($tmp[0] eq "Orthogroup") {@order = @tmp}
	else {
		my %tmp = ();
		my $OG = $tmp[0];
		for (my $i = 1; $i < @tmp; $i++) {$tmp{$order[$i]} = $tmp[$i]}
		foreach my $i (sort keys %ancestor) {
			$result{$OG}{$node{$i}} = "-";
			my $node = $tmp{$i};
			my $ancestor = $tmp{$ancestor{$i}};
			if ($node > 0 and $ancestor eq 0) {$result{$OG}{$node{$i}} = "Gain"}
			elsif ($node eq 0 and $ancestor > 0) {$result{$OG}{$node{$i}} = "Loss"}
		}
	}
}

print "Orthogroup\t",join("\t",@node),"\n";
foreach my $OG (sort keys %result) {
	print $OG;
	foreach my $node (@node) {print "\t$result{$OG}{$node}"}
	print "\n";
}