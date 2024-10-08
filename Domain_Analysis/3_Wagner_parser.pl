my %order = ("Physcomitrium" => 1,
			"Sphagnum" => 2,
			"Marchantia" => 3,
			"Anthoceros" => 4,
			"Arabidopsis" => 5,
			"Oryza" => 6,
			"Cycas" => 7,
			"Adiantum" => 8,
			"Zygnema" => 9,
			"Mesotaenium" => 10,
			"Penium" => 11,
			"Spirogloea" => 12,
			"Coleochaete" => 13,
			"Chara" => 14,
			"Klebsormidium" => 15,
			"Chlorokybus" => 16,
			"Mesostigma" => 17,
			"Volvox" => 18,
			"Chlamydomonas" => 19,
			"Ulva" => 20,
			"1" => 21,
			"2" => 22,
			"3" => 23,
			"4" => 24,
			"5" => 25,
			"6" => 26,
			"7" => 27,
			"8" => 28,
			"9" => 29,
			"10" => 30,
			"11" => 31,
			"12" => 32,
			"13" => 33,
			"14" => 34,
			"15" => 35,
			"16" => 36,
			"17" => 37,
			"18" => 38);

my %ancestor = ("Physcomitrium" => "1",
			"Sphagnum" => "1",
			"Marchantia" => "2",
			"Anthoceros" => "3",
			"Arabidopsis" => "4",
			"Oryza" => "4",
			"Cycas" => "5",
			"Adiantum" => "6",
			"Zygnema" => "8",
			"Mesotaenium" => "8",
			"Penium" => "9",
			"Spirogloea" => "10",
			"Coleochaete" => "12",
			"Chara" => "13",
			"Klebsormidium" => "14",
			"Chlorokybus" => "15",
			"Mesostigma" => "15",
			"Volvox" => "17",
			"Chlamydomonas" => "17",
			"Ulva" => "18",
			"1" => "2",
			"2" => "3",
			"3" => "7",
			"4" => "5",
			"5" => "6",
			"6" => "7",
			"7" => "11",
			"8" => "9",
			"9" => "10",
			"10" => "11",
			"11" => "12",
			"12" => "13",
			"13" => "14",
			"14" => "16",
			"15" => "16",
			"16" => "19",
			"17" => "18",
			"18" => "19");

my %gain = ();
my %loss = ();
open (IN,"<Domain_presence.3sp_shared.Wagner") or die();
while (<IN>) {
	chomp;
	my @tmp = split /\s+/;
	my $family = $tmp[0];
	foreach my $i (sort keys %order){
		my $node = $tmp[$order{$i}];
		my $ancestor = $tmp[$order{$ancestor{$i}}];
		if ($node > 0 and $ancestor eq 0) {push @{$gain{$i}},$family}
		elsif ($node eq 0 and $ancestor > 0) {push @{$loss{$i}},$family}
	}
}

foreach my $i (sort keys %order) {
	print $i,"\tGain\t",join(", ",@{$gain{$i}}),"\n";
	print $i,"\tLoss\t",join(", ",@{$loss{$i}}),"\n";
}