my @stress = ("Cold","Drought","Heat","High_light");
my @group = ();

for (my $i = 0; $i <= 2; $i++) {
	for (my $j = 0; $j <= 2; $j++) {
		for (my $k = 0; $k <= 2; $k++) {
			push @group,$i.$j.$k;
		}
	}
}

my %result_up = ();
my %result_down = ();

foreach my $stress (@stress){
	open (IN,"Up.$stress.OG.txt") or die();
	while (<IN>) {
		chomp;
		my @tmp = split /\t/,$_;
		my ($one,$two,$three) = ($tmp[1],$tmp[2],$tmp[3]);
		if ($two > 2) {$two = 2}
		if ($three > 2) {$three = 2}
		$result_up{$stress}{$one.$two.$three}++;
	}
}

foreach my $stress (@stress){
	open (IN,"Down.$stress.OG.txt") or die();
	while (<IN>) {
		chomp;
		my @tmp = split /\t/,$_;
		my ($one,$two,$three) = ($tmp[1],$tmp[2],$tmp[3]);
		if ($two > 2) {$two = 2}
		if ($three > 2) {$three = 2}
		$result_down{$stress}{$one.$two.$three}++;
	}
}

print "Group\t",join("\t\t",@stress),"\n";
print "\tUp\tDown" x 4,"\n";
foreach my $group (@group){
	print $group;
	foreach my $stress (@stress){
		if (!exists $result_up{$stress}{$group}) {$result_up{$stress}{$group} = 0}
		if (!exists $result_down{$stress}{$group}) {$result_down{$stress}{$group} = 0}
		print "\t",$result_up{$stress}{$group},"\t",$result_down{$stress}{$group};
	}
	print "\n";
}