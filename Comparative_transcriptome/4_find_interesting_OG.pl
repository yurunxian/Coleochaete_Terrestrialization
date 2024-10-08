open(IN,"<$ARGV[0].Stress.OG.list") or die();

my $stress = $ARGV[1];
my @algae1 = ("Mesostigma","Coleochaete");
my @algae2 = ("Penium","Mesotaenium","Zygnema");
my @land = ("Marchantia","Physcomitrium","Arabidopsis");

my %OG_land = ();
my %OG_algae1 = ();
my %OG_algae2 = ();
my %OG = ();
my %OG_sp = ();

while (<IN>) {
	chomp;
	my @tmp = split /\t/;
	if ($tmp[0] !~ /$stress/) {next}
	my $species = "";
	if ($tmp[0] =~ /^(\S+?)\_/) {$species = $1}
	for (my $i = 1; $i < @tmp; $i++) {$OG_sp{$tmp[$i]}++}
	if (grep {$tmp[0] =~ $_} @algae1) {
		for (my $i = 1; $i < @tmp; $i++) {$OG_algae1{$tmp[$i]}++}
	}
	if (grep {$tmp[0] =~ $_} @algae2) {
		for (my $i = 1; $i < @tmp; $i++) {$OG_algae2{$tmp[$i]}++}
	}
	if (grep {$tmp[0] =~ $_} @land) {
		for (my $i = 1; $i < @tmp; $i++) {$OG_land{$tmp[$i]}++}
	}
	for (my $i = 1; $i < @tmp; $i++) {$OG{$tmp[$i]}++}
}

print "Orthogroup\tAlgae1\tAlgae2\tLand\n";
foreach my $i (sort {$OG{$b} <=> $OG{$a}} keys %OG) {
	if (!$OG_algae1{$i}) {$OG_algae1{$i} = 0}
	if (!$OG_algae2{$i}) {$OG_algae2{$i} = 0}
	if (!$OG_land{$i}) {$OG_land{$i} = 0}
	if ($OG_algae1{$i} > 0 or $OG_algae2{$i} > 0 or $OG_land{$i} > 0) {
		print $i,"\t",$OG_algae1{$i},"\t",$OG_algae2{$i},"\t",$OG_land{$i},"\n";
	}
}