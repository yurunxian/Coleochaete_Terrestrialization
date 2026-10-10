use Array::Utils qw(:all);

my @order = ("Ulva","Volvox","Chlamydomonas","Chlorokybus","Mesostigma","Klebsormidium","Chara","Coleochaete","Mesotaenium",
	"Spirogloea","Penium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my @order_OG = ("Adiantum","Anthoceros","Arabidopsis","Chara","Chlamydomonas","Chlorokybus","Coleochaete","Cycas","Klebsormidium","Marchantia","Mesostigma","Mesotaenium","Oryza","Penium","Physcomitrium","Sphagnum","Spirogloea","Ulva","Volvox","Zygnema");
my %TAPscan = ();
my %gene2OG = ();

open (LIST,">all_TF_list.tsv");

foreach my $sp (@order) {
	open(IN,"<TF_list/$sp.family_classifications.txt")or die();
	while (<IN>) {
		chomp;
		if (/family statistics for/) {next}
		my @tmp = split /;/,$_;
		push @{$TAPscan{$tmp[1]}{$sp}}, $tmp[0];
	}
}

open(IN,"<Orthogroups.Coleochaete.tsv") or die();
my %orthogroup = ();
while (<IN>) {
	$_ =~ s/[\r\n]+//gi;
	if (/Arabidopsis/) {next}
	my @tmp = split /\t/,$_;
	for (my $i = 1; $i < @tmp; $i++) {
		my @gene = split /, /,$tmp[$i];
		@{$orthogroup{$tmp[0]}{$order_OG[$i-1]}} = @gene;
		foreach my $j (@gene) {$gene2OG{$j} = $tmp[0]}
	}
}

foreach my $TF (sort keys %TAPscan) {
	if ($TF eq "0_no_family_found") {next}
	if (scalar keys %{$TAPscan{$TF}} <= 2) {next}
	my %OG = ();
	my @OG = ();
	foreach my $sp (sort keys %{$TAPscan{$TF}}) {
		foreach my $gene (sort @{$TAPscan{$TF}{$sp}}) {if (exists $gene2OG{$gene}) {$OG{$gene2OG{$gene}}++}}
	}
	foreach my $OG (sort keys %OG){
		if (scalar keys %{$orthogroup{$OG}} <= 2) {next}
		print $TF,"\t",$OG;
		my @all_TF_list = ();
		my ($TF_all,$sp_all) = (0,0);
		foreach my $sp (@order) {
			if (scalar @{$orthogroup{$OG}{$sp}} > 0) {
				$sp_all++;
				my @intersect = intersect(@{$TAPscan{$TF}{$sp}},@{$orthogroup{$OG}{$sp}});
				if (scalar @intersect eq 0) {print "\t0/",scalar @{$orthogroup{$OG}{$sp}}}
				else {$TF_all++; push @all_TF_list,@intersect; print "\t",scalar @intersect,"/",scalar @{$orthogroup{$OG}{$sp}}}
			}
			else {
#				@{$orthogroup{$OG}{$sp}} = ();
#				@{$TAPscan{$TF}{$sp}} = ();
				print "\t";
			}
		}
		print "\t$TF_all\t$sp_all\n";
		if ($TF_all >= 3) {
			foreach my $gene (@all_TF_list) {print LIST $TF,"\t",$OG,"\t",$gene,"\n"}
		}
	}
#	print $TF,"\t",join(", ",sort @OG),"\n";
}