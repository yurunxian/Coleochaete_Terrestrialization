use Bio::TreeIO;
use Modern::Perl;
use IO::All;
use Data::Dumper;
use Array::Utils qw(:all);
use List::Util qw(min max);
use List::MoreUtils qw(:all);
use Getopt::Long;

my @order = ("Ulva","Volvox","Chlamydomonas","Chlorokybus","Mesostigma","Klebsormidium","Chara","Coleochaete","Mesotaenium",
	"Spirogloea","Penium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my %clade = ("Ulva"=>1,"Volvox"=>1,"Chlamydomonas"=>1,"Chlorokybus"=>2,"Mesostigma"=>2,"Klebsormidium"=>3,"Chara"=>4,
	"Coleochaete"=>5,"Mesotaenium"=>6,"Spirogloea"=>6,"Penium"=>6,"Zygnema"=>6,"Marchantia"=>7,"Physcomitrium"=>7,"Sphagnum"=>7,
	"Anthoceros"=>7,"Adiantum"=>7,"Cycas"=>7,"Oryza"=>7,"Arabidopsis"=>7);

my @land_plant = ();
my %land_plant = ();
my @Zygnematophyceae = ();
my %Zygnematophyceae = ();
my @Zygnematophyceae_land_plant = ();
my %Zygnematophyceae_land_plant = ();
my @Coleochaetophyceae_land_plant = ();
my %Coleochaetophyceae_land_plant = ();
my @Charophyceae_land_plant = ();
my %Charophyceae_land_plant = ();
my @Coleochaetophyceae_Zygnematophyceae_land_plant = ();
my %Coleochaetophyceae_Zygnematophyceae_land_plant = ();
my @Charophyceae_Zygnematophyceae_land_plant = ();
my %Charophyceae_Zygnematophyceae_land_plant = ();
my @Charophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant = ();
my %Charophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant = ();
my @Klebsormidiophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant = ();
my %Klebsormidiophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant = ();
my %summary = ();

foreach my $i (glob './tree_root/*') {
	my $OG = "";
	if ($i =~ /(OG\S+?)\./) {$OG = $1}
#	print $OG,"\n";
	my $treeio = Bio::TreeIO->new(-format => 'newick', -file => $i, -internal_node_id => 'bootstrap');
	my $tree = $treeio->next_tree;

	#land_plant
	my $BS = monophyletic_support($OG,7,$tree);
	if ($BS ne "NA") {push @land_plant,$OG; push @{$land_plant{confidence($BS)}},$OG; $summary{$OG}{"land"} = $BS}

	#Zygnematophyceae
	$BS = monophyletic_support($OG,6,$tree);
	if ($BS ne "NA") {push @Zygnematophyceae,$OG; push @{$Zygnematophyceae{confidence($BS)}},$OG; $summary{$OG}{"Z"} = $BS}
}

foreach my $i (sort keys %land_plant) {
	print $i,"\t",scalar(@{$land_plant{$i}}),"\t",scalar(@{$Zygnematophyceae{$i}}),"\n";
}

my @intersect = intersect(@land_plant,@Zygnematophyceae);
foreach my $OG (@land_plant) {
	my $treeio = Bio::TreeIO->new(-format => 'newick', -file => "./tree_root/$OG.root.tree", -internal_node_id => 'bootstrap');
	my $tree = $treeio->next_tree;

	#Zygnematophyceae_land_plant
	my $BS = monophyletic_support($OG,"6+7",$tree);
	if ($BS ne "NA") {push @Zygnematophyceae_land_plant,$OG; push @{$Zygnematophyceae_land_plant{confidence($BS)}},$OG; $summary{$OG}{"ZL"} = $BS}

	#Coleochaetophyceae_land_plant
	$BS = monophyletic_support($OG,"5+7",$tree);
	if ($BS ne "NA") {push @Coleochaetophyceae_land_plant,$OG; push @{$Coleochaetophyceae_land_plant{confidence($BS)}},$OG; $summary{$OG}{"CL"} = $BS}

	#Charophyceae_land_plant
	$BS = monophyletic_support($OG,"4+7",$tree);
	if ($BS ne "NA") {push @Charophyceae_land_plant,$OG; push @{$Charophyceae_land_plant{confidence($BS)}},$OG; $summary{$OG}{"ChL"} = $BS}
}

foreach my $i (sort keys %Zygnematophyceae_land_plant) {
	print $i,"\t",scalar(@{$Zygnematophyceae_land_plant{$i}}),"\t",scalar(@{$Coleochaetophyceae_land_plant{$i}}),"\t",scalar(@{$Charophyceae_land_plant{$i}}),"\n";
}

foreach my $OG (@Zygnematophyceae_land_plant) {
	my $treeio = Bio::TreeIO->new(-format => 'newick', -file => "./tree_root/$OG.root.tree", -internal_node_id => 'bootstrap');
	my $tree = $treeio->next_tree;

	#Coleochaetophyceae+Zygnematophyceae_land_plant
	my $BS = monophyletic_support($OG,"5+6+7",$tree);
	if ($BS ne "NA") {push @Coleochaetophyceae_Zygnematophyceae_land_plant,$OG; push @{$Coleochaetophyceae_Zygnematophyceae_land_plant{confidence($BS)}},$OG; $summary{$OG}{"CZL"} = $BS}

	#Charophyceae+Zygnematophyceae_land_plant
	$BS = monophyletic_support($OG,"4+6+7",$tree);
	if ($BS ne "NA") {push @Charophyceae_Zygnematophyceae_land_plant,$OG; push @{$Charophyceae_Zygnematophyceae_land_plant{confidence($BS)}},$OG; $summary{$OG}{"ChZL"} = $BS}
}

foreach my $i (sort keys %land_plant) {
	if (! exists $Coleochaetophyceae_Zygnematophyceae_land_plant{$i}) {@{$Coleochaetophyceae_Zygnematophyceae_land_plant{$i}} = ()}
	if (! exists $Charophyceae_Zygnematophyceae_land_plant{$i}) {@{$Charophyceae_Zygnematophyceae_land_plant{$i}} = ()}
	print $i,"\t",scalar(@{$Coleochaetophyceae_Zygnematophyceae_land_plant{$i}}),"\t",scalar(@{$Charophyceae_Zygnematophyceae_land_plant{$i}}),"\n";
}

foreach my $OG (@Coleochaetophyceae_Zygnematophyceae_land_plant) {
	my $treeio = Bio::TreeIO->new(-format => 'newick', -file => "./tree_root/$OG.root.tree", -internal_node_id => 'bootstrap');
	my $tree = $treeio->next_tree;

	#Charophyceae+Coleochaetophyceae+Zygnematophyceae_land_plant
	my $BS = monophyletic_support($OG,"4+5+6+7",$tree);
	if ($BS ne "NA") {push @Charophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant,$OG; push @{$Charophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant{confidence($BS)}},$OG; $summary{$OG}{"CCZL"} = $BS}

	#Klebsormidiophyceae+Coleochaetophyceae+Zygnematophyceae_land_plant
	$BS = monophyletic_support($OG,"3+5+6+7",$tree);
	if ($BS ne "NA") {push @Klebsormidiophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant,$OG; push @{$Klebsormidiophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant{confidence($BS)}},$OG; $summary{$OG}{"KCZL"} = $BS}
}

foreach my $i (sort keys %land_plant) {
	if (! exists $Charophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant{$i}) {@{$Charophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant{$i}} = ()}
	if (! exists $Klebsormidiophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant{$i}) {@{$Klebsormidiophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant{$i}} = ()}
	print $i,"\t",scalar(@{$Charophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant{$i}}),"\t",scalar(@{$Klebsormidiophyceae_Coleochaetophyceae_Zygnematophyceae_land_plant{$i}}),"\n";
}

foreach my $i (sort keys %summary) {
	if (! exists $summary{$i}{"land"}) {next}
	if (! exists $summary{$i}{"Z"}) {$summary{$i}{"Z"} = ""}
	if (! exists $summary{$i}{"ZL"}) {$summary{$i}{"ZL"} = ""}
	if (! exists $summary{$i}{"CL"}) {$summary{$i}{"CL"} = ""}
	if (! exists $summary{$i}{"ChL"}) {$summary{$i}{"ChL"} = ""}
	if (! exists $summary{$i}{"CZL"}) {$summary{$i}{"CZL"} = ""}
	if (! exists $summary{$i}{"ChZL"}) {$summary{$i}{"ChZL"} = ""}
	if (! exists $summary{$i}{"KCZL"}) {$summary{$i}{"KCZL"} = ""}
	if (! exists $summary{$i}{"CCZL"}) {$summary{$i}{"CCZL"} = ""}
	print "$i\t",$summary{$i}{"land"},"\t",$summary{$i}{"Z"},"\t",$summary{$i}{"ZL"},"\t",$summary{$i}{"CL"},"\t",$summary{$i}{"ChL"},"\t",$summary{$i}{"CZL"},"\t",$summary{$i}{"ChZL"},"\t",$summary{$i}{"CCZL"},"\t",$summary{$i}{"KCZL"},"\n";
}

sub monophyletic_support {
	my ($OG,$input,$tree) = @_;
	my $count = 0;
	my $BS_support = "NA";
	my %mono = ();
	my @gene = ();
	my %check = ();
#	print $OG,"\t",$input,"\n";
	foreach my $i (split /\+/,$input) {$mono{$i}++}
	foreach my $node ($tree->get_leaf_nodes) {if (exists $mono{$clade{$node->id}}) {push @gene,$node; $check{$clade{$node->id}}++}}
	if (scalar keys %check ne scalar keys %mono) {return "NA"}
	if (scalar @gene eq 0) {return "NA"}
	elsif (scalar @gene eq 1) {return "100"}
	else {
		my $lca = $tree->get_lca(-nodes => \@gene);
		foreach my $node ($lca->get_all_Descendents) {if ($node->id and ! exists $mono{$clade{$node->id}}) {$count++}}
		if ($count eq 0) {$BS_support = $lca->bootstrap}
		#print $OG,"\t",$BS_support,"\n";
		return $BS_support;
	}
}

sub confidence {
	my $num = shift;
	my $confidence = "";
	if ($num < 25) {$confidence = "0-25"}
	elsif ($num < 50) {$confidence = "25-50"}
	elsif ($num < 75) {$confidence = "50-75"}
	else {$confidence = "75-100"}
	return $confidence;
}