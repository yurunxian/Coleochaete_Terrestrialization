use Bio::TreeIO;
use Modern::Perl;
use IO::All;
use Data::Dumper;
use Array::Utils qw(:all);
use List::MoreUtils qw(:all);
use Getopt::Long;

my $dir = "/data/yurx/work/Terrestrialization_new/Orthogroup/tree_1.3";
my $bootstrap_threshold = 50;
my $orthogroup = $ARGV[0];
my @order = ("Ulva","Volvox","Chlamydomonas","Chlorokybus","Mesostigma","Klebsormidium","Chara","Coleochaete","Mesotaenium",
	"Spirogloea","Penium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my %clade = ("Ulva"=>1,"Volvox"=>1,"Chlamydomonas"=>1,"Chlorokybus"=>2,"Mesostigma"=>2,"Klebsormidium"=>3,"Chara"=>4,
	"Coleochaete"=>5,"Mesotaenium"=>6,"Spirogloea"=>6,"Penium"=>6,"Zygnema"=>6,"Marchantia"=>7,"Physcomitrium"=>7,"Sphagnum"=>7,
	"Anthoceros"=>7,"Adiantum"=>8,"Cycas"=>8,"Oryza"=>8,"Arabidopsis"=>8);

my $treeio = Bio::TreeIO->new(-format => 'newick',
			      -file => "$dir/$orthogroup/$orthogroup.trim.fas.raxml.support",
			      -internal_node_id => 'bootstrap');
my $tree = $treeio->next_tree;

#reroot the tree at a random leaf tip of the OUTTEST species
my @leaf_all = ();
my %leaf_id = ();
foreach my $node ($tree->get_leaf_nodes) {push @leaf_all,$node->id; $leaf_id{$node->id} = $node}
if (algae_and_land(\@leaf_all) eq 1 and potential_duplication(\@leaf_all) eq 0) {print join(", ",@leaf_all),"\n";exit}

foreach my $clade (@order){
	if (grep {$_ =~ /^$clade/} @leaf_all) {
		my @outgroup = grep {$_ =~ /^$clade/} @leaf_all;
		@outgroup = sort {$a cmp $b} @outgroup;
		$tree->reroot($leaf_id{$outgroup[0]});
		last;
	}
}

#get nodes with a >= "$bootstrap_threshold" bootstrap
my @confident_nodes = grep {(($_->bootstrap)and($_->bootstrap > $bootstrap_threshold))} $tree->get_nodes;

my %node_tips_number = ();
my %node_vector = ();
foreach my $node (@confident_nodes) {
	my @children = $node->get_all_Descendents;
	my $tips = get_tips($node);
#	print algae_and_land($tips) ,"\t",potential_duplication($tips),"\n";
	if (algae_and_land($tips) eq 1 and potential_duplication($tips) eq 0) {$node_tips_number{$node} = scalar @$tips; $node_vector{$node} = $node}
}

my @tips_order = sort {$node_tips_number{$a} <=> $node_tips_number{$b}} keys %node_tips_number;
for (my $i = 0; $i < @tips_order; $i++) {
	my $tips1 = get_tips($node_vector{$tips_order[$i]});
	my $intersect = 0;
#	if (scalar @tips_order eq 1) {
#		print join(", ",sort @$tips1),"\n";
#		last;
#	}
	for (my $j = $i+1; $j < @tips_order; $j++) {
		my $tips2 = get_tips($node_vector{$tips_order[$j]});
		my @intersect = intersect(@$tips1,@$tips2);
		if (scalar @intersect > 0) {$intersect++}
	}
	if ($intersect eq 0) {
		print join(", ",sort @$tips1),"\n";
	}
}

sub algae_and_land {
	my $tips = shift;
	my @tips = @$tips;
	my $algae = 0;
	my $land1 = 0;
	my $land2 = 0;
	my $Zygnema = 0;
	my $important = 0;
	foreach my $i (@tips) {
		my $sp = get_sp_name($i);
		if ($sp eq "Marchantia" or $sp eq "Physcomitrium" or $sp eq "Arabidopsis" or $sp eq "Adiantum") {$important++}
		if ($clade{$sp} eq 7) {$land1++}
		elsif ($clade{$sp} eq 8) {$land2++}
		elsif ($clade{$sp} eq 6) {$Zygnema++}
		elsif ($clade{$sp} > 1) {$algae++}
	}
	if ($algae >= 2 and $Zygnema >= 2 and $important >= 3) {return 1}
	else {return 0}
}

sub get_tips {
	my $node = shift;
	my @tips = $node->get_all_Descendents;
	my @output = ();
	for (@tips) {if ($_->id) {push @output,$_->id}}
	return \@output;
}

sub get_sp_name {
	my $gene = shift;
	if ($gene =~ /^(\S+?)\_/) {return $1}
}

sub potential_duplication {
	my $tips = shift;
	my @tips = @$tips;
	my %species = ();
	my $sum = 0;
	foreach my $i (@tips) {
		my $sp = get_sp_name($i);
		if ($clade{$sp} > 1) {$species{$sp}++}
		
	}
	foreach my $sp (sort keys %species) {
		if ($species{$sp} >= 2) {$sum += 2}
		else {$sum += $species{$sp}}
	}
	if ($sum/scalar keys %species > 1.3) {return 1}
	else {return 0}
}