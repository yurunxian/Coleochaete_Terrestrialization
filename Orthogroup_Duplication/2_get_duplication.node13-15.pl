#!/usr/bin/env perl
use Bio::TreeIO;
use Modern::Perl;
use IO::All;
use Data::Dumper;
use Array::Utils qw(:all);
use List::MoreUtils qw(:all);
use Getopt::Long;

#define the parameters
my $bootstrap_threshold = 50;
my $lineage_number = 8;
my $force_land = "";
my $orthogroup = "";
my $shared = 1;
my $print_lineage = "";
my @Zygnema = ("Mesotaenium","Spirogloea","Penium","Zygnema");
my @order = ("Ulva","Volvox","Chlamydomonas","Chlorokybus","Mesostigma","Klebsormidium","Chara","Coleochaete",
	"Spirogloea","Penium","Mesotaenium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my %clade_Zygnema = ("Ulva"=>1,"Volvox"=>1,"Chlamydomonas"=>1,"Chlorokybus"=>2,"Mesostigma"=>2,"Klebsormidium"=>3,"Chara"=>4,
	"Coleochaete"=>5,"Spirogloea"=>6,"Penium"=>7,"Mesotaenium"=>8,"Zygnema"=>9,"Anthoceros"=>10,"Marchantia"=>10,"Physcomitrium"=>10,
	"Sphagnum"=>10,"Adiantum"=>11,"Cycas"=>11,"Oryza"=>11,"Arabidopsis"=>11);

GetOptions ("force_land" => \$force_land,
			"i=s" => \$orthogroup,
			"b=i" => \$bootstrap_threshold,
			"s=i" => \$shared,
			"print_lineage" => \$print_lineage);
if ($force_land eq 1) {$force_land = 1} else {$force_land = 0}
if ($print_lineage) {open (GENE,">>node13-15.lineage.$bootstrap_threshold.$shared.$force_land.txt")}
if ($orthogroup !~ /OG/) {die("Please specify orthogroup!")}
open (OUT,">>node13-15.duplication.$bootstrap_threshold.$shared.$force_land.txt");


#read the newick tree
if (! -e "./alignment_tree_file/$orthogroup.tree") {die($orthogroup,"\tno file\n")}
my $treeio = Bio::TreeIO->new(-format => 'newick',
			      -file => "./alignment_tree_file/$orthogroup.tree",
			      -internal_node_id => 'bootstrap');
my $tree = $treeio->next_tree;

#reroot the tree at a random leaf tip of the OUTTEST species
my @leaf_all = ();
my %leaf_id = ();
my $root_clade = 0;
foreach my $node ($tree->get_leaf_nodes) {push @leaf_all,$node->id; $leaf_id{$node->id} = $node}
foreach my $clade (@order){
	if (grep {$_ =~ /^$clade/} @leaf_all) {
		my @outgroup = grep {$_ =~ /^$clade/} @leaf_all;
		@outgroup = sort {$a cmp $b} @outgroup;
		$tree->reroot($leaf_id{$outgroup[0]});
#		say "Reroot the tree at ",$outgroup[0];
		$root_clade = $clade_Zygnema{get_sp_name($outgroup[0])};
		last;
	}
}

#get nodes with a >= "$bootstrap_threshold" bootstrap
my @confident_nodes = grep {(($_->bootstrap)and($_->bootstrap > $bootstrap_threshold))} $tree->get_nodes;

#main function
my %duplicated_gene = ();
my @duplication_result = ();
my %duplication_node = ();
for (my $i = 0; $i < $lineage_number+6-1; $i++) {$duplication_result[$i] = 0}
# Additional analysis for Zygnema-specific duplication
foreach my $node (@confident_nodes){
	#find confident nodes with at least four Descendents which include leaves from at least two clades
	if (Zygnema($node) > 0) {next}
	my @children = $node->get_all_Descendents;
	my ($clade_number_first,$min_clade_first) = get_clade_number_Zygnema($node);
	if (($min_clade_first <= $root_clade)or($clade_number_first < 2)) {next}
	my @confident_children = intersect(@confident_nodes,@children);
	my @new_confident_children = ();
	for (my $i = 0; $i < scalar @confident_children; $i++) {
		my ($clade_number,$min_clade) = get_clade_number_Zygnema($confident_children[$i]);
		#avoid paraphylic outgroup caused by the reroot processing
		if (($min_clade > $root_clade)and($clade_number >= 2)) {push @new_confident_children,$confident_children[$i]}
	}
	if (scalar @new_confident_children eq 0) {next}

	#find confident child nodes whose leaves share genes from at least one sp with any other leaves
	#find the node whose leaves contain the most ancient lineage
	my @duplication_result_tmp = ();
	for (my $i = 0; $i < $lineage_number+6-1; $i++) {$duplication_result_tmp[$i] = 0}
	my %duplicate_child_clade = ();
	foreach my $child (@new_confident_children) {
		my @child_Descendents = $child->get_all_Descendents;
		my @other_Descendents = array_minus(@children,@child_Descendents);
		my ($duplicate_clade,$earliest_clade,$shared_sp_number) = duplication_Zygnema(\@child_Descendents,\@other_Descendents);
#		print $duplicate_clade,"\t",$earliest_clade,"\t",$shared_sp_number,"\n";
		if ($shared_sp_number >= $shared and $duplicate_clade > $force_land) {
			$duplication_result_tmp[$earliest_clade]++;
			push @{$duplicate_child_clade{$earliest_clade}},$child;
		}
	}

	#reduce the redundant node
	my $earliest_duplicate_clade = 0;
	for (my $i = 1; $i < $lineage_number+6-1; $i++) {
		if ($duplication_result_tmp[$i] > 0) {$earliest_duplicate_clade = $i;last;}
	}
	foreach my $i (@{$duplicate_child_clade{$earliest_duplicate_clade}}) {
		my $tmp = get_tips($i);
#		print join(", ",@$tmp),"\n"
	}
#	print $earliest_duplicate_clade,"\n";
	#find internal node
	my @internal_node = ();
	foreach my $child (@{$duplicate_child_clade{$earliest_duplicate_clade}}) {
		my $path = get_path_between_nodes($node,$child);
		my @confident_internal_node = intersect(@$path,@confident_children);
		if (@confident_internal_node eq 0) {
			my ($node_early,$child_early) = get_lineage_number_Zygnema($node,$child,$earliest_duplicate_clade,0);
			if ($node_early eq $child_early) {
				$duplication_result[$earliest_duplicate_clade] += 1;
				if ($print_lineage) {get_lineage_number_Zygnema($node,$child,$earliest_duplicate_clade,1)}
			}
			last;
		}
	}
}

#output
print OUT $orthogroup;
for (my $i = 6; $i < 9; $i++) {print OUT "\t",$duplication_result[$i]}
print OUT "\n";

sub get_sp_name {
	my $gene = shift;
	if ($gene =~ /^(\S+?)\_/) {return $1}
}

sub get_clade_number_Zygnema {
	my $node = shift;
	my @children = $node->get_all_Descendents;
	my %children_leaf = ();
	my $leaf_number = 0;
	for (@children) {
		if ($_->id) {
			$leaf_number++;
			$children_leaf{$clade_Zygnema{get_sp_name($_->id)}}++;
		}
	}
	my @keys = keys %children_leaf;
	my ($clade_number,$min_clade) = (0,0);
	$clade_number = scalar @keys;
	if ($clade_number > 0) {
		my @tmp = sort {$a <=> $b} keys %children_leaf;
		$min_clade = $tmp[0];
	}
	return ($clade_number,$min_clade);
}

sub duplication_Zygnema {
	my ($tmp1,$tmp2) = @_;
	my @nearest = @$tmp1;
	my @other = @$tmp2;
	my (%nearest_leaf,%other_leaf);
	for (@nearest) {if ($_->id) {$nearest_leaf{get_sp_name($_->id)}++}}
	for (@other) {if ($_->id) {$other_leaf{get_sp_name($_->id)}++}}
	my ($duplicate_clade,$earliest_clade,$shared_sp_number) = (0,0,0);
	for(@Zygnema) {if (exists $nearest_leaf{$_}) {$duplicate_clade += 1; last;}}
	for(@Zygnema) {if (exists $other_leaf{$_}) {$duplicate_clade += 1; last;}}
	for(@order) {if ((exists $nearest_leaf{$_})and(exists $other_leaf{$_})) {$shared_sp_number++}}
	for(@order) {if (exists $nearest_leaf{$_}) {$earliest_clade = $clade_Zygnema{$_}; last;}}
	return ($duplicate_clade,$earliest_clade,$shared_sp_number);
}

sub get_tips {
	my $node = shift;
	my @tips = $node->get_all_Descendents;
	my @output = ();
	for (@tips) {if ($_->id) {push @output,$_->id}}
	return \@output;
}

sub get_path_between_nodes {
	# by default, node1 is deeper than node2
	my ($node1,$node2) = @_;
	my @path = ();
	my @tmp = ();
	while (!grep {$_ eq $node2} @tmp) {
		@tmp = $node1->each_Descendent;
		foreach my $i (@tmp) {
			if (grep {$_ eq $node2} $i->get_all_Descendents) {
				push @path,$i;
				$node1 = $i;
			}
		}
	}	
	return \@path;
}

sub get_lineage_number_Zygnema {
	my ($node,$child,$earliest_duplicate_clade,$print) = @_;
	my @child_result = ();
	my @node_result = ();
	my $child_tip = get_tips($child);
	my @child_tip = @$child_tip;
	my $node_tip = get_tips($node);
	my @node_tip = array_minus(@$node_tip,@child_tip);
	my %child_tip = ();
	my %node_tip = ();
	my @child_tip_gene = ();
	my @node_tip_gene = ();
	for (my $i = 0; $i < scalar @node_tip; $i++) {push @node_tip_gene,$node_tip[$i]; $node_tip[$i] = get_sp_name($node_tip[$i])}
	for (my $i = 0; $i < scalar @child_tip; $i++) {push @child_tip_gene,$child_tip[$i]; $child_tip[$i] = get_sp_name($child_tip[$i])}
	@child_tip = uniq(@child_tip);
	@node_tip = uniq(@node_tip);
	foreach my $i (@node_tip) {$node_tip{$clade_Zygnema{$i}}++}
	foreach my $i (@child_tip) {$child_tip{$clade_Zygnema{$i}}++}
	for (my $i = 1; $i < $lineage_number+7; $i++) {
		if (exists $node_tip{$i}) {push @node_result, $node_tip{$i}}
		else{push @node_result, "0"}
		if (exists $child_tip{$i}) {push @child_result, $child_tip{$i}}
		else{push @child_result, "0"}
	}
	if ($print eq 1) {
		print GENE $orthogroup,"\t",$earliest_duplicate_clade+7,"\t",scalar(@node_tip),"\t",join("-",@node_result),"\t",join(", ",sort @node_tip_gene),"\t",scalar(@child_tip),"\t",join("-",@child_result),"\t",join(", ",sort @child_tip_gene),"\n";
	}
	else{
		my $node_early = 0;
		my $child_early = 0;
		for (my $i = 0; $i < scalar @node_result; $i++) {if ($node_result[$i] > 0) {$node_early = $i+1; last}}
		for (my $i = 0; $i < scalar @child_result; $i++) {if ($child_result[$i] > 0) {$child_early = $i+1; last}}
		return $node_early,$child_early;
	}
#	return join("-",@node_result),join("-",@child_result);
}

sub Zygnema {
	my $tmp = shift;
	my $tip = get_tips($tmp);
	my $result = 0;
	foreach my $i (@$tip) {
		my $name = get_sp_name($i);
		if ($clade_Zygnema{$name} < 6 or $clade_Zygnema{$name} > 9) {
			$result++;
		}
	}
	return $result;
}