use Bio::TreeIO;
use Modern::Perl;
use IO::All;
use Data::Dumper;
use Array::Utils qw(:all);
use List::Util qw(min max);
use List::MoreUtils qw(:all);
use Getopt::Long;

#define the parameters
my $bootstrap_threshold = 50;
my $lineage_number = 8;
my $force_land = "";
my $orthogroup = "";
my $shared = 1;
my $print_lineage = "";
my @land = ("Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my @order = ("Ulva","Volvox","Chlamydomonas","Chlorokybus","Mesostigma","Klebsormidium","Chara","Coleochaete","Mesotaenium",
	"Spirogloea","Penium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");
my %clade = ("Ulva"=>1,"Volvox"=>1,"Chlamydomonas"=>1,"Chlorokybus"=>2,"Mesostigma"=>2,"Klebsormidium"=>3,"Chara"=>4,
	"Coleochaete"=>5,"Mesotaenium"=>6,"Spirogloea"=>6,"Penium"=>6,"Zygnema"=>6,"Marchantia"=>7,"Physcomitrium"=>7,"Sphagnum"=>7,
	"Anthoceros"=>7,"Adiantum"=>8,"Cycas"=>8,"Oryza"=>8,"Arabidopsis"=>8);
my %clade_number = ("1"=>3,"2"=>2,"3"=>1,"4"=>1,"5"=>1,"6"=>4,"7"=>4,"8"=>4);

open(IN,"<lineage.50.2.1.txt") or die ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	my %all_gene = ();
	foreach my $i (split(/, /,$tmp[4])) {$all_gene{$i}++}
	foreach my $i (split(/, /,$tmp[7])) {$all_gene{$i}++}
	my @all_gene = keys %all_gene;
	
	#only process land duplication
	if ($tmp[1] ne 6) {next}
	my $orthogroup = $tmp[0];
	my $treeio = Bio::TreeIO->new(-format => 'newick',
				      -file => "./alignment_tree_file/$orthogroup/$orthogroup.tree",
				      -internal_node_id => 'bootstrap');
	my $tree = $treeio->next_tree;

	#reroot the tree at a random leaf tip of the OUTTEST species
	my @leaf_all = ();
	my %leaf_id = ();
	my $root = "";
	foreach my $node ($tree->get_leaf_nodes) {push @leaf_all,$node->id; $leaf_id{$node->id} = $node}
	foreach my $clade (@order){
		if (grep {$_ =~ /^$clade/} @leaf_all) {
			my @outgroup = grep {$_ =~ /^$clade/} @leaf_all;
			@outgroup = sort {$a cmp $b} @outgroup;
			$tree->reroot($leaf_id{$outgroup[0]});
			$root = $outgroup[0];
#			say "Reroot the tree at ",$outgroup[0];
#			$root_clade = $clade{get_sp_name($outgroup[0])};
			last;
		}
	}

	#find duplication node
	my @all_gene_node = ();
	foreach my $node ($tree->get_leaf_nodes){if (exists $all_gene{$node->id}) {push @all_gene_node,$node}}
	my $duplication_node = $tree->get_lca(-nodes => \@all_gene_node);

	my $judge = 0;
	my @outgroup = ();
	while ($judge eq 0) {
		my $node = $duplication_node->ancestor;
		my @tips = ();
		
		foreach my $i ($node->get_all_Descendents) {push @tips,$i->id}
		my @new_tips = ();
		foreach my $i (array_minus(@tips,@all_gene)) {if ($i) {push @new_tips,$i}}
		#print $orthogroup,"\t",any_land(\@new_tips),"\t",join(", ",@new_tips),"\n";


		if (any_land(\@new_tips) eq 0) {
			$duplication_node = $node;
			@outgroup = @new_tips;
		}
		else {$judge++}

		my $contain_root = 0;
		foreach my $i (@new_tips) {if ($i eq $root) {$contain_root++}}
		if ($contain_root > 0) {
			$duplication_node = $node;
			@outgroup = @new_tips;
			last;
		}
	}

	print join("\t",@tmp),"\t",join(", ",sort @outgroup),"\n";
}

sub get_sp_name {
	my $gene = shift;
	if ($gene =~ /^(\S+?)\_/) {return $1}
}

sub get_tips {
	my $node = shift;
	my @tips = $node->get_all_Descendents;
	my @output = ();
	for (@tips) {if ($_->id) {push @output,$_->id}}
	return \@output;
}

sub any_land {
	my $tmp = shift;
	my @tips = @$tmp;
	my $result = 0;
	foreach my $i (@tips) {
		if ($i ne "" and $clade{get_sp_name($i)} >= 7) {$result++}
	}
	return $result;
}