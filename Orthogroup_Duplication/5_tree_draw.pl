#!/usr/bin/env perl
use Bio::TreeIO;
use Bio::TreeIO::tabtree;
use Bio::Tree::Draw::Cladogram;
use Modern::Perl;
use IO::All;
use Data::Dumper;
use Array::Utils qw(:all);
use List::MoreUtils qw(:all);
use Getopt::Long;

#define the parameters
my @order = ("Ulva","Volvox","Chlamydomonas","Chlorokybus","Mesostigma","Klebsormidium","Chara","Coleochaete","Mesotaenium",
	"Spirogloea","Penium","Zygnema","Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");

#read the newick tree
my $treeio = Bio::TreeIO->new(-format => 'newick',
			      -file => "/data/yurx/work/Terrestrialization/Orthogroup/tree_1.3/$ARGV[0]/$ARGV[0].trim.fas.raxml.support",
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
		my $new_root = $outgroup[0];
		system("nw_reroot /data/yurx/work/Terrestrialization/Orthogroup/tree_1.3/$ARGV[0]/$ARGV[0].trim.fas.raxml.support $new_root | nw_order -c n - > /data/yurx/work/Terrestrialization/Orthogroup/tree_1.3/$ARGV[0]/$ARGV[0].tree");
		open(IN,"</data/yurx/work/Terrestrialization/Orthogroup/tree_1.3/$ARGV[0]/$ARGV[0].tree") or die();
		open(OUT,">/data/yurx/work/Terrestrialization/Orthogroup/tree_1.3/$ARGV[0]/$ARGV[0].tree.tmp") or die();
		while (<IN>) {
			chomp;
			if (/(\S+)/) {
				my $string = $1;
				$string =~ s/([,\(][a-zA-Z]+)_\S+?:/$1:/gi;
				say OUT $string;
			}
		}
		system("echo '####################################################################  $ARGV[0]  ####################################################################\n' > /data/yurx/work/Terrestrialization/Orthogroup/tree_1.3/$ARGV[0]/$ARGV[0].tree.txt");
		system("nw_topology /data/yurx/work/Terrestrialization/Orthogroup/tree_1.3/$ARGV[0]/$ARGV[0].tree.tmp | nw_display -w 200 - >> /data/yurx/work/Terrestrialization/Orthogroup/tree_1.3/$ARGV[0]/$ARGV[0].tree.txt");
		system("rm /data/yurx/work/Terrestrialization/Orthogroup/tree_1.3/$ARGV[0]/$ARGV[0].tree.tmp");
		last;
	}
}

sub get_sp_name {
	my $gene = shift;
	if ($gene =~ /^(\S+?)\_/) {return $1}
}

