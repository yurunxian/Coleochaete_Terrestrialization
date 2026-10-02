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
			      -file => "alignment_tree_file/$ARGV[0].tree",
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
		system("nw_reroot alignment_tree_file/$ARGV[0].tree $new_root | nw_order -c n - > alignment_tree_file/$ARGV[0].tree");
		open(IN,"<alignment_tree_file/$ARGV[0].tree") or die();
		open(OUT,">alignment_tree_file/$ARGV[0].tree.tmp") or die();
		while (<IN>) {
			chomp;
			if (/(\S+)/) {
				my $string = $1;
				$string =~ s/([,\(][a-zA-Z]+)_\S+?:/$1:/gi;
				say OUT $string;
			}
		}
		system("echo '####################################################################  $ARGV[0]  ####################################################################\n' > alignment_tree_file/$ARGV[0].tree.txt");
		system("nw_topology alignment_tree_file/$ARGV[0].tree.tmp | nw_display -w 200 - >> alignment_tree_file/$ARGV[0].tree.txt");
		system("rm alignment_tree_file/$ARGV[0].tree.tmp");
		last;
	}
}

sub get_sp_name {
	my $gene = shift;
	if ($gene =~ /^(\S+?)\_/) {return $1}
}

