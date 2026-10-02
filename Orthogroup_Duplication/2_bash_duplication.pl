use IO::All;
use Data::Dumper;

my ($start,$end) = (0,6566);
open (IN,"<input.txt") or die();

#	-i	Input OG name (not the path)
#	-b	Threshold for bootstrap support value
#	--force_land	Force both duplicated clades contain land plant genes
#	-s	Minimum overlapping species between two duplicated clades
#	--print_lineage	Print gene list for duplicated clades

while (<IN>) {if (/(\S+)/) {
#	system("perl 2_get_duplication.node1-6.pl -i $1 -b 50 --force_land -s 2 --print_lineage");
#	system("perl 2_get_duplication.node1-6.pl -i $1 -b 50 --force_land -s 1 --print_lineage");
#	system("perl 2_get_duplication.node1-6.pl -i $1 -b 80 --force_land -s 2 --print_lineage");
#	system("perl 2_get_duplication.node1-6.pl -i $1 -b 80 --force_land -s 1 --print_lineage");

#	system("perl 2_get_duplication.node7-12.pl -i $1 -b 50 --force_land -s 2");
	system("perl 2_get_duplication.node7-12.pl -i $1 -b 50 --force_land -s 1");
#	system("perl 2_get_duplication.node7-12.pl -i $1 -b 80 --force_land -s 2");
#	system("perl 2_get_duplication.node7-12.pl -i $1 -b 80 --force_land -s 1");

#	system("perl 2_get_duplication.node13-15.pl -i $1 -b 50 --force_land -s 2");
#	system("perl 2_get_duplication.node13-15.pl -i $1 -b 50 --force_land -s 1");
#	system("perl 2_get_duplication.node13-15.pl -i $1 -b 80 --force_land -s 2");
#	system("perl 2_get_duplication.node13-15.pl -i $1 -b 80 --force_land -s 1");
	}
}