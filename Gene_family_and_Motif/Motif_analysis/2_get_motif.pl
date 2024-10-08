use strict;

my $species = $ARGV[0];

open(MEME,"</data/yurx/work/Terrestrialization_new/MEME/fimo/$species/fimo.tsv") or die ();

my %MEME = ();
while (<MEME>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[3] > 1500 and $tmp[6] >= 10) {$MEME{$tmp[2]}{$tmp[0]}++}
}

foreach my $gene (sort keys %MEME) {
	my @MEME = sort keys %{$MEME{$gene}};
	print $gene,"\t",join(", ",@MEME),"\n";
}