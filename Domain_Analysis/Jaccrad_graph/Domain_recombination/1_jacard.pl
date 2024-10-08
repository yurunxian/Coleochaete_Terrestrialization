use Modern::Perl;
use IO::All;
use Data::Dumper;
use Array::Utils qw(:all);
use List::MoreUtils qw(:all);
use Getopt::Long;

open(IN,"<Branch10_lost_domain.txt") or die();

my %OG = ();
while (<IN>) {
	chomp;
	if (/(\S+)/) {@{$OG{$1}} = ()}
}

open(IN,"<../../Domain.GO") or die();
while (<IN>) {
	chomp;
	if (/(\S+)\t(\S+)/) {
		my $GOterm1 = $1;
		my $GOterm2 = $2;
		foreach my $i (sort keys %OG){
			if ($i =~ /$GOterm2/) {
				push @{$OG{$i}},$GOterm1
			}
		}
		
	}
}

foreach my $i (sort keys %OG){
	@{$OG{$i}} = uniq(@{$OG{$i}});
}

open(OUT,">Branch10_lost_domain.number");
my @OG = sort keys %OG;
my %jaccard = ();
say "source	target	weight";
for (my $i = 0; $i < @OG; $i++) {
	say OUT $i,"\t",$OG[$i];
	for (my $j = $i+1; $j < @OG; $j++) {
#		say join "\t",@{$OG{$OG[$j]}};
		my $jaccard = get_jaccard_distance(\@{$OG{$OG[$i]}},\@{$OG{$OG[$j]}});
		if ($jaccard > 0) {
			$jaccard{$i."\t".$j} = sprintf("%.10f",$jaccard);
#			say $i,"\t",$j,"\t",sprintf("%.10f",$jaccard);
		}
	}
}

my @order = sort {$jaccard{$b} <=> $jaccard{$a}} keys %jaccard;
for (my $i = 0; $i < scalar @order * 0.2; $i++) {
	print $order[$i],"\t",$jaccard{$order[$i]},"\n";
}

sub get_jaccard_distance {
	my ($OG1,$OG2) = @_;
	my @OG1 = @$OG1;
	my @OG2 = @$OG2;
	if (scalar @OG1 * scalar @OG2 eq 0) {return 0}
	else{
		my @intersect = intersect(@OG1,@OG2);
		my @merge = (@OG1,@OG2);
		my @unique = unique(@merge);
		my $jaccard = (scalar @intersect / scalar @unique);
		return $jaccard;
	}
}