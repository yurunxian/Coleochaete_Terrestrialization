use strict;

open(IN,"<lineage.80.1.1.txt") or die();

my @order = ("Marchantia","Physcomitrium","Sphagnum","Anthoceros","Adiantum","Cycas","Oryza","Arabidopsis");

my %result = ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[1] eq 6) {
		my $result = "";
		my @species1 = split /-/,$tmp[3];
		my @species2 = split /-/,$tmp[6];
		if ($species1[6] > 0) {$result .= "A"}
		if ($species1[7] > 0) {$result .= "B"}
		if ($species2[6] > 0) {$result .= "A"}
		if ($species2[7] > 0) {$result .= "B"}
		my $share = get_shared_sp($tmp[4],$tmp[7]);
		$result{$result} += 1;
		print "$tmp[0]\t$tmp[1]\t$share\t$result\t$tmp[2]\t$tmp[4]\t$tmp[5]\t$tmp[7]\n";
	}
}

foreach my $i (sort keys %result) {print $i,"\t",$result{$i},"\n"}

sub get_sp_name {
	my $gene = shift;
	if ($gene =~ /^(\S+?)\_/) {return $1}
}

sub get_shared_sp {
	my ($gene1,$gene2) = @_;
	my %share = ();
	my $number = 0;
	foreach my $i (split /, /,$gene1) {
		my ($sp,$name) = get_sp_name($i);
		$share{$sp}{"1"}++;
	}
	foreach my $i (split /, /,$gene2) {
		my ($sp,$name) = get_sp_name($i);
		$share{$sp}{"2"}++;
	}
	foreach my $sp (@order) {
		if (exists $share{$sp}{"1"} and $share{$sp}{"2"}) {$number++}
	}
	return $number;
}