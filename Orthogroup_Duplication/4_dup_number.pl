use strict;
use List::Util 'sum';

open (IN,"<duplication.$ARGV[0].txt") or die();
open (DUP,"<lineage.$ARGV[0].txt") or die();
open (OUT,">stat.$ARGV[0].txt") or die();
my %dup_number = ();
my %dup_total = ();
my $all_number = 0;
my $all_total = 0;
my @map = ();
my %group_ratio = ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	my $pos = 0;
	for (my $i = 1; $i < scalar @tmp; $i++) {
		if ($tmp[$i] and $tmp[$i] > 0) {
			$dup_number{$i}++;
			$dup_total{$i} += $tmp[$i];
			$pos++;
			$all_total+= $tmp[$i];
		}
	}
	if ($pos > 0) {$all_number++}
}
print OUT "node\torthogroup (duplication)\n";
foreach my $i (sort keys %dup_total) {
	print OUT $i,"\t",$dup_number{$i}," (",$dup_total{$i},")\n";
}
print OUT "all\t",$all_number," (",$all_total,")\n";
print OUT "\n#############################################################\n";

#############################################################

my %clade_number = ("1"=>3,"2"=>2,"3"=>1,"4"=>1,"5"=>1,"6"=>4,"7"=>4,"8"=>4);
for (my $i = 0; $i < 8; $i++) {
	for (my $j = 0; $j < 8; $j++) {$map[$i][$j] = 0}
}
while (<DUP>) {
	chomp;
	my @tmp = split /\t/,$_;
	my $ratio = $tmp[2]/$tmp[4];
	if ($ratio > 1) {$ratio = 1/$ratio}
	push @{$group_ratio{$tmp[1]-1}},$ratio;
	my @first = split "-",$tmp[3];
	my @second = split "-",$tmp[5];
	for (my $i = 0; $i < 8; $i++) {
		$map[$tmp[1]-1][$i] += $first[$i];
		$map[$tmp[1]-1][$i] += $second[$i];
	}
}
for (my $i = 0; $i < 6; $i++) {
	print $i+1,"\t",$dup_number{$i+1}," (",$dup_total{$i+1},")\t";
	my @sort = sort {$a <=> $b} @{$group_ratio{$i}};
	print sprintf("%.2f",sum(@{$group_ratio{$i}})/scalar(@{$group_ratio{$i}})),"/",sprintf("%.2f",$sort[int scalar(@{$group_ratio{$i}})/2]);
	for (my $j = 1; $j < 7; $j++) {
		print "\t",sprintf("%.1f",(($map[$i][$j]/scalar(@{$group_ratio{$i}}))/2)/$clade_number{$j+1}*100);
	}
	print "\n";
}
