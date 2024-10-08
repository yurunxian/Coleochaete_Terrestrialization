open(IN,"<../GO_description.txt") or die();
my %desc = ();
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	$desc{$tmp[0]} = $tmp[1];
}

open(IN,"<../../Domain.GO") or die();
my %OG = ();
while (<IN>) {
	chomp;
	if (/(\S+)\t(\S+)/) {push @{$OG{$2}},$1}
}

open(IN,"<Branch10_lost_domain.number") or die();
my %number = ();
while (<IN>) {
	chomp;
	if (/(\S+)\t(\S+)/) {$number{$1} = $2}
}

my %total_number = 0;
open(IN,"<Branch10_lost_domain.0.05filter.jaccard.result.txt") or die();
my %GO = ();
while (<IN>) {
	chomp;
	my $OG = "";
	my $OG1 = "";
	my $OG2 = "";
	my $number = "";
	if (/\[\s*(\d+)\]\s*(.+)/) {$number = $1; $OG = $2}
	my @OG = split /, /,$OG;
	foreach my $i (@OG){
		if ($i =~ /(\S+)/) {$OG = $number{$1};$total_number{$number}++}
		if ($OG =~ /(\S+)-(\S+)/) {
			$OG1 = $1;
			$OG2 = $2;
		}
		foreach my $j (@{$OG{$OG1}}) {
			$GO{$number}{$j}++;
		}
		foreach my $j (@{$OG{$OG2}}) {
			$GO{$number}{$j}++;
		}
	}
}

print "Cluster\tGOterm\tDescription\tCount\n";
foreach my $number (sort {$a <=> $b} keys %GO) {
	my $count = 0;
	foreach my $i (sort {$GO{$number}{$b} <=> $GO{$number}{$a}} keys %{$GO{$number}}) {
		if ($count eq 10) {last}
		print "[",$number,"]\t",$i,"\t",$desc{$i},"\t",$GO{$number}{$i},"/",$total_number{$number},"\n";
		$count++;
	}
	print "\n";
}

