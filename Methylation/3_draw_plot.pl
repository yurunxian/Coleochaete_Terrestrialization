use strict;
use warnings;
use IO::Handle;
use IO::File;

my $window = 100;
my $step = 20;
my $flanking = 5000;
my $gene_body = 5000;

my $class = $ARGV[0];
my $methyl_type = $ARGV[1];

open(FAS,"<Coleochaete.fasta") or die();
my %fasta = ();
my $head = "";
while (<FAS>) {
	chomp;
	if (/>(\S+)/) {$head = $1}
	else {$fasta{$head} .= $_}
	my @tmp = split /\s+/,$_;
}

open(IN,"<$methyl_type.bedgraph");
my %methyl = ();

while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	$methyl{$tmp[0]}{$tmp[1]} = $tmp[3];
	if (!exists $methyl{$tmp[0]}) {print $tmp[0],"\n"}
}

open(GENE,"<$class.bed") or die();
open(OUT,">$class.5k.$methyl_type.methylation_level.txt");
OUT ->autoflush(1);
while (<GENE>) {
	chomp;
#	my $methyl_5 = 0;
#	my $methyl_3 = 0;
#	my $methyl_body = 0;
	my @tmp = split /\t/,$_;

	print OUT $tmp[4],"\t",$tmp[3];
	if ($tmp[3] eq "-") {
		for (my $i = $tmp[2]+$flanking; $i > $tmp[2]+$window; $i-=$step) {
			my $number = 0;
			my $sum = 0;
			for (my $j = $i; $j > $i-$window; $j-=1) {
				if (exists $methyl{$tmp[0]}{$j}) {$sum += $methyl{$tmp[0]}{$j}}
				my $string = substr($fasta{$tmp[0]},$j-3,3);
				$string = revcom($string);
				if (get_methylaton_type($string) ne "no") {$number++}
			}
			print OUT "\t$sum","/$number";
		}

		my $length = $tmp[2]-$tmp[1]+1;
		my $multiple = ($length/$window)/($gene_body/$window);
		for (my $i = $tmp[2]; $i > $tmp[1]+($window*$multiple); $i -= $step*$multiple) {
			my $number = 0;
			my $sum = 0;
			for (my $j = int($i); $j > $i-($window*$multiple); $j-=1) {
				if (exists $methyl{$tmp[0]}{$j}) {$sum += $methyl{$tmp[0]}{$j}}
				my $string = substr($fasta{$tmp[0]},$j-3,3);
				$string = revcom($string);
				if (get_methylaton_type($string) ne "no") {$number++}
			}
			print OUT "\t$sum","/$number";
		}

		for (my $i = $tmp[1]; $i > $tmp[1]-$flanking+$window; $i-=$step) {
			my $number = 0;
			my $sum = 0;
			for (my $j = $i; $j > $i-$window; $j-=1) {
				if (exists $methyl{$tmp[0]}{$j}) {$sum += $methyl{$tmp[0]}{$j}}
				my $string = substr($fasta{$tmp[0]},$j-3,3);
				$string = revcom($string);
				if (get_methylaton_type($string) ne "no") {$number++}
			}
			print OUT "\t$sum","/$number";
		}


#		for (my $i = $tmp[2]; $i < $tmp[2]+2000; $i++) {
#			if (exists $methyl{$tmp[0]}{$i}) {$methyl_5++}
#		}
#		for (my $i = $tmp[1]-2000; $i < $tmp[1]; $i++) {
#			if (exists $methyl{$tmp[0]}{$i}) {$methyl_3++}
#		}
	}


	if ($tmp[3] eq "+") {
		for (my $i = $tmp[1]-$flanking; $i < $tmp[1]-$window; $i+=$step) {
			my $number = 0;
			my $sum = 0;
			for (my $j = $i; $j < $i+$window; $j+=1) {
				if (exists $methyl{$tmp[0]}{$j}) {$sum += $methyl{$tmp[0]}{$j}}
				my $string = substr($fasta{$tmp[0]},$j,3);
				if (get_methylaton_type($string) ne "no") {$number++}
			}
			print OUT "\t$sum","/$number";
		}

		my $length = $tmp[2]-$tmp[1]+1;
		my $multiple = ($length/$window)/($gene_body/$window);
		for (my $i = $tmp[1]; $i < $tmp[2]-($window*$multiple); $i+= $step*$multiple) {
			my $number = 0;
			my $sum = 0;
			for (my $j = int($i); $j < $i+($window*$multiple); $j+=1) {
				if (exists $methyl{$tmp[0]}{$j}) {$sum += $methyl{$tmp[0]}{$j}}
				my $string = substr($fasta{$tmp[0]},$j,3);
				if (get_methylaton_type($string) ne "no") {$number++}
			}
			print OUT "\t$sum","/$number";
		}

		for (my $i = $tmp[2]; $i < $tmp[2]+$flanking-$window; $i+=$step) {
			my $number = 0;
			my $sum = 0;
			for (my $j = $i; $j < $i+$window; $j+=1) {
				if (exists $methyl{$tmp[0]}{$j}) {$sum += $methyl{$tmp[0]}{$j}}
				my $string = substr($fasta{$tmp[0]},$j,3);
				if (get_methylaton_type($string) ne "no") {$number++}
			}
			print OUT "\t$sum","/$number";
		}
#		for (my $i = $tmp[1]-2000; $i < $tmp[1]; $i++) {
#			if (exists $methyl{$tmp[0]}{$i}) {$methyl_5++}
#		}
#		for (my $i = $tmp[2]; $i < $tmp[2]+2000; $i++) {
#			if (exists $methyl{$tmp[0]}{$i}) {$methyl_3++}
#		}
	}
#	for (my $i = $tmp[1]; $i < $tmp[2]; $i++) {
#		if (exists $methyl{$tmp[0]}{$i}) {$methyl_body++}
#	}
#	print $_,"\t",$tmp[2]-$tmp[1]+1,"\t",$methyl_5,"\t",$methyl_3,"\t",$methyl_body,"\n";
	print OUT "\n";
}

sub get_methylaton_type {
	my $string = shift;
#	if ($string =~ /^CG/i) {return "CG"}
#	elsif ($string =~ /^C[ATC]G/i) {return "CHG"}
#	elsif ($string =~ /^C[ATC][ATC]/i) {return "CHH"}
#	if ($string =~ /^C[ATC][ATC]/i) {return "CHH"}
#	if ($string =~ /^C[ATC]G/i) {return "CHG"}
#	if ($string =~ /^CG/i) {return "CG"}
#	else {return "no"}
	if ($methyl_type eq "CG") {
		if ($string =~ /^CG/i) {return "CG"}
		else {return "no"}
	}
	if ($methyl_type eq "CHG") {
		if ($string =~ /^C[ATC]G/i) {return "CHG"}
		else {return "no"}
	}
	if ($methyl_type eq "CHH") {
		if ($string =~ /^C[ATC][ATC]/i) {return "CHH"}
		else {return "no"}
	}
	if ($methyl_type eq "all") {
		if ($string =~ /^C[ATC][ATC]/i or $string =~ /^C[ATC]G/i or $string =~ /^CG/i) {return "M"}
		else {return "no"}
	}
}

sub get_C {
	my $string = shift;
	my $number = 0;
#	if ($string =~ /^CG/i) {return "CG"}
#	elsif ($string =~ /^C[ATC]G/i) {return "CHG"}
#	elsif ($string =~ /^C[ATC][ATC]/i) {return "CHH"}
#	if ($string =~ /^C[ATC][ATC]/i) {return "CHH"}
#	if ($string =~ /^C[ATC]G/i) {return "CHG"}
#	if ($string =~ /^CG/i) {return "CG"}
#	else {return "no"}
	if ($string =~ /^CG/i) {return "CG"}
	elsif ($string =~ /^C[ATC]G/i) {return "CHG"}
	elsif ($string =~ /^C[ATC][ATC]/i) {return "CHH"}
	else {return "no"}
}

sub revcom {
	my $string = shift;
	my $revcom=reverse($string);
	$revcom =~ tr/ACGTacgt/TGCAtgca/;
	return $revcom;
}