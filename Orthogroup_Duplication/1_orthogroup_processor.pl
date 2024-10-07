use strict;
#use warnings;

open(IN,"<Orthogroups.1.3.tsv") or die();

my %clade2order = ();
my %order2clade = ();

#print "Orthogroup\tA_outgroup\tB_green_algae\tC_strep_1\tD_strep_2\tE_strep_3\tF_strep_4\tG_strep_5\tH_bryophyte\tI_vascular\n";
while (<IN>) {
	chomp;
	my @tmp = split /\t/,$_;
	if (/^Orthogroup/) {
		for (my $i = 1; $i < @tmp; $i++) {$clade2order{$tmp[$i]} = $i;$order2clade{$i} = $tmp[$i]}
	}
	else {
		for (my $i = 0; $i < @tmp; $i++) {
			if (!$tmp[$i]) {$tmp[$i] = "0"}
		}
		my $result = clade_assign(\@tmp);
		my $string = $result;
		$string =~ s/OG\d+\t//gi;
		my @match = split /\t/,$string;
		$string =~ s/\t//gi;
		my @gap = $string =~ /0/gi;
		my @double_gap = $string =~ /10101/gi;
#		if ($string =~ /10{2,7}1/ or scalar @gap >= 7) {next} 
#		else {print $result,"\n"}
		if ($match[-1] eq 1 and $match[-2] eq 1 and substr($string,1,5) =~ /1/) {
			print $result,"\n";
#			print $_,"\n";
		}
	}
}

sub clade_assign {
	my $tmp = shift;
	my @tmp = @$tmp;
	my $result = $tmp[0]."\t";
#	my @outgroup 	= ("Prasinoderma");
	my @green_algae = ("Chlamydomonas","Volvox","Ulva");
	my @strep_1 	= ("Chlorokybus","Mesostigma");
	my @strep_2 	= ("Klebsormidium");
	my @strep_3 	= ("Chara");
	my @strep_4 	= ("Coleochaete");
	my @strep_5 	= ("Penium","Spirogloea","Mesotaenium","Zygnema");
	my @bryophyte 	= ("Marchantia","Physcomitrium","Sphagnum","Anthoceros");
	my @vascular 	= ("Adiantum","Cycas","Oryza","Arabidopsis");
	my $count = 0;
#	foreach my $i (@outgroup) {if ($tmp[$clade2order{$i}] ne "0") {$count++}}
#	if ($count >= 1) {$result .= "1\t"} else {$result .= "0\t"}
#	$count = 0;
	foreach my $i (@green_algae) {if ($tmp[$clade2order{$i}] ne "0") {$count++}}
	if ($count >= 2) {$result .= "1\t"} else {$result .= "0\t"}
	$count = 0;
	foreach my $i (@strep_1) {if ($tmp[$clade2order{$i}] ne "0") {$count++}}
	if ($count >= 1) {$result .= "1\t"} else {$result .= "0\t"}
	$count = 0;
	foreach my $i (@strep_2) {if ($tmp[$clade2order{$i}] ne "0") {$count++}}
	if ($count >= 1) {$result .= "1\t"} else {$result .= "0\t"}
	$count = 0;
	foreach my $i (@strep_3) {if ($tmp[$clade2order{$i}] ne "0") {$count++}}
	if ($count >= 1) {$result .= "1\t"} else {$result .= "0\t"}
	$count = 0;
	foreach my $i (@strep_4) {if ($tmp[$clade2order{$i}] ne "0") {$count++}}
	if ($count >= 1) {$result .= "1\t"} else {$result .= "0\t"}
	$count = 0;
	foreach my $i (@strep_5) {if ($tmp[$clade2order{$i}] ne "0") {$count++}}
	if ($count >= 2) {$result .= "1\t"} else {$result .= "0\t"}
	$count = 0;
	foreach my $i (@bryophyte) {if ($tmp[$clade2order{$i}] ne "0") {$count++}}
	if ($count >= 2) {$result .= "1\t"} else {$result .= "0\t"}
	$count = 0;
	foreach my $i (@vascular) {if ($tmp[$clade2order{$i}] ne "0") {$count++}}
	if ($count >= 2) {$result .= "1"} else {$result .= "0"}
	return $result;
}