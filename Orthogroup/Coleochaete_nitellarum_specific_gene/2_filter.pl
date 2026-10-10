use strict;

open (IN,"<Coleochaetophyceae_Orthogroups.tsv") or die();
open (GAIN,">Cnitellarum.gain.tsv");
open (LOSS,">Cnitellarum.loss.tsv");

my @Cnitellarum = ("SAG_3.91", "UTEX_1291", "UTEX_2785", "Coleochaete", "NIES-3719");
my @Cdivergens = ("SAG_32.97", "ACOI-2636", "ACOI-2634");
my @Cscutata = ("UTEX_610", "UTEX_2784", "LB422", "UTEX_2567", "SAG_N2022.005", "SAG_50.90", "ACOI-45", "ACOI-1602", "NIES-4262", "ACOI-1849", "SAG_N2022.004", "SAG_3.90", "SAG_110.80");
my @order = ("Klebsormidium","Chara","ACOI-737", "ACOI-2467", "Helsinki", "SAG_26.98", "UTEX_2790", "ACOI-2635", "SAG_32.97", "ACOI-2636", "ACOI-2634", "SAG_3.91", "UTEX_1291", "UTEX_2785", "Coleochaete", "NIES-3719", "UTEX_610", "UTEX_2784", "LB422", "UTEX_2567", "SAG_N2022.005", "SAG_50.90", "ACOI-45", "ACOI-1602", "NIES-4262", "ACOI-1849", "SAG_N2022.004", "SAG_3.90", "SAG_110.80","Zygnema","Marchantia","Physcomitrium","Cycas","Arabidopsis");
my @species = ();
my %gene = ();

while (<IN>) {
	$_ =~ s/[\r\n]//gi;
	my @tmp = split /\t/,$_;
	if (/Orthogroup/) {for (my $i = 1; $i < @tmp; $i++) {push @species, $tmp[$i]}}
	else {
		for (my $i = 1; $i < @tmp; $i++) {if ($tmp[$i] ne "") {$gene{$tmp[0]}{$species[$i-1]} = $tmp[$i]}}	
	}
}

print LOSS "Orthogroup\t",join("\t",@order),"\n";
print GAIN "Orthogroup\t",join("\t",@order),"\n";
foreach my $OG (sort keys %gene) {
	my %Cnitellarum = ();
	my %Cdivergens = ();
	my %Cscutata = ();
	foreach my $i (@Cnitellarum) {if (exists $gene{$OG}{$i}) {$Cnitellarum{$i}++}}
	foreach my $i (@Cdivergens) {if (exists $gene{$OG}{$i}) {$Cdivergens{$i}++}}
	foreach my $i (@Cscutata) {if (exists $gene{$OG}{$i}) {$Cscutata{$i}++}}
	#loss
	if (scalar keys %Cdivergens > 0 and scalar keys %Cscutata > 0 and scalar keys %Cnitellarum eq 0) {
		print LOSS $OG;
		foreach my $sp (@order){
			if (exists $gene{$OG}{$sp}) {print LOSS "\t",$gene{$OG}{$sp}}
			else {print LOSS "\t"}
		}
		print LOSS "\n";
	}
	#gain
	if (scalar keys %Cdivergens eq 0 and scalar keys %Cscutata eq 0 and exists $Cnitellarum{"Coleochaete"}) {
		print GAIN $OG;
		foreach my $sp (@order){
			if (exists $gene{$OG}{$sp}) {print GAIN "\t",$gene{$OG}{$sp}}
			else {print GAIN "\t"}
		}
		print GAIN "\n";
	}	
}