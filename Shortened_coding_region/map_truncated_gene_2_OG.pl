use strict;

open (ZYG,"<./result/result.Zygnema.txt") or die();
open (PEN,"<./result/result.Penium.txt") or die();
open (SPI,"<./result/result.Spirogloea.txt") or die();
open (MES,"<./result/result.Mesotaenium.txt") or die();
open (COL,"<./result/result.Coleochaete.txt") or die();
open (CHA,"<./result/result.Chara.txt") or die();
open (KLE,"<./result/result.Klebsormidium.txt") or die();

my %truncate = ();

while (<ZYG>) {
	my @tmp = split /\t/,$_;
	$tmp[1] =~ s/Zygnema_//gi;
	$truncate{$tmp[1]}++;
}
while (<PEN>) {
	my @tmp = split /\t/,$_;
	$tmp[1] =~ s/Penium_//gi;
	$truncate{$tmp[1]}++;
}
while (<SPI>) {
	my @tmp = split /\t/,$_;
	$tmp[1] =~ s/Spirogloea_//gi;
	$truncate{$tmp[1]}++;
}
while (<MES>) {
	my @tmp = split /\t/,$_;
	$tmp[1] =~ s/Mesotaenium_//gi;
	$truncate{$tmp[1]}++;
}
while (<COL>) {
	my @tmp = split /\t/,$_;
	$tmp[1] =~ s/Coleochaete_//gi;
	$truncate{$tmp[1]}++;
}
while (<CHA>) {
	my @tmp = split /\t/,$_;
	$tmp[1] =~ s/Chara_//gi;
	$truncate{$tmp[1]}++;
}
while (<KLE>) {
	my @tmp = split /\t/,$_;
	$tmp[1] =~ s/Klebsormidium_//gi;
	$truncate{$tmp[1]}++;
}

open (IN,"<../Orthofinder/Orthogroups.Coleochaete.tsv") or die();
while (<IN>) {
	$_ =~ s/[\r\n]+//g;
	my @tmp = split /\t/,$_;
	if (/Orthogroup/) {print $_,"\n"; next}
	my %result = ();
	my %truncate_sp = ();
	for (my $i = 1; $i <= 7; $i++) {
		my @gene = split /, /,$tmp[$i];
		my @gene_truncate = ();
		for (my $j = 0; $j < @gene; $j++) {
			if (exists $truncate{$gene[$j]}) {
				$result{$i}++;
				push @gene_truncate,$gene[$j];
				$gene[$j] = "#".$gene[$j];
				$truncate_sp{$i}++;
			}
		}
		$tmp[$i] = join ", ",@gene_truncate;
	}
	if (scalar keys %truncate_sp >= 1) {print join "\t",@tmp,"\t",scalar keys %result,"\n";}
}