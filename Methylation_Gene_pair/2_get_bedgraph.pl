my %result = ();

open(IN,"<final.bed") or die();
open(CHH,">CHH.bedgraph") or die();
open(CHG,">CHG.bedgraph") or die();
open(CG,">CG.bedgraph") or die();
while (<IN>) {
	chomp;
	my @tmp = split /\s+/,$_;
	if ($tmp[9] >= 30) {
		if ($tmp[3] eq "m,CHH,0") {
			print CHH $tmp[0],"\t",$tmp[1],"\t",$tmp[2],"\t",$tmp[11]/$tmp[9],"\n";
		}
		elsif ($tmp[3] eq "m,CHG,0") {
			print CHG $tmp[0],"\t",$tmp[1],"\t",$tmp[2],"\t",$tmp[11]/$tmp[9],"\n";
		}
		else {
			print CG $tmp[0],"\t",$tmp[1],"\t",$tmp[2],"\t",$tmp[11]/$tmp[9],"\n";
		}
	}
}
