open(IN,"<GOenrichment2wordcloud.svg") or die();
open(TAB,"<GOenrichment.Orthogroup.duplication") or die();
my %qvalue = ();
while (<TAB>) {
	chomp;
	my @tmp = split /\t/,$_;
	if ($tmp[2] =~ /(\S+)/) {
		$qvalue{$tmp[0]} = $1;
#		print $tmp[0],"\t",$qvalue{$tmp[0]},"\n";
	}
}

while (<IN>) {
	chomp;
	if (/<svg/ or /<style>/) {print $_,"\n"}
	elsif (/(.+rgb\()(.+)(\)">)(.+)(<\/.+)/) {
		if (exists $qvalue{$4}) {
			my ($RR,$GG,$BB) = get_color(10,4,$qvalue{$4});
			print $1,$RR,", ",$GG,", ",$BB,$3,$4,$5,"\n";
		}
	}
	elsif (/<\/svg>/) {
		for (my $i = 4; $i < 10; $i+=0.1) {
			my ($RR,$GG,$BB) = get_color(10,4,$i);
			print "<rect x=\"",400,"\" y=\"",100+$i*2,"\" width=\"5\" height=\"0.2\" fill=\"rgb(";
			print $RR,", ",$GG,", ",$BB;
			print ")\"></rect>\n";
		}
		print "</svg>\n";
	}
}

#<rect x="250" y="50" width="150" height="100" fill="rgb(154, 159, 119)"></rect>

sub get_color {
	my ($max,$min,$value) = @_;
	my @result = (0,0,0);
	my $mid = 7;
	my @start_color = (45,194,170);
	my @mid_color = (253,204,0);
	my @end_color = (254,0,12);

#	my @start_color = (74,123,183);
#	my @mid_color = (95,190,124);
#	my @end_color = (217,0,0);

#	my @start_color = (223,227,24);
#	my @mid_color = (37,133,142);
#	my @end_color = (70,7,90);
	if ($value <= $mid) {
		$result[0] = int($start_color[0] + ($mid_color[0]-$start_color[0])*($value-$min)/($mid-$min));
		$result[1] = int($start_color[1] + ($mid_color[1]-$start_color[1])*($value-$min)/($mid-$min));
		$result[2] = int($start_color[2] + ($mid_color[2]-$start_color[2])*($value-$min)/($mid-$min));
	}
	else {
		$result[0] = int($mid_color[0] + ($end_color[0]-$mid_color[0])*($value-$mid)/($max-$mid));
		$result[1] = int($mid_color[1] + ($end_color[1]-$mid_color[1])*($value-$mid)/($max-$mid));
		$result[2] = int($mid_color[2] + ($end_color[2]-$mid_color[2])*($value-$mid)/($max-$mid));
	}
	return $result[0],$result[1],$result[2];
}

sub get_color2 {
	my ($max,$min,$value) = @_;
	my @result = (0,0,0);
	my $mid = ($max-$min)/2;
	my @start_color = (45,194,170);
	my @mid_color = (247,131,77);
	my @end_color = (254,0,12);

#	my @start_color = (74,123,183);
#	my @mid_color = (95,190,124);
#	my @end_color = (217,0,0);

#	my @start_color = (223,227,24);
#	my @mid_color = (37,133,142);
#	my @end_color = (70,7,90);
	if ($value <= $mid) {
		$result[0] = int($start_color[0] + ($mid_color[0]-$start_color[0])*($value-$min)/($mid-$min));
		$result[1] = int($start_color[1] + ($mid_color[1]-$start_color[1])*($value-$min)/($mid-$min));
		$result[2] = int($start_color[2] + ($mid_color[2]-$start_color[2])*($value-$min)/($mid-$min));
	}
	else {
		$result[0] = int($mid_color[0] + ($end_color[0]-$mid_color[0])*($value-$mid)/($max-$mid));
		$result[1] = int($mid_color[1] + ($end_color[1]-$mid_color[1])*($value-$mid)/($max-$mid));
		$result[2] = int($mid_color[2] + ($end_color[2]-$mid_color[2])*($value-$mid)/($max-$mid));
	}
	return $result[0],$result[1],$result[2];
}