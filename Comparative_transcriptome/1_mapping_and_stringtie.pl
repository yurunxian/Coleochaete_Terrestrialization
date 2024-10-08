open (IN,"<Coleochaete.txt") or die();
my %TPM = ();
my @TPM = ();
my %ratio = ();
while (<IN>) {
	if (/(\S+)/) {
		my $read = $1;
		my $name = $read;
		$name =~ s/\.lite//gi;
		push @TPM,$name;
		open(TAB,"<./$name/$name.txt") or die();
		while (<TAB>) {
			chomp;
			if (/(\S+)% overall alignment rate/) {
				$ratio{$name} += $1;
			}
		}
		system("mv ../../reads/$read.bam ./");
		system("bedtools bamtofastq -i $read.bam -fq $read\_1.fastq -fq2 $read\_2.fastq");
		system("hisat2 --dta -p 40 -x Coleochaete -1 /data/yurx/work/Coleochaete_Annotation/RNAseq/$read\_1.fq.gz.P.qtrim.gz -2 /data/yurx/work/Coleochaete_Annotation/RNAseq/$read\_2.fq.gz.P.qtrim.gz 2>> $name.txt | samtools sort -@ 4 -o $name.sorted.bam");
		system("samtools index $name.sorted.bam");
		system("stringtie $name.sorted.bam -p 12 -G Coleochaete.gff3 -e -o $name.stringtie");
		open(GTF,"<./$name/$name.stringtie") or die();
		open(OUT,">>prepDE.txt");
		print OUT "$name\t/data/yurx/work/Terrestrialization/Transcriptomics/mapping/Coleochaete/$name/$name.stringtie\n";
		open(OUT,">$name.stringtie.out") or die();
		print OUT "gene\tFPKM\tTPM\n";
		while (<GTF>) {
			my @tmp = split /\t/,$_;
			if ($tmp[2] eq "transcript") {
				if ($tmp[8] =~ /gene_id "(\S+?)".+TPM "(\S+?)";/) {
					push @{$TPM{$1}},$2;
				}
			}
		}
		system("mkdir $name");
		system("mv $name* ./$name");
		system("rm ./$name/$read.bam");
		system("nohup gzip ./$name/*.fastq &");
	}
}	

print "gene\t",join("\t",@TPM),"\n";
foreach my $i (sort keys %TPM) {
	print $i,"\t",join("\t",@{$TPM{$i}}),"\n";
}
foreach my $i (sort @TPM) {print $i,"\t",$ratio{$i},"\n"}