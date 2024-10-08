bowtie2-build --threads 12 UL_all.fasta UL_all.fasta
samtools faidx UL_all.fasta
bowtie2 -x UL_all.fasta -1 tjngs1_1.clean.fastq -2 tjngs1_2.clean.fastq --end-to-end --fast -p 30 --no-mixed --no-discordant -S UL_all.ngs.0.sam
samtools sort -@ 8 UL_all.ngs.0.sam -o UL_all.ngs.0.sorted.bam
rm UL_all.ngs.0.sam
samtools index UL_all.ngs.0.sorted.bam
pilon --genome UL_all.fasta --frags UL_all.ngs.0.sorted.bam --output UL_all.ngs.1.fasta --fix snps,indels

bowtie2-build --threads 12 UL_all.ngs.1.fasta UL_all.ngs.1.fasta
samtools faidx UL_all.ngs.1.fasta
bowtie2 -x UL_all.ngs.1.fasta -1 tjngs1_1.clean.fastq -2 tjngs1_2.clean.fastq --end-to-end --fast -p 30 --no-mixed --no-discordant -S UL_all.ngs.1.sam
samtools sort -@ 8 UL_all.ngs.1.sam -o UL_all.ngs.1.sorted.bam
rm UL_all.ngs.1.sam
samtools index UL_all.ngs.1.sorted.bam
pilon --genome UL_all.ngs.1.fasta --frags UL_all.ngs.1.sorted.bam --output UL_all.ngs.2.fasta --fix snps,indels

bowtie2-build --threads 12 UL_all.ngs.2.fasta UL_all.ngs.2.fasta
samtools faidx UL_all.ngs.2.fasta
bowtie2 -x UL_all.ngs.2.fasta -1 tjngs1_1.clean.fastq -2 tjngs1_2.clean.fastq --end-to-end --fast -p 30 --no-mixed --no-discordant -S UL_all.ngs.2.sam
samtools sort -@ 8 UL_all.ngs.2.sam -o UL_all.ngs.2.sorted.bam
rm UL_all.ngs.2.sam
samtools index UL_all.ngs.2.sorted.bam
pilon --genome UL_all.ngs.2.fasta --frags UL_all.ngs.2.sorted.bam --output UL_all.ngs.3.fasta --fix snps,indels