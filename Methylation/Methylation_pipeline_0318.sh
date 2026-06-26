#Coleochaete nitellarum genome project


################################################################## Methylation ##################################################################

#Convert fast5 files into a monolithic pod5 file
pod5 convert fast5 ./input/*.fast5 --output converted.pod5
#Run Dorado basecalling, this step calls both GPU and CPU
#check CUDA Driver version and availability of GPUs 
nvidi-smi
#+---------------------------------------------------------------------------------------+
#| NVIDIA-SMI 535.54.03              Driver Version: 535.54.03    CUDA Version: 12.2     |
#|-----------------------------------------+----------------------+----------------------+
#| GPU  Name                 Persistence-M | Bus-Id        Disp.A | Volatile Uncorr. ECC |
#| Fan  Temp   Perf          Pwr:Usage/Cap |         Memory-Usage | GPU-Util  Compute M. |
#|                                         |                      |               MIG M. |
#|=========================================+======================+======================|
#|   0  NVIDIA GeForce RTX 3090        Off | 00000000:4B:00.0 Off |                  N/A |
#| 52%   41C    P8              40W / 350W |     30MiB / 24576MiB |      0%      Default |
#|                                         |                      |                  N/A |
#+-----------------------------------------+----------------------+----------------------+
#|   1  NVIDIA GeForce RTX 3090        Off | 00000000:B1:00.0 Off |                  N/A |
#| 52%   33C    P8              26W / 350W |      3MiB / 24576MiB |      0%      Default |
#|                                         |                      |                  N/A |
#+-----------------------------------------+----------------------+----------------------+
#| Processes:                                                                            |
#|  GPU   GI   CI        PID   Type   Process name                            GPU Memory |
#|        ID   ID                                                             Usage      |
#|=======================================================================================|
#|    0   N/A  N/A      4111      G   /usr/bin/X                                    9MiB |
#|    0   N/A  N/A      4173      G   /usr/bin/gnome-shell                         10MiB |
#+---------------------------------------------------------------------------------------+
#Nanopore reads only contain 5mC info!
dorado download --model all
dorado basecaller hac,5mCG_5hmCG converted.pod5 > ./bam/calls.bam
dorado aligner Coleochaete.genome.v4.fasta calls.bam > align.bam
#Use Modkit to call methylation sites from the bam file
#https://nanoporetech.github.io/modkit/quick_start.html
samtools sort -@ 4 align.bam -o align.sorted.bam
samtools index align.sorted.bam
#detect CpG methylation
#By default, modkit will output a BED row for all genomic positions where there is at least one base modification in the input modBAM.
modkit pileup --combine-strands -t 40 align.sorted.bam ./CpG.ref.bed --log-filepath pileup.log --cpg --ref Coleochaete.genome.v4.fasta
awk '{if ($5>30) print}' CpG.ref.bed | grep "m" > CpG.ref.m.bed
#detect CHG & CHH methylation
modkit pileup -t 40 align.sorted.bam ./CHG.CHH.ref.bed --motif CHG 0 --motif CHH 0 --log-filepath all.log --ref Coleochaete.genome.v4.fasta
awk '{if ($5>30) print}' CHG.CHH.ref.bed | grep "m" > CHG.CHH.ref.m.bed
cat CpG.ref.m.bed CHG.CHH.ref.m.bed > ref.m.bed
perl get_methy_type.pl > Coleochaete.methyl.bed

#####################
#   CG	 61137573  	#
#   CHG	 12175305  	#
#   CHH	 130783    	#
#####################


bedSort final.bedgraph final.sort.bedgraph
wigToBigWig final.sort.bedgraph chrom.sizes final.bw
computeMatrix scale-regions -S final.bw -R gene.bed -b 2000 -a 2000 -p 2 -o final.gene.gz
plotHeatmap -m final.gene.gz -o gene.pdf --yMin 0.94 --yMax 0.96