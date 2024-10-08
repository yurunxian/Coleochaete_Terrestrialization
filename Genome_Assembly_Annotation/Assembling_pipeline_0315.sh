#Coleochaete nitellarum genome project


################################################################## Assembling ##################################################################


# Assemble Revio reads with Hifiasm
# Read number: 4188016
# Total length: 62982534936 bp (~ 39.36 X) 
hifiasm -l 0 --hg-size 1.6g -t 15 -o revio.hg.asm revio.fastq

# Statistics of the assembly
gfatools gfa2fa revio.hg.asm.bp.p_ctg.gfa > revio.hg.asm.bp.p_ctg.gfa.fasta
calculate_n50_n90.pl revio.hg.asm.bp.p_ctg.gfa.fasta
######################
#Total :1512712386 bp#
#N50   :167567     bp#
#N90   :47220      bp#
######################


# Assemble ont ultra-long reads with Nextdenovo
nextDenovo run.cfg
#run.cfg:
#[General]
#job_type = local
#job_prefix = nextDenovo
#task = all
#rewrite = yes
#deltmp = yes
#parallel_jobs = 5
#input_type = raw
#read_type = ont
#input_fofn = input.fofn #0.4g+0.42g/pass.all.fq.gz, 0.4g/pass.all.fq.gz, bnul2/pass.raw.fq.gz, bnul3/pass.raw.fq.gz
#workdir = 01_rundir
#[correct_option]
#read_cutoff = 30k
#genome_size = 1.6g
#sort_options = -m 20g -t 15
#minimap2_options_raw = -t 8
#pa_correction = 3
#correction_options = -p 15
#[assemble_option]
#minimap2_options_cns = -t 8
#nextgraph_options = -a 1
#Info of corrected ont reads
#Types               Count (#)           Bases (bp)  Depth (X)
#Raw                   9188548         145658991939      91.04
#Filtered              7518693          49303370065      30.81
#Clean                 1669855          96355621874      60.22

# Statistics of the assembly
calculate_n50_n90.pl 01_rundir/03.ctg_graph/nd.asm.fasta
######################
#Total :1623898736 bp#
#N50   :27962140   bp#
#N90   :11048711   bp#
######################


# Polish ont-based assembly with NGS reads
cp nd.asm.fasta > UL_all.fasta
cat fsngs1_1.clean.fastq tjngs1_1.clean.fastq > ngs_1.fastq
cat fsngs1_2.clean.fastq tjngs1_2.clean.fastq > ngs_2.fastq
#Read number: 1019929714
#Total length: 152.99 Gp (~ 95.62 X) 
bowtie2-build --threads 12 UL_all.fasta UL_all.fasta
bowtie2 -x UL_all.fasta --end-to-end --fast -p 30 --no-unal --no-mixed --no-discordant -1 ngs_1.fastq -2 ngs_2.fastq -S UL_all.ngs.0.sam
samtools sort -@ 12 UL_all.ngs.0.sam -o UL_all.ngs.0.sorted.bam
samtools index UL_all.ngs.0.sorted.bam
pilon --genome UL_all.fasta --frags UL_all.ngs.0.sorted.bam --output UL_all.ngs.1 --fix snps,indels -Xmx128G --threads 24
# Here we get the polished genome [UL_all.ngs.1.fasta], then repeat the polishing steps TWICE with this new version (UL_all.ngs.1.fasta)
# Statistics of the assembly
calculate_n50_n90.pl UL_all.ngs.3.fasta
######################
#Total :1626189288 bp#
#N50   :28002207   bp#
#N90   :11063569   bp#
######################
sed "s/_pilon//gi" UL_all.ngs.3.fasta > UL_all.ngs.fasta


# Polish NGS-polishing ont-based assembly with Hifiasm assembly
# As there's no reliable HiFi-based polishing software, we decided to directly replace the sequences of NGS-polishing and ont-based assembly with Hifiasm assembly
# Find overlaps between two assemblies
minimap2 -x asm20 -a -o UL_all.revio.asm20.txt -t 40 -N 0 UL_all.ngs.fasta revio.hg.asm.bp.p_ctg.gfa.fasta
# Only hits with a >3000bp length will be considered
# If two Hifiasm contigs have overlap on the ont-based assembly, only process the longer one
perl hifiasm_replace.pl
# Statistics of the assembly
calculate_n50_n90.pl UL_all.ngs.hifi.fasta
################################
#Total  :1627126673 bp         #
#N50    :28012686   bp         #
#N90    :11072013   bp         #
#Replace:1427455828 bp (87.73%)#
################################
# Calculate depth of coverage based on revio reads
minimap2 -t 30 -ax map-hifi -N 0 -o UL_all.ngs.hifi.hifi.sam UL_all.ngs.hifi.fasta revio.fastq
samtools sort -@ 12 UL_all.ngs.hifi.hifi.sam -o UL_all.ngs.hifi.hifi.sorted.bam
samtools depth -a -@ 12 UL_all.ngs.hifi.hifi.sorted.bam > UL_all.ngs.hifi.hifi.depth
# Find out any regions with a > 1000 bp length and a < 5 depth, each two adjacent regions should have a > 500 bp distance
perl depth.low.pl > revio.depth.low.txt
seqtk subseq UL_all.ngs.hifi.fasta revio.depth.low.txt > revio.depth.low.fasta
#####################################
#Region number:16789                #
#Total length :257958009 bp (15.85%)#
#####################################
# Replace HiFi-based low_depth regions with corresponding regions of UL_all.ngs.fasta
# This step is to get rid of the bad influnce of single-base misassembly in some Hifiasm contigs which were constructed by only few revio reads
minimap2 -x map-hifi -o revio.depth.low.minimap -t 20 -N 0 UL_all.ngs.fasta revio.depth.low.fasta
perl low_depth_replace.pl > UL_all.ngs.hifi.ngs.fasta
# Statistics of the assembly
calculate_n50_n90.pl UL_all.ngs.hifi.ngs.fasta
################################
#Total  :1626962421 bp         #
#N50    :28009300   bp         #
#N90    :11070688   bp         #
#Replace:1338914309 bp (82.30%)#
################################
# Here we get the final version of contig-level assembly


# Visualization using Jbrowse
samtools faidx UL_all.ngs.hifi.ngs.fasta
bowtie2-build --threads 12 UL_all.ngs.hifi.ngs.fasta UL_all.ngs.hifi.ngs.fasta
bowtie2 -x UL_all.ngs.hifi.ngs.fasta --end-to-end --fast -p 30 --no-unal --no-mixed --no-discordant -1 tjngs1_1.fq.gz -2 tjngs1_2.fq.gz -S UL_all.ngs.hifi.ngs.tj.sam
samtools sort -@ 12 UL_all.ngs.hifi.ngs.tj.sam -o UL_all.ngs.hifi.ngs.tj.sorted.bam
samtools index UL_all.ngs.hifi.ngs.tj.sorted.bam
minimap2 -t 30 -ax map-ont -N 0 -o UL_all.ngs.hifi.ngs.ul.sam UL_all.ngs.hifi.ngs.fasta 0.4g+0.42g/pass.all.fq.gz
samtools sort -@ 12 UL_all.ngs.hifi.ngs.ul.sam -o UL_all.ngs.hifi.ngs.ul.sorted.bam
samtools index UL_all.ngs.hifi.ngs.ul.sorted.bam
minimap2 -t 30 -ax map-hifi -N 0 -o UL_all.ngs.hifi.ngs.hifi.sam UL_all.ngs.hifi.ngs.fasta revio.fastq
samtools sort -@ 12 UL_all.ngs.hifi.ngs.hifi.sam -o UL_all.ngs.hifi.ngs.hifi.sorted.bam
samtools index UL_all.ngs.hifi.ngs.hifi.sorted.bam
# Get into the Jbrowse directory
cd /data/yurx/work/Coleochaete/Jbrowse2/polish
jbrowse add-assembly UL_all.ngs.hifi.ngs.fasta --load copy
jbrowse add-track UL_all.ngs.hifi.ngs.tj.sorted.bam --load copy
jbrowse add-track UL_all.ngs.hifi.ngs.ul.sorted.bam --load copy
jbrowse add-track UL_all.ngs.hifi.ngs.hifi.sorted.bam --load copy
#http://192.168.70.40:1234/?config=polish%2Fconfig.json&


# Pseudo-chromosomes/Scaffolds construction based on Hi-C contact map
seqkit seq UL_all.ngs.hifi.ngs.fasta -w 80 -o genome.fasta
bwa index genome.fasta
python ~/software/juicer-main/misc/generate_site_positions.py DpnII genome genome.fasta
awk 'BEGIN{OFS="\t"}{print $1, $NF}' genome_DpnII.txt > genome.chrom.size
bash ~/software/juicer-main/scripts/juicer.sh -g UL_all -d /data/yurx/work/Coleochaete/HiC -D ~/software/juicer-main -z reference/genome.fasta -y reference/genome_DpnII.txt -p reference/genome.chrom.size -s DpnII --assembly -t 40
mkdir 3d_DNA_analysis && cd 3d_DNA_analysis
~/software/3d-dna-201008/run-asm-pipeline.sh -r 0 ../reference/genome.fasta ../aligned/merged_nodups.txt
# Revise the Hi-C contact map in JuicerBox (genome.0.assembly, genome.0.hic)
~/software/3d-dna-201008/run-asm-pipeline-post-review.sh -r genome.0.review.assembly ../reference/genome.fasta ../aligned/merged_nodups.txt
# Statistics of the assembly
calculate_n50_n90.pl Coleochaete.genome.fasta
########################
#Total   :1626992421 bp#
#N50     :51943191   bp#
#N90     :28503672   bp#
#Scaffold:36+3         #
#Gap     :55+5         #
########################


# Polish the scaffold-level assembly with HiFi reads
# There're unfortunately still some regions remaining unpolished. This is mainly due to the confusing mapping of HiFiasm contigs (see [Line 88]).
# Again, as there's no reliable HiFi-based polishing software, I decided to use Bcftools to call snps and indels from the mapping (no secondary) and correct the most reliable ones of them.
# A site needs to have a >= 10 HiFi depth and a >80% atl frequency. Only snps and indels <= 2bp are processed.
bcftools mpileup LR_sort.bam --fasta-ref ./Coleochaete.genome.fasta -D -Q5 --max-BQ 50 -F0.1 -o25 -e1 --delta-BQ 10 -M99999 | bcftools call -mv | bcftools view -q 0.8:alt1 -i 'DP>10' > snp.vcf
# Regions already been replaced by HiFiasm contigs will not be changed.
perl bcftools.pl > Coleochaete.genome.v2.fasta
# For each scaffold, 4-10kb bases are newly corrected.
# Statistics of the assembly
calculate_n50_n90.pl Coleochaete.genome.v2.fasta
########################
#Total   :1626994245 bp#
#N50     :51943228   bp#
#N90     :28503699   bp#
#Scaffold:36+3         #
#Gap     :55+5         #
########################