#Coleochaete nitellarum genome project


################################################################## Assessment ##################################################################

#CRAQ
perl ~/software/CRAQ/src/fetch_size.pl Coleochaete.genome.fasta > Genome.fa.size
mkdir revio && cd revio
minimap2 -ax map-hifi -o hifi.sam -N 0 -t 20 ../Coleochaete.genome.fasta hifi.fasta
samtools sort -@ 12 hifi.sam -o hifi.sorted.bam
rm hifi.sam
bash ~/software/CRAQ/src/runLR.sh -g ../Coleochaete.genome.fasta -z ../Genome.fa.size -1 hifi.sorted.bam
mkdir UL && cd UL
minimap2 -ax map-ont -o ul.sam -N 0 -t 20 ../Coleochaete.genome.fasta hifi.fasta
samtools sort -@ 12 ul.sam -o ul.sorted.bam
rm ul.sam
bash ~/software/CRAQ/src/runLR.sh -g ../Coleochaete.genome.fasta -z ../Genome.fa.size -1 UL_all.ngs.hifi.ngs.ul.sorted.bam
#If user used 'bowtie2' generate shortRead alignment in advance, the '--local'(local alignment) option should be performed for generating clipping signal.
mkdir ngs && cd ngs
bowtie2-build ../Coleochaete.genome.fasta genome
bowtie2 -x genome --local --fast-local -p 40 -1 fsngs1_1.fq.gz -2 fsngs1_2.fq.gz -S fsngs.sam
samtools sort -@ 12 fsngs.sam -o fsngs.sorted.bam
rm fsngs.sam
bash ~/software/CRAQ/src/runSR.sh -g ../Coleochaete.genome.fasta -z ../Genome.fa.size -1 fsngs.sorted.bam
#Note: If "Running core CRAQ programs separately (https://github.com/JiaoLaboratory/CRAQ/blob/main/Doc/steprunREADME.md)", then "SRout/" and "LRout/" should be in the same directory.
bash ~/software/CRAQ/src/runAQI.sh -g ../Coleochaete.genome.fasta -z ../Genome.fa.size -e LRout/LR_eff.size -c SRout/SR_putative.RE.RH -C LRout/LR_putative.SE.SH -d SRout/SR_sort.depth -D LRout/LR_sort.depth
###########################################################################################################
#Chr    	Covered.Rate	Low-confident.Rate  	Avg.CRH 	Avg.CSH   	Avg.CRE(R-AQI)	Avg.CSE(S-AQI)#
#revio+ngs	0.8892      	0.0005064           	0.02854 	0.001230	2.719  (76.19)	0.05349(94.79)#
#ul+ngs 	0.9953   		0.0001709              	0.04090 	0.002460	0.3684 (96.38)	0.01414(98.60)#
###########################################################################################################


#LAI
gt suffixerator -db Coleochaete.genome.fasta -indexname genome -tis -suf -lcp -des -ssp -sds -dna
gt ltrharvest -index genome -minlenltr 1000 -maxlenltr 20000 -similar 85 -vic 10 -seed 20 -seqids yes > genome.fa.harvest.scn
LTR_FINDER_parallel -seq Coleochaete.genome.fasta -threads 10 -harvest_out -size 1000000 -time 300
cat genome.fa.harvest.scn genome.fa.finder.combine.scn > genome.fa.rawLTR.scn
LTR_retriever -genome Coleochaete.genome.fasta -inharvest genome.fa.rawLTR.scn -threads 10 -repeatmasker /data/yurx/anaconda3/envs/GNU/bin/RepeatMasker
LAI -genome Coleochaete.genome.fasta -intact Coleochaete.genome.fasta.pass.list -all Coleochaete.genome.fasta.out -t 12
######################################################################
#Chr         	From	To        	Intact	Total	raw_LAI 	LAI  #
#whole_genome	1   	1626962421	0.0593	0.5399	10.98   	5.35 #
######################################################################



################################################################## Non-coding region Annotation ##################################################################

#RNA annotation
#non-coding RNA
#https://docs.rfam.org/en/latest/genome-annotation.html
wget ftp://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/Rfam.cm.gz
gunzip Rfam.cm.gz
wget ftp://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/Rfam.clanin
cmpress Rfam.cm
#Calculate the database size which is used to assure that the E-values reported by the cmscan program run in the next step are accurate
#Database size = Genome size * 2 / 1000000
cmscan -Z 3254 --cut_ga --rfam --nohmmonly --tblout mrum-genome.tblout --fmt 2 --clanin Rfam.clanin Rfam.cm Coleochaete.genome.v2.fasta > mrum-genome.cmscan
grep -v " = " mrum-genome.tblout > mrum-genome.deoverlapped.tblout
#tRNA
tRNAscan-SE -E -I -o tRNAscan.output -m tRNAscan.stat Coleochaete.genome.v2.fasta
#Done


#Repeat Library Construction-Advanced
#https://weatherby.genetics.utah.edu/MAKER/wiki/index.php/Repeat_Library_Construction-Advanced
#Collection of miniature inverted-repeat transposable elements (MITE) with MITE-Hunter
#This step will take a very long time...
python3 -m MITETracker -g Coleochaete.genome.v2.fasta -w 12 -j MITE
#Among the output files, “Step8_*.fa” and “Step8_singlet.fa” are combined as the putative MITE sequences. This will be named as MITE.lib
cp ~/software/MITE-Tracker/results/MITE/families_nr.fasta ./MITE.lib
gt suffixerator -db Coleochaete.genome.v2.fasta -indexname genome -tis -suf -lcp -des -ssp -sds -dna
#Collection of relatively recent LTR retrotranposons
gt ltrharvest -index genome -out seqfile.out99 -outinner seqfile.outinner99 -gff3 seqfile.gff99 -minlenltr 100 -maxlenltr 6000 -mindistltr 1500 -maxdistltr 25000 -mintsd 5 -maxtsd 5 -motif tgca -similar 99 -vic 10  > seqfile.result99
gt gff3 -sort seqfile.gff99 > seqfile.gff99.sort
#Using LTRdigest to find elements with PPT (poly purine tract) or PBS (primer binding site)
#Download tRNA sequences of Arabidopsis (http://gtrnadb.ucsc.edu/genomes/eukaryota/Athal10/Athal10-summary.html)
#Extract tRNA sequences of Coleochaete from the results of tRNAscan-SE	
perl tRNA_extract.pl > Coleochaete.tRNA
cd-hit -i Coleochaete.tRNA -c 1.00 -o Coleochaete.tRNA.cluster #get 588 tRNA sequences
cat ../RNA-annotation/Coleochaete.tRNA.cluster ../RNA-annotation/araTha1-tRNAs.fa > tRNA_dataset.fa
gt ltrdigest -trnas tRNA_dataset.fa seqfile.gff99.sort genome > seqfile.gff99.dgt
perl ../Custom-Repeat-Library/CRL_Step1.pl -gff seqfile.gff99.dgt
perl ../Custom-Repeat-Library/CRL_Step2.pl --step1 CRL_Step1_Passed_Elements.txt --repeatfile seqfile.out99 --resultfile seqfile.result99 --sequencefile ../Coleochaete.genome.fasta --removed_repeats CRL_Step2_Passed_Elements.fasta
#Outputs:
#CRL_Step2_Passed_Elements.fasta
#Repeat_*.fasta files
#The CRL_Step2_Passed_Elements.fasta file is a FASTA file containing the element sequences without significant sequencing gaps. The Repeat_*.fasta files are small sequence files containing the 50bp flanking upstream or downstream sequence.
mkdir fasta_files
mv Repeat_*.fasta fasta_files
mv CRL_Step2_Passed_Elements.fasta fasta_files
cd fasta_files
perl ../../Custom-Repeat-Library/CRL_Step3.pl --directory /data/yurx/work/Coleochaete/Annotation/long_terminal_repeat/fasta_files/ --step2 CRL_Step2_Passed_Elements.fasta --pidentity 60 --seq_c 25
mv CRL_Step2_Passed_Elements.fasta ..
mv CRL_Step3_Passed_Elements.fasta ..
cd ..
#Identify elements with nested insertions
perl ../Custom-Repeat-Library/ltr_library.pl --resultfile seqfile.result99 --step3 CRL_Step3_Passed_Elements.fasta --sequencefile ../Coleochaete.genome.fasta
cat lLTR_Only99.lib MITE.lib > repeats_to_mask_LTR99.fasta
RepeatMasker -lib repeats_to_mask_LTR99.fasta -nolow -dir ./99 seqfile.outinner99
perl ../Custom-Repeat-Library/cleanRM.pl 99/seqfile.outinner99.out 99/seqfile.outinner99.masked > 99/seqfile.outinner99.unmasked
perl ../Custom-Repeat-Library/rmshortinner.pl 99/seqfile.outinner99.unmasked 50 > 99/seqfile.outinner99.clean
makeblastdb -in Tpases020812DNA.txt -dbtype prot
blastx -query 99/seqfile.outinner99.clean -db Tpases020812DNA.txt -evalue 1e-10 -num_descriptions 10 -out 99/seqfile.outinner99.clean_blastx.out.txt
perl ../Custom-Repeat-Library/outinner_blastx_parse.pl --blastx 99/seqfile.outinner99.clean_blastx.out.txt --outinner seqfile.outinner99
perl ../Custom-Repeat-Library/CRL_Step4.pl -step3 seqfile.result99_CRL_Step3_Passed_Elements.fasta --resultfile seqfile.result99 --innerfile passed_outinner_sequence99.fasta --sequencefile ../Coleochaete.genome.fasta
makeblastdb -in lLTRs_Seq_For_BLAST99.fasta -dbtype nucl
blastn -query lLTRs_Seq_For_BLAST99.fasta -db lLTRs_Seq_For_BLAST99.fasta -evalue 1e-10 -num_descriptions 1000 -out lLTRs_Seq_For_BLAST99.fasta.out
makeblastdb -in Inner_Seq_For_BLAST99.fasta -dbtype nucl
blastn -query Inner_Seq_For_BLAST99.fasta -db Inner_Seq_For_BLAST99.fasta -evalue 1e-10 -num_descriptions 1000 -out Inner_Seq_For_BLAST99.fasta.out
perl ../Custom-Repeat-Library/CRL_Step5.pl --LTR_blast lLTRs_Seq_For_BLAST99.fasta.out --inner_blast Inner_Seq_For_BLAST99.fasta.out --step3 seqfile.result99_CRL_Step3_Passed_Elements.fasta --final LTR99.lib --pcoverage 90 --pidentity 80
# Here we get LTR99.lib

#Collection of relatively old LTR retrotranposons
gt ltrharvest -index genome -out seqfile.out85 -outinner seqfile.outinner85 -gff3 seqfile.gff85 -minlenltr 100 -maxlenltr 6000 -mindistltr 1500 -maxdistltr 25000 -mintsd 5 -maxtsd 5 -vic 10  > seqfile.result85
gt gff3 -sort seqfile.gff85 > seqfile.gff85.sort
gt ltrdigest -trnas tRNA_dataset.fa seqfile.gff85.sort genome > seqfile.gff85.dgt
perl ../Custom-Repeat-Library/CRL_Step1.pl -gff seqfile.gff85.dgt
perl ../Custom-Repeat-Library/CRL_Step2.pl --step1 CRL_Step1_Passed_Elements.txt --repeatfile seqfile.out85 --resultfile seqfile.result85 --sequencefile ../Coleochaete.genome.fasta --removed_repeats CRL_Step2_Passed_Elements.fasta
mkdir fasta_files
mv Repeat_*.fasta fasta_files
mv CRL_Step2_Passed_Elements.fasta fasta_files
cd fasta_files
perl ../../Custom-Repeat-Library/CRL_Step3.pl --directory /data/yurx/work/Coleochaete/Annotation/long_terminal_repeat/fasta_files/ --step2 CRL_Step2_Passed_Elements.fasta --pidentity 60 --seq_c 25
mv CRL_Step2_Passed_Elements.fasta ..
mv CRL_Step3_Passed_Elements.fasta ..
cd ..
perl ../Custom-Repeat-Library/ltr_library.pl --resultfile seqfile.result85 --step3 CRL_Step3_Passed_Elements.fasta --sequencefile ../Coleochaete.genome.fasta
cat lLTR_Only85.lib MITE.lib > repeats_to_mask_LTR85.fasta
RepeatMasker -lib repeats_to_mask_LTR85.fasta -nolow -dir ./85 seqfile.outinner85
perl ../Custom-Repeat-Library/cleanRM.pl 85/seqfile.outinner85.out 85/seqfile.outinner85.masked > 85/seqfile.outinner85.unmasked
perl ../Custom-Repeat-Library/rmshortinner.pl 85/seqfile.outinner85.unmasked 50 > 85/seqfile.outinner85.clean
blastx -query 85/seqfile.outinner85.clean -db Tpases020812DNA.txt -evalue 1e-10 -num_descriptions 10 -out 85/seqfile.outinner85.clean_blastx.out.txt
perl ../Custom-Repeat-Library/outinner_blastx_parse.pl --blastx 85/seqfile.outinner85.clean_blastx.out.txt --outinner seqfile.outinner85
perl ../Custom-Repeat-Library/CRL_Step4.pl -step3 seqfile.result85_CRL_Step3_Passed_Elements.fasta --resultfile seqfile.result85 --innerfile passed_outinner_sequence85.fasta --sequencefile ../Coleochaete.genome.fasta
makeblastdb -in lLTRs_Seq_For_BLAST85.fasta -dbtype nucl
blastn -query lLTRs_Seq_For_BLAST85.fasta -db lLTRs_Seq_For_BLAST85.fasta -evalue 1e-10 -num_descriptions 1000 -out lLTRs_Seq_For_BLAST85.fasta.out
makeblastdb -in Inner_Seq_For_BLAST85.fasta -dbtype nucl
blastn -query Inner_Seq_For_BLAST85.fasta -db Inner_Seq_For_BLAST85.fasta -evalue 1e-10 -num_descriptions 1000 -out Inner_Seq_For_BLAST85.fasta.out
perl ../Custom-Repeat-Library/CRL_Step5.pl --LTR_blast lLTRs_Seq_For_BLAST85.fasta.out --inner_blast Inner_Seq_For_BLAST85.fasta.out --step3 seqfile.result85_CRL_Step3_Passed_Elements.fasta --final LTR85.lib --pcoverage 90 --pidentity 80
# Here we get LTR85.lib
RepeatMasker -lib LTR99.lib -dir . LTR85.lib
perl ../Custom-Repeat-Library/remove_masked_sequence.pl --masked_elements LTR85.lib.masked --outfile FinalLTR85.lib
cat LTR99.lib FinalLTR85.lib > allLTR.lib
cat allLTR.lib MITE.lib > allMITE_LTR.lib

#Collecting repetitive sequences by RepeatModeler
RepeatMasker -lib allMITE_LTR.lib -dir ./Genome/ ../../Coleochaete.genome.v2.fasta
perl DIR_CRL/rmaskedpart.pl ./Genome/Coleochaete.genome.v2.fasta.masked 50 > ./Genome/umseqfile
BuildDatabase -name umseqfile -engine ncbi umseqfile
RepeatModeler -database umseqfile
RepeatClassifier -consensi ./RM_6457.SatMar231731142024/consensi.fa -threads 20
perl ../../Custom-Repeat-Library/repeatmodeler_parse.pl --fastafile consensi.fa.classified --unknowns repeatmodeler_unknowns.fasta --identities repeatmodeler_identities.fasta 
makeblastdb -in Tpases020812 -dbtype prot
blastx -query repeatmodeler_unknowns.fasta -db ..//Tpases020812  -evalue 1e-10 -num_descriptions 10 -out modelerunknown_blast_results.txt
perl ../../Custom-Repeat-Library/transposon_blast_parse.pl --blastx modelerunknown_blast_results.txt --modelerunknown repeatmodeler_unknowns.fasta
mv unknown_elements.txt ModelerUnknown.lib
cat identified_elements.txt repeatmodeler_identities.fasta > ModelerID.lib
cat ../MITE.lib ../allLTR.lib ModelerID.lib Modelerunknown.lib > all.lib


#Classifying TEs
#TE ontology list	https://github.com/oushujun/EDTA/blob/master/util/TE_Sequence_Ontology.txt
#https://github.com/Dfam-consortium/RepeatModeler
RepeatClassifier -consensi all.lib
#https://github.com/zxgsy520/TEclass
TEclassTest.pl all.lib
	#(Abandoned)https://github.com/manisa/ClassifyTE
	#(Abandoned)python generate_feature_file.py -f all.lib -d all_features -o all_features.csv
	#(Abandoned)python evaluate.py -f all_features.csv -n node.txt -d all_features -m ClassifyTE_combined.pkl -a lcpnb
#https://github.com/zhangrengang/TEsorter
TEsorter all.lib
perl TE.pl > all.classified.lib
RepeatMasker -e RMblast -pa 20 -lib all.classified.lib -dir all -gff -small Coleochaete.genome.v2.fasta
###############################################				
# 	Class	Subclass 	Super		% Genome #	
# 					 	family  	(all.lib)#
#    DNA 	Unknown					12.37    #
#transposon TIR			Sola1		2.61	 #
#						MITE		1.63	 #
#						Dada		0.75 	 #
#			Crypton					0.01	 #
#			Helitron				0.15	 #
#			Maverick				0.00	 #
# Retro-	LTR			Gypsy		29.55	 #
#transposon				Unknown		9.53	 #
#						Copia		3.24	 #
#			LINE		Unknown		4.75	 #
#						RTE			2.03	 #
#						L1			1.47	 #
#			SINE		tRNA		1.92	 #
#			PLE			Chlamys		0.17	 #
#			DIRS					0.00	 #
#Simple_repeat						2.87	 #
#Low_complexity						0.25	 #
#Satellite							0.07	 #
#Total								72.01	 #
##############################################
