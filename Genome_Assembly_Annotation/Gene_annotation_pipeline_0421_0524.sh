#Coleochaete nitellarum genome project


################################################################## Gene annotation ##################################################################

#MAKER-P pipeline
#https://github.com/Joseph7e/MAKER-genome-annotations-tutorial


#Homologous annotation
#GeMoMa
GeMoMa GeMoMaPipeline threads=60 outdir=GeMoMa GeMoMa.Score=ReAlign AnnotationFinalizer.r=NO o=true t=Coleochaete.genome.v2.softmask.fasta \
	r=MAPPED ERE.m=Transcript/merge.sorted.bam \
	s=own i=Arabidopsis a=database/Arabidopsis.gff g=database/Arabidopsis.fasta \
	s=own i=Aristolochia a=database/Aristolochia.gff g=database/Aristolochia.fasta \
	s=own i=Chlamydomonas a=database/Chlamydomonas.gff g=database/Chlamydomonas.fasta \
	s=own i=Chlorokybus a=database/Chlorokybus.gff g=database/Chlorokybus.fasta \
	s=own i=Klebsormidium a=database/Klebsormidium.gff g=database/Klebsormidium.fasta \
	s=own i=Marchantia a=database/Marchantia.gff g=database/Marchantia.fasta \
	s=own i=Mesostigma a=database/Mesostigma.gff g=database/Mesostigma.fasta \
	s=own i=Mesotaenium a=database/Mesotaenium.gff g=database/Mesotaenium.fasta \
	s=own i=Penium a=database/Penium.gff g=database/Penium.fasta \
	s=own i=Physcomitrium a=database/Physcomitrium.gff g=database/Physcomitrium.fasta \
	s=own i=Spirogloea a=database/Spirogloea.gff g=database/Spirogloea.fasta \
	s=own i=Zygnema a=database/Zygnema.gff g=database/Zygnema.fasta \
	-Xmx128G Extractor.r=true

#Genomethreader
gth -genomic ../Coleochaete.genome.v2.softmask.fasta -cdna ../database/*.cds -cdnaforward -gff3out -intermediate -o softmask.gff3 -force
gth -genomic ../Coleochaete.genome.v2.softmask.fasta -protein ../database/*.pep -cdnaforward -gff3out -intermediate -o softmask.gff3 -force

#Exonerate
exonerate --model protein2genome -t ../Coleochaete.genome.v2.softmask.fasta -q ../database/*.pep --showalignment no -n 1 -g --showtargetgff --targetchunkid [1..12] --targetchunktotal 12 > exonerate_1.gff


#Transcriptome annotation
#https://github.com/PASApipeline/PASApipeline/wiki/PASA_comprehensive_db
#http://www.chenlianfu.com/?tag=geneprediction
hisat2-build Coleochaete.genome.v2.softmask.fasta softmask
hisat2 -x ../softmask --no-unal --dta -p 12 -1 A1_1.fq.gz -2 A1_2.fq.gz -S A1.sam
hisat2 -x ../softmask --no-unal --dta -p 12 -1 A4_1.fq.gz -2 A4_2.fq.gz -S A4.sam
hisat2 -x ../softmask --no-unal --dta -p 12 -1 A5_1.fq.gz -2 A5_2.fq.gz -S A5.sam
hisat2 -x ../softmask --no-unal --dta -p 12 -1 B2_1.fq.gz -2 B2_2.fq.gz -S B2.sam
hisat2 -x ../softmask --no-unal --dta -p 12 -1 B3_1.fq.gz -2 B3_2.fq.gz -S B3.sam
hisat2 -x ../softmask --no-unal --dta -p 12 -1 B4_1.fq.gz -2 B4_2.fq.gz -S B4.sam
hisat2 -x ../softmask --no-unal --dta -p 12 -1 Nuohe_solid_culture_polyA_1.fq.gz -2 Nuohe_solid_culture_polyA_2.fq.gz -S polyA.sam
samtools merge -@ 12 merge.bam *.sam
samtools sort -@ 20 merge.bam -o merge.sorted.bam
samtools index merge.sorted.bam
Trinity --genome_guided_bam merge.sorted.bam --max_memory 50G --genome_guided_max_intron 50000 --CPU 40 --jaccard_clip --output Trinity_GG 
Trinity --seqType fq --max_memory 50G \
	--left A1_1.fq.gz,A4_1.fq.gz,A5_1.fq.gz,B2_1.fq.gz,B3_1.fq.gz,B4_1.fq.gz,Nuohe_solid_culture_allRNA_1.fq.gz \
	--right A1_2.fq.gz,A4_2.fq.gz,A5_2.fq.gz,B2_2.fq.gz,B3_2.fq.gz,B4_2.fq.gz,Nuohe_solid_culture_allRNA_2.fq.gz \
	--CPU 40 --trimmomatic --jaccard_clip --output Trinity_de_novo
stringtie merge.sorted.bam -j 5 -f 0.05 -s 5 -c 5 -p 40 -A gene.abund.tab -o stringtie.out.gtf
cufflinks -o ./ -p 40 -b ../../Coleochaete.genome.v2.softmask.fasta -u ../Trinity_GG/merge.sorted.bam

#Build a Comprehensive Transcriptome Database Using Genome-guided and De novo RNA-Seq Assembly and Stringtie gene structure
cat ./Trinity_de_novo/Trinity.fasta ./Trinity_GG/Trinity-GG.fasta > transcripts.fasta
PASA_HOME=/data/yurx/software/PASApipeline.v2.5.3
$PASA_HOME/misc_utilities/accession_extractor.pl < Trinity.fasta > tdn.accs
$PASAHOME/bin/seqclean transcripts.fasta
cp $PASAHOME/pasa_conf/pasa.alignAssembly.Template.txt > ./alignAssembly.config
#edited the pasa database name to '/tmp/sample_mydb_pasa' in alignAssembly.config
$PASAHOME/Launch_PASA_pipeline.pl -c alignAssembly.config  -C -R -g Coleochaete.genome.v2.softmask.fasta \
	-t PASA/transcripts.fasta.clean -T -u transcripts.fasta --ALIGNERS minimap2 --CPU 40 --TDN tdn.accs \
	--trans_gtf ./stringtie/stringtie.out.gtf
/bin/singularity exec -B $PWD pasapipeline.v2.5.3.simg  /usr/local/src/PASApipeline/Launch_PASA_pipeline.pl -c alignAssembly.config -C -R -g genome_sample.fasta -t transcripts.fasta.clean -T -u transcripts.fasta -f FL_accs.txt --ALIGNERS minimap2 --CPU 60 --trans_gtf cufflinks.gtf --TDN tdn.accs --TRANSDECODER
$PASAHOME/scripts/build_comprehensive_transcriptome.dbi -c alignAssembly.config -t transcripts.fasta --min_per_ID 95 --min_per_aligned 30
$PASAHOME/scripts/pasa_asmbls_to_training_set.dbi --pasa_transcripts_fasta PASA.transcript.fasta --pasa_transcripts_gff3 compreh_init_build.gff3


#First round of MAKER pipeline
#Integrate the TE, homolog and transcriptome alignments into MAKER pipeline, execute protein- and est-based annotation
perl GeMoMa2maker.pl /data/yurx/work/Coleochaete/GeMoMa/final_annotation.gff > GeMoMa.maker.gff3
perl PASA2maker.pl /data/yurx/work/Coleochaete/Transcript/final/PASA.transcript.fasta.transdecoder.genome.gff3 > PASA.maker.gff3
mpiexec -n 50 maker
#	model_org		=                                        # must keep this as blank
#	rm_gff			=Coleochaete.genome.v2.fasta.out.gff
#	softmask		=1
#	protein_gff		=GeMoMa.maker.gff3
#	est_gff			=PASA.maker.gff3
#	protein2genome	=1
#	est2genome		=1
gff3_merge -d Coleochaete.genome.v2.maker.output/Coleochaete.genome.v2_master_datastore_index.log
fasta_merge -d Coleochaete.genome.v2.maker.output/Coleochaete.genome.v2_master_datastore_index.log
#rename the output file as round1
mv Coleochaete.genome.v2.all.gff > round1.all.gff3
mv Coleochaete.genome.v2.all.maker.proteins.fasta > round1.all.fasta


#De novo annotation
#Augustus
#Custom-training pipeline	https://blog.csdn.net/u010608296/article/details/111657403
export AUGUSTUS=~/anaconda3/pkgs/augustus-3.2.2-0/
 
$AUGUSTUS/scripts/gff2gbSmallDNA.pl round1.all.gff3 ../Coleochaete.genome.v2.softmask.fasta 1000 trainingSetComplete.gb
#pre-train and filter out bad gene model
$AUGUSTUS/scripts/new_species.pl --species=Coleochaete
etraining --species=Coleochaete --stopCodonExcludedFromCDS=false trainingSetComplete.gb 2> train.err
cat UMtrain.err | perl -pe 's/.*in sequence (\S+): .*/$1/' > UMbadgenes.lst
$AUGUSTUS/scripts/filterGenes.pl UMbadgenes.lst trainingSetComplete.gb > UMgenes.gb
grep '/gene' UMgenes.gb |sort |uniq  |sed 's/\/gene=//g' |sed 's/\"//g' |awk '{print $1}' > UMgeneSet.lst
cd-hit -i UMproSet.lst.fa -o UMproSet.lst.cluster.fa
perl UM_delete.pl > clean2.gff3
$AUGUSTUS/scripts/gff2gbSmallDNA.pl clean2.gff3 ../Coleochaete.genome.v2.softmask.fasta 1000 clean.gb
$AUGUSTUS/scripts/randomSplit.pl Umgenes.new.gb 100
$AUGUSTUS/scripts/new_species.pl --species=Coleochaete_1
#first-train
etraining --species=Coleochaete_1 clean.gb.train > clean.1.out
augustus --species=Coleochaete_1 clean.gb.test | tee clean.1.test.out
#/---------------------------------------------\
#|                 | sensitivity | specificity |
#|---------------------------------------------|
#|nucleotide level |       0.867 |       0.621 |
#\---------------------------------------------/
#/----------------------------------------------------------------------------------------------------------\
#|           |  #pred |  #anno |      |    FP = false pos. |    FN = false neg. |             |             |
#|           | total/ | total/ |   TP |--------------------|--------------------| sensitivity | specificity |
#|           | unique | unique |      | part | ovlp | wrng | part | ovlp | wrng |             |             |
#|----------------------------------------------------------------------------------------------------------|
#|           |        |        |      |                479 |                236 |             |             |
#|exon level |   1015 |    772 |  536 | ------------------ | ------------------ |       0.694 |       0.528 |
#|           |   1015 |    772 |      |  117 |   23 |  339 |  115 |   17 |  104 |             |             |
#\----------------------------------------------------------------------------------------------------------/
#/----------------------------------------------------------------------------\
#|transcript | #pred | #anno |   TP |   FP |   FN | sensitivity | specificity |
#|----------------------------------------------------------------------------|
#|gene level |   172 |   100 |    7 |  165 |   93 |        0.07 |      0.0407 |
#\----------------------------------------------------------------------------/
#optimize parameters and second-train
$AUGUSTUS/scripts/randomSplit.pl clean.gb.train 800
mv clean.gb.train.train clean.gb.onlytrain
$AUGUSTUS/scripts/optimize_augustus.pl --species=Coleochaete_1 --rounds=5 --cpus=16 --kfold=16 clean.gb.train.test --onlytrain=clean.gb.onlytrain --metapars=$AUGUSTUS_CONFIG_PATH/species/Coleochaete_1/Coleochaete_1_metapars.cfg > optimize.1.out
etraining --species=Coleochaete_1 clean.gb.train
augustus --species=Coleochaete_1 clean.gb.test | tee clean.2.test.out
#/---------------------------------------------\
#|                 | sensitivity | specificity |
#|---------------------------------------------|
#|nucleotide level |       0.884 |       0.638 |
#\---------------------------------------------/
#/----------------------------------------------------------------------------------------------------------\
#|           |  #pred |  #anno |      |    FP = false pos. |    FN = false neg. |             |             |
#|           | total/ | total/ |   TP |--------------------|--------------------| sensitivity | specificity |
#|           | unique | unique |      | part | ovlp | wrng | part | ovlp | wrng |             |             |
#|----------------------------------------------------------------------------------------------------------|
#|           |        |        |      |                468 |                233 |             |             |
#|exon level |   1007 |    772 |  539 | ------------------ | ------------------ |       0.698 |       0.535 |
#|           |   1007 |    772 |      |  126 |   22 |  320 |  125 |   16 |   92 |             |             |
#\----------------------------------------------------------------------------------------------------------/
#/----------------------------------------------------------------------------\
#|transcript | #pred | #anno |   TP |   FP |   FN | sensitivity | specificity |
#|----------------------------------------------------------------------------|
#|gene level |   171 |   100 |    8 |  163 |   92 |        0.08 |      0.0468 |
#\----------------------------------------------------------------------------/
#try to third-train with CRF
etraining --species=Coleochaete_1 clean.gb.train --CRF=1 1>train.CRF.out 2>train.CRF.err
etraining --species=Coleochaete_1 --CRF=1 clean.gb.train
augustus --species=Coleochaete_1 clean.gb.test | tee clean.2.test.out.withCRF
#/---------------------------------------------\
#|                 | sensitivity | specificity |
#|---------------------------------------------|
#|nucleotide level |       0.884 |       0.638 |
#\---------------------------------------------/
#/----------------------------------------------------------------------------------------------------------\
#|           |  #pred |  #anno |      |    FP = false pos. |    FN = false neg. |             |             |
#|           | total/ | total/ |   TP |--------------------|--------------------| sensitivity | specificity |
#|           | unique | unique |      | part | ovlp | wrng | part | ovlp | wrng |             |             |
#|----------------------------------------------------------------------------------------------------------|
#|           |        |        |      |                468 |                233 |             |             |
#|exon level |   1007 |    772 |  539 | ------------------ | ------------------ |       0.698 |       0.535 |
#|           |   1007 |    772 |      |  126 |   22 |  320 |  125 |   16 |   92 |             |             |
#\----------------------------------------------------------------------------------------------------------/
#/----------------------------------------------------------------------------\
#|transcript | #pred | #anno |   TP |   FP |   FN | sensitivity | specificity |
#|----------------------------------------------------------------------------|
#|gene level |   171 |   100 |    8 |  163 |   92 |        0.08 |      0.0468 |
#\----------------------------------------------------------------------------/
#try Augustus auto-training pipeline	https://blog.csdn.net/u012110870/article/details/115511733
autoAugTrain.pl --genome=../Coleochaete.genome.v2.softmask.fasta --trainingset=PASA.transcript.fasta.transdecoder.genome.gff3 --species=Coleochaete_auto
#/---------------------------------------------\
#|                 | sensitivity | specificity |
#|---------------------------------------------|
#|nucleotide level |        0.83 |       0.445 |
#\---------------------------------------------/
#/----------------------------------------------------------------------------------------------------------\
#|           |  #pred |  #anno |      |    FP = false pos. |    FN = false neg. |             |             |
#|           | total/ | total/ |   TP |--------------------|--------------------| sensitivity | specificity |
#|           | unique | unique |      | part | ovlp | wrng | part | ovlp | wrng |             |             |
#|----------------------------------------------------------------------------------------------------------|
#|           |        |        |      |                741 |                383 |             |             |
#|exon level |   1343 |    985 |  602 | ------------------ | ------------------ |       0.611 |       0.448 |
#|           |   1343 |    985 |      |  179 |   66 |  496 |  178 |   66 |  139 |             |             |
#\----------------------------------------------------------------------------------------------------------/
#/----------------------------------------------------------------------------\
#|transcript | #pred | #anno |   TP |   FP |   FN | sensitivity | specificity |
#|----------------------------------------------------------------------------|
#|gene level |   338 |   200 |    6 |  332 |  194 |        0.03 |      0.0178 |
#\----------------------------------------------------------------------------/
#It seems the custome-training pipeline is the best choice


#GeneMark-ES
gmes_petap.pl --ES --sequence ../Coleochaete.genome.v2.softmask.fasta --cores 50


#SNAP
#https://github.com/KorfLab/SNAP
mkdir snap1
maker2zff round1.all.gff #this gff3 file also contain genome sequences
fathom -validate genome.ann genome.dna > snap.validate
fathom -categorize 1000 genome.ann genome.dna
fathom -export 1000 -plus uni.*
fathom -validate export.ann export.dna
forge export.ann export.dna
hmm-assembler.pl Coleochaete . > snap.hmm


#Second round of MAKER pipeline
mpiexec -n 50 maker
#	maker_gff		=round1.all.gff #MAKER derived GFF3 file
#	altest_pass		=1
#	protein_pass	=1
#	rm_pass			=1
#	protein2genome	=0
#	est2genome		=0
#	snaphmm=/data/yurx/work/Coleochaete/SNAP/snap1/snap.hmm #SNAP HMM file
gff3_merge -d Coleochaete.genome.v2.maker.output/Coleochaete.genome.v2_master_datastore_index.log
fasta_merge -d Coleochaete.genome.v2.maker.output/Coleochaete.genome.v2_master_datastore_index.log
#rename the output file as round2
mv Coleochaete.genome.v2.all.gff > round2.all.gff3
mv Coleochaete.genome.v2.all.maker.proteins.fasta > round2.all.fasta


#Third round of MAKER pipeline
#SNAP
mkdir snap2
maker2zff round2.all.gff #this gff3 file also contain genome sequences
fathom -validate genome.ann genome.dna > snap.validate
fathom -categorize 1000 genome.ann genome.dna
fathom -export 1000 -plus uni.*
fathom -validate export.ann export.dna
forge export.ann export.dna
hmm-assembler.pl Coleochaete . > snap.hmm
mpiexec -n 50 maker
#	maker_gff		=round1.all.gff #MAKER derived GFF3 file
#	altest_pass		=1
#	protein_pass	=1
#	rm_pass			=1
#	protein2genome	=0
#	est2genome		=0
#	snaphmm			=/data/yurx/work/Coleochaete/SNAP/snap2/snap.hmm #SNAP HMM file
gff3_merge -d Coleochaete.genome.v2.maker.output/Coleochaete.genome.v2_master_datastore_index.log
fasta_merge -d Coleochaete.genome.v2.maker.output/Coleochaete.genome.v2_master_datastore_index.log
#rename the output file as round3
mv Coleochaete.genome.v2.all.gff > round3.all.gff3
mv Coleochaete.genome.v2.all.maker.proteins.fasta > round3.all.fasta


#Fourth(final) round of MAKER pipeline
#SNAP
mkdir snap3
maker2zff round3.all.gff #this gff3 file also contain genome sequences
fathom -validate genome.ann genome.dna > snap.validate
fathom -categorize 1000 genome.ann genome.dna
fathom -export 1000 -plus uni.*
fathom -validate export.ann export.dna
forge export.ann export.dna
hmm-assembler.pl Coleochaete . > snap.hmm
mpiexec -n 50 maker
#	maker_gff		=round1.all.gff #MAKER derived GFF3 file
#	altest_pass		=1
#	protein_pass	=1
#	rm_pass			=1
#	protein2genome	=1
#	est2genome		=1
#	snaphmm			=/data/yurx/work/Coleochaete/SNAP/snap2/snap.hmm #SNAP HMM file
#	gmhmm			=/data/yurx/work/Coleochaete/GeneMark-ES/GeneMark_softmask/output/gmhmm.mod #GeneMark-ES HMM file
#	augustus_species=Coleochaete_1 #Augustus gene prediction species model
#	pred_flank		=1000 #flank for extending evidence clusters sent to gene predictors
#	split_hit		=100000 #length for the splitting of hits (expected max intron size for evidence alignments)
#	single_exon		=1 #consider single exon EST evidence when generating annotations, 1 = yes, 0 = no
gff3_merge -d Coleochaete.genome.v2.maker.output/Coleochaete.genome.v2_master_datastore_index.log
fasta_merge -d Coleochaete.genome.v2.maker.output/Coleochaete.genome.v2_master_datastore_index.log
#Rename the output file as final

#Extract the primary transcripts and split the potential fused genes (artifact!)
#/data/yurx/work/Coleochaete/Annotation_assessment
cp ../maker3/Coleochaete.genome.v2.all.gff > Coleochaete.maker.raw.gff
perl getPrimary.pl Coleochaete.maker.raw.gff > primary.candidate
perl getPrimaryGff.pl Coleochaete.maker.raw.gff primary.candidate > Coleochaete.maker.raw.primary.gff
#Renumber the gff
maker_map_ids --prefix Coln --justify 8 --iterate 1 Coleochaete.maker.raw.primary.gff > id_map
map_gff_ids id_map Coleochaete.maker.raw.primary.gff
gffread -g ../Coleochaete.genome.v2.fasta -y Coleochaete.raw.pep Coleochaete.maker.raw.primary.gff
#Finnally, we got a total of 28423 genes.


#BUSCO analysis
busco -i Coleochaete.raw.pep --offline -l eukaryota_odb10 --download_path busco_downloads/lineages/ --mode prot -o Coleochaete.maker_eukaryota_odb10
###################################################
#	C:97.3%[S:96.1%,D:1.2%],F:1.2%,M:1.5%,n:255	  # 
#	248	Complete BUSCOs (C)			   			  #
#	245	Complete and single-copy BUSCOs (S)	      #
#	3	Complete and duplicated BUSCOs (D)	      #
#	3	Fragmented BUSCOs (F)			          #
#	4	Missing BUSCOs (M)			              #
#	255	Total BUSCO groups searched		 		  #
###################################################


#Iso-seq
#https://isoseq.how/getting-started.html
#https://github.com/PacificBiosciences/IsoSeq/blob/master/isoseq-clustering.md
ccs m64284e_240510_111003.subreads.bam ccs.bam --min-rq 0.9 -j 40
#>primer_5p
#GCAATGAAGTCGCAGGGTTG
#>primer_3p
#AAGCAGTGGTATCAACGCAGAGTAC
# generate ccs transcripts
lima ccs.bam primers_nuohe.fasta ccs.fl.bam --isoseq --peek-guess -j 20
isoseq refine ccs.fl.primer_5p--primer_3p.bam primers_nuohe.fasta ccs.flnc.bam --require-polya -j 20
isoseq cluster2 ccs.flnc.bam ccs.transcripts.singletons.bam --singletons -j 20
pbmm2 align --preset ISOSEQ --sort -J 4 -j 8 ~/work/Coleochaete/Coleochaete.genome.v2.fasta ccs.transcripts.singletons.bam ccs.mapped.bam
isoseq collapse ccs.mapped.bam ccs.flnc.bam ccs.gff
# annotate the genome with ccs transcripts
/usr/bin/singularity exec -B $PWD ../pasapipeline.v2.5.3.simg /usr/local/src/PASApipeline/scripts/build_comprehensive_transcriptome.dbi -c alignAssembly.config -t ccs.transcript.fasta
/usr/bin/singularity exec -B $PWD ../pasapipeline.v2.5.3.simg /usr/local/src/PASApipeline/scripts/pasa_asmbls_to_training_set.dbi --pasa_transcripts_fasta database.sqlite.assemblies.fasta --pasa_transcripts_gff3 database.sqlite.pasa_assemblies.gff3
mpiexec -n 50 maker
#	model_org		=                                        # must keep this as blank
#	rm_gff			=Coleochaete.genome.v2.fasta.out.gff
#	softmask		=1
#	est_gff			=database.sqlite.assemblies.fasta.transdecoder.genome.gff3
#	est2genome		=1
gff3_merge -n -g -d Coleochaete.genome.v2.maker.output/Coleochaete.genome.v2_master_datastore_index.log
#/data/yurx/work/Coleochaete/Annotation_assessment/isoseq
# fix the MAKER-derived gff3 into PASA-recognized format
perl split.pl Coleochaete.maker.raw.gff > Coleochaete.maker.raw.fix.gff
perl getPrimary.pl Coleochaete.maker.raw.fix.gff > primary.candidate
perl getPrimaryGff.pl Coleochaete.maker.raw.fix.gff > Coleochaete.maker.raw.primary.fix.gff3
# merge the difference between ccs annotation and raw annotation
perl mergeGff.pl Coleochaete.maker.raw.primary.fix.gff3 1.Isoseq.all.gff > Isoseq.txt
perl split.pl Isoseq.txt > Isoseq.fix.txt
cat Isoseq.fix.txt Coleochaete.maker.raw.primary.fix.gff3 > Coleochaete.maker.raw.primary.fix.Isoseq.gff3
# polish the ccs+raw annotation with ccs transcripts twice
/usr/bin/singularity exec -B $PWD ~/work/Coleochaete/Transcript/pasapipeline.v2.5.3.simg /usr/local/src/PASApipeline/misc_utilities/pasa_gff3_validator.pl Coleochaete.maker.raw.primary.fix.Isoseq.gff3
/usr/bin/singularity exec -B $PWD ~/work/Coleochaete/Transcript/pasapipeline.v2.5.3.simg /usr/local/src/PASApipeline/scripts/Load_Current_Gene_Annotations.dbi -c alignAssembly.config -g Coleochaete.genome.v2.fasta -P Coleochaete.maker.raw.primary.fix.Isoseq.gff3
/usr/bin/singularity exec -B $PWD ~/work/Coleochaete/Transcript/pasapipeline.v2.5.3.simg /usr/local/src/PASApipeline/Launch_PASA_pipeline.pl -c annotationCompare.txt -A -g  Coleochaete.genome.v2.fasta -t ccs.transcript.fasta.clean --CPU 20 -f ccs.transcript.list --TRANSDECODER --ALIGNERS minimap2
/usr/bin/singularity exec -B $PWD ~/work/Coleochaete/Transcript/pasapipeline.v2.5.3.simg /usr/local/src/PASApipeline/scripts/Load_Current_Gene_Annotations.dbi -c alignAssembly.config -g Coleochaete.genome.v2.fasta -P database.sqlite.gene_structures_post_PASA_updates.76681.gff3
/usr/bin/singularity exec -B $PWD ~/work/Coleochaete/Transcript/pasapipeline.v2.5.3.simg /usr/local/src/PASApipeline/Launch_PASA_pipeline.pl -c annotationCompare.txt -A -g  Coleochaete.genome.v2.fasta -t ccs.transcript.fasta.clean --CPU 20 -f ccs.transcript.list --TRANSDECODER --ALIGNERS minimap2
grep "PASA_UPDATE" database.sqlite.gene_structures_post_PASA_updates.76681.gff3 > PASA_polish.1.txt
sed -r "s/, valid-1.+//gi" PASA_polish.1.txt | sed "s/# PASA_UPDATE://gi" | sed -r "s/,/\t/gi" > PASA_polish.11.txt
perl getGFF.pl PASA_polish.11.txt > Coleochaete.maker.isoseq.gff


#BRAKER3
/usr/bin/singularity exec braker3.sif braker.pl --genome=Coleochaete.genome.v2.softmask.fasta --species=Coleochaete --prot_seq=protein.pep --bam=merge.sorted.bam,ccs.sorted.bam --gff3 --threads 80
