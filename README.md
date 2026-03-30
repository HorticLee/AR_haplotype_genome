All the codes for the genome analysis.
## 1.0 Genome survey
We used Genomescope 2.0 to conduct the genome survey with HiFi reads
### First, Jellfish was used to count the k-mers with this command:
```bash
jellyfish count -C -c 8 -m 21 -s 64G -t 10 HiFi.reads.fasta.gz -o AR.count
jellyfish histo -t 10 -l 1 -h 1000000 AR.count> AR.histo
```
### Then, the reads.histo was used to do genome survey  by genomescope2(https://github.com/tbenavi1/genomescope2.0)
```bash
# Please follow the instructions to install and make genomescope.R available.
genomescope.R -i AR.histo  -k 21 -p 4 -o ./ > log.txt 
```
### Smudgeplot analysis(https://github.com/KamilSJaron/smudgeplot)
```bash
FastK -v -t8 -k21 -M96 -T4 HiFi.reads.fasta.gz -NAR  
Histex -h1:50000 -G AR >AR.k21.hist
smudgeplot.py hetmers -L 5 -t 8 --verbose -o AR_k21_pairs AR.ktab 
smudgeplot.py plot -t AR -o AR_smudgeplot AR_k21_pairs_text.smu 
```
## 2.0 Genome assembly
First, Hifiasm(https://github.com/chhylp123/hifiasm)  was used to conduct the hap1 and hap2 genome assembly
```bash
hifiasm -o AR.asm -t 64 -h1 hic.R1.fq.gz -h2 hic.R2.fq.gz HiFi.reads.fasta.gz
```
## 3.0 HiC assembly
Merge hap1.asm.p_ctg.fa and hap2.asm.p_ctg.fa as AR.contigs.fa, and mark hap1 and hap2 by contig names.

Process the HiC reads using juicer pipleline and generate the "Merged_nodup.txt" (https://github.com/aidenlab/juicer) for AR.contigs.fa.
```bash
bwa index AR.contigs.fa
./generate_site.py MboI AR.contigs AR.contigs.fa
fastalength AR.contigs.fa |awk '{print$2"\t"$1}'  >chrom.sizes

./scripts/juicer.sh -t 50 -d ./ -s MboI -p ./references/chrom.sizes -z references/AR.contigs.fa -y references/AR.contigs.fa_MboI.txt -D ./
```
Scaffolding using the 3D-DNA pipeline
```bash
run-asm-pipeline.sh -r 0 AR.contigs.fa Merged_nodup.txt
```
Fine-tuning the genome assembly using juicerbox and generate the final file
```bash
run-asm-pipeline-post-review.sh -r AR.assembly AR.contigs.fa Merged_nodup.txt
```
The final genome file of hap1 and hap2, in addition to the unanchored scaffolds, will be obtained.
	   
## 4.0 Genome annotation
### homolog annotation
```bash
GeMoMa-1.9.jar  CLI GeMoMaPipeline threads=32 outdir=result/  GeMoMa.Score=ReAlign AnnotationFinalizer.r=NO o=true t=ref.genome.fasta i=AR r=MAPPED ERE.s=FR_UNSTRANDED ERE.m=RNA.bam a=homo.gff  g=homo.fa
```
### denovo gene annotation
```bash
bam2hints  -intronsonly  --in=RNA.bam --out=hints.gff
augustus   --species=AR  ref.genome.fasta  --outfile=out.gff  --gff3=on  --uniqueGeneId=true  --hintsfile=hints.gff  --alternatives-from-evidence=false  --alternatives-from-sampling=false   --allow_hinted_splicesites=atac  --extrinsicCfgFile=extrinsic.M.RM.E.W.cfg
SNAP  ./train/in.hmm  ref.genome.fasta  >  snap.zff 
SNAP/SNAP_output_to_gff3.pl  snap.zff   ref.genome.fasta >  snap.out 
gmes_petap/gmes_petap.pl  --ET intron.gff  --sequence ref.genome.fasta   --cores  48  --max_gap  1000	 
trainGlimmerHMM  cds.fa  cds.lst  -i  0,40,100  -d  ./new 
run_glimmerhmm.pl new ref.genome.fasta ./
```
### RNA mapping and PASA
```bash
hisat2 -q --dta-cufflinks -x ref.genome.fasta -1 r1 -2 r2 
cufflinks -p 8 -u --upper-quartile-norm -o  RNA.bam 
Launch_PASA_pipeline.pl  -g ref.genome.fasta  -t transcript.fa  -c  alignAssembly.config  -C  -R  --ALIGNERS  blat,gmap  --CPU  32  --stringent_alignment_overlap 30.0 
pasa_asmbls_to_training_set.dbi  --pasa_transcripts_fasta  pasa_.assemblies.fasta  --pasa_transcripts_gff3  pasa_.pasa_assemblies.gff3 
pasa_to_gff.pl  pasa_.assemblies.fasta.transdecoder.genome.gff3  -o  pasa_.assemblies.fasta.transdecoder.genome.gff 
```
### EVM
```bash
evidence_modeler.pl -G ref.genome.fasta -g gene_predictions.gff -w weights.txt -e transcript_alignments.gff  -p protein_alignments.gff  --exec_dir ./ >out
```
## 5.0 Genome evaluation 

### evaluting the genome/gene sets using BUSCO
```bash
busco -i genome.fa -o genome.busco.out -l ./brassicales_odb10 -m geno --offline
busco -i pro.fa -o gene.busco.out -l ./brassicales_odb10 -m prot --offline
```
### remapping by hifi reads
```bash
pbmm2 align ref.genome.fasta hifi.reads.fasta.gz --sample AR AR.align.bam
```
### Kmer QV by  merquery (https://github.com/marbl/merqury)
```bash
meryl k=21 count threads=64 output read.meryl hifi.reads.fasta.gz
merqury.sh  read.meryl ref.genome.fasta AR_QV
```
### evaluating the genome using LAI

### To obtain raw input files with LTRharvest and LTR_FINDER_parallel:
```bash
gt suffixerator -db ref.genome.fasta -indexname ref.genome.fasta -tis -suf -lcp -des -ssp -sds -dna
gt ltrharvest -index ref.genome.fasta -minlenltr 100 -maxlenltr 7000 -mintsd 4 -maxtsd 6 -motif TGCA -motifmis 1 -similar 90 -vic 10 -seed 20 -seqids yes > genome.fa.harvest.scn
ltr_finder -D 15000 -d 1000 -L 7000 -l 100 -p 20 -C -M 0.9
LTR_retriever -genome ref.genome.fasta -inharvest harvest.scn -infinder finder.scn -threads 10 -trf_path trf_path
LAI -genome genome.fa -intact genome.fa.pass.list -all genome.fa.out
```
switcherro was calculated by calc_switchErr  (https://github.com/tangerzhang/calc_switchErr) pipline

## 6.0 repeat annotation
### MITE
```bash
MITE_Hunter_manager.pl -i ref.genome.fasta -g fa -n 5 -c 20 -S 12345678
```
### ltrharvest
```bash
gt suffixerator -db ref.genome.fasta -indexname fa -tis -suf -lcp -des -ssp -dna && \
gt ltrharvest -index fa.00 -similar 90 -vic 10 -seed 20 -seqids yes -minlenltr 100 -maxlenltr 7000 -mintsd 4 -maxtsd 6 -motif TGCA -motifmis 1 > harvest.scn
```
### ltr_finder
```bash
ltr_finder -D 15000 -d 1000 -L 7000 -l 100 -p 20 -C -M 0.9 ref.genome.fasta> finder.scn
```
### LTR_retriever
```bash
LTR_retriever -genome ref.genome.fasta  -inharvest harvest.scn -infinder finder.scn -threads 60 -trf_path trf_path
```
### RepeatMasker
```bash
cat repeatmasker.lib MITE.lib LTR.lib > combine.lib.
RepeatMasker -lib combine.lib -pa 20 -dir . ref.genome.fasta
```
## 7.0 ncRNA annotation
### tRNA
```bash
tRNAscan-SE  -Q -G ref.genome.fasta  -o  tRNA.out  -f  out
```
### rRNA and sRNA
```bash
cmscan -Z `esl-seqstat --dna ref.genome.fasta | awk '{if($(0)~/^Total/) print $(4)*2/1000000;}'` --cut_ga --rfam --nohmmonly --tblout Rfam.out --cpu 20 --fmt 2 --clanin Rfam.clanin Rfam.cm Rfam.out  -t
rfam_to_gff.pl ref.genome.fasta Rfam.out out.gff 
```
## 8.0  comparative genomic analysis 
### generate orthogroups gene sets using orthomcl software
```bash
orthomclInstallSchema config orthomcl.log
orthomclBlastParser blast_result fasta >> similarSequences.txt
orthomclLoadBlast mysql.config similarSequences.txt
orthomclPairs mysql.config orthomcl.log cleanup=no
orthomclDumpPairsFiles mysql.config orthomcl.log
/mcl  mclInput --abc -o result.out -I 1.5
```
### construct the species tree using raxml
```bash
raxmlHPC-PTHREADS-SSE3 -s species.phy -n cinevo -m PROTGAMMALGX -f a -x 12345 -p 12345 -# 100 -T 60 -o AR
```
### positive_selection
```bash
codeml ctl
```
### divergence_time
```bash
mcmctree mcmctree_n.ctl 
```
### expansion_contraction
```bash
cafe tree in.tree load -i in.tab -p 0.05 -t 4 -l cafe.log
```
### WGD
```bash
MCScanX ./gene
python synonymous_calc.py3 paralogous.pep paralogous.cds > out.ks
```
