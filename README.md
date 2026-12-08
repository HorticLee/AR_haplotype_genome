All scripts for the haplotype-resolved genome analyses of allotetraploid Asian horseradish.

# 1.0 Genome survey

```bash
## We used Genomescope 2.0 to conduct the genome survey with HiFi reads
## First, Jellfish (v2.3.1) was used to count the k-mers with this command:
jellyfish count -C -c 8 -m 21 -s 64G -t 10 HiFi.reads.fasta.gz -o AR.count
jellyfish histo -t 10 -l 1 -h 1000000 AR.count> AR.histo

## Then, the reads.histo was used to do genome survey by genomescope2 (http://qb.cshl.edu/genomescope/genomescope2.0/)
Rscript genomescope2.0.R -i AR.histo  -k 21 -p 4 -o ./ >log.txt

## Smudgeplot analysis (https://github.com/KamilSJaron/smudgeplot)

FastK -v -t8 -k21 -M96 -T4 HiFi.reads.fasta.gz -NAR
Histex -h1:50000 -G AR >AR.k21.hist
smudgeplot.py hetmers -L 5 -t 8 --verbose -o AR_k21_pairs AR.ktab
smudgeplot.py plot -t AR -o AR_smudgeplot AR_k21_pairs_text.smu
```

# 2.0 Genome assembly
```bash
## hifiasm (v0.25.0) (https://github.com/chhylp123/hifiasm) was used to conduct the hap1 and hap2 genome assembly
hifiasm -o AR.asm -t 64 -h1 hic.R1.fq.gz -h2 hic.R2.fq.gz HiFi.reads.fasta.gz
```

# 3.0 HiC assembly

```bash
## Process the HiC reads using juicer (v1.6.2) (https://github.com/aidenlab/juicer) pipleline and generate the "Merged_nodup.txt" for hap1.asm.p_ctg.fa, hap2.asm.p_ctg.fa, respectively.
## 3.1 hap1
bwa index hap1.asm.p_ctg.fa
./generate_site.py MboI hap1.asm.p_ctg hap1.asm.p_ctg.fa
fastalength hap1.asm.p_ctg.fa | awk '{print$2"\t"$1}' > hap1.chrom.sizes

./scripts/juicer.sh -t 50 -d ./ -s MboI -p ./references/hap1.chrom.sizes -z references/hap1.asm.p_ctg.fa -y references/hap1.asm.p_ctg.fa_MboI.txt -D ./

## Scaffolding using the 3D-DNA (v180922) pipeline
run-asm-pipeline.sh -r 0 hap1.asm.p_ctg.fa hap1.Merged_nodup.txt

## Fine-tuning the genome assembly using Juicebox  (v1.11.08) and generate the final file
run-asm-pipeline-post-review.sh -r hap1.assembly hap1.asm.p_ctg.fa hap1.Merged_nodup.txt

## 3.2 hap2
bwa index hap2.asm.p_ctg.fa
./generate_site.py MboI hap2.asm.p_ctg hap2.asm.p_ctg.fa
fastalength hap2.asm.p_ctg.fa |awk '{print$2"\t"$1}'  >hap2.chrom.sizes
	
./scripts/juicer.sh -t 50 -d ./ -s MboI -p ./references/hap2.chrom.sizes -z references/hap2.asm.p_ctg.fa -y references/hap2.asm.p_ctg.fa_MboI.txt -D ./

## Scaffolding using the 3D-DNA (v180922) pipeline
run-asm-pipeline.sh -r 0 hap2.asm.p_ctg.fa hap2.Merged_nodup.txt

## Fine-tuning the genome assembly using Juicebox  (v1.11.08) and generate the final file
run-asm-pipeline-post-review.sh -r hap2.assembly hap2.asm.p_ctg.fa hap2.Merged_nodup.txt

##The final genome file of hap1 and hap2, in addition to the unanchored scaffolds, will be obtained.
```

# 4.0 Genome annotation
```bash
## homolog annotation
GeMoMa-1.9.jar  CLI GeMoMaPipeline threads=32 outdir=result/  GeMoMa.Score=ReAlign AnnotationFinalizer.r=NO o=true t=ref.genome.fasta i=AR r=MAPPED ERE.s=FR_UNSTRANDED ERE.m=RNA.bam a=homo.gff  g=homo.fa

## denovo gene annotation
bam2hints -intronsonly --in=RNA.bam --out=hints.gff
augustus --species=AR ref.genome.fasta --outfile=out.gff --gff3=on --uniqueGeneId=true --hintsfile=hints.gff --alternatives-from-evidence=false --alternatives-from-sampling=false --allow_hinted_splicesites=atac --extrinsicCfgFile=extrinsic.M.RM.E.W.cfg
SNAP ./train/in.hmm ref.genome.fasta > snap.zff
SNAP/SNAP_output_to_gff3.pl snap.zff ref.genome.fasta > snap.out
gmes_petap/gmes_petap.pl --ET intron.gff --sequence ref.genome.fasta --cores 48 --max_gap 1000	
trainGlimmerHMM cds.fa cds.lst -i 0,40,100 -d ./new
run_glimmerhmm.pl new ref.genome.fasta ./

## RNA mapping and PASA (v2.5.2)
hisat2 -q --dta-cufflinks -x ref.genome.fasta -1 r1 -2 r2
cufflinks -p 8 -u --upper-quartile-norm -o  RNA.bam
Launch_PASA_pipeline.pl -g ref.genome.fasta -t transcript.fa -c alignAssembly.config -C -R --ALIGNERS blat,gmap --CPU 32 --stringent_alignment_overlap 30.0
pasa_asmbls_to_training_set.dbi --pasa_transcripts_fasta pasa_.assemblies.fasta --pasa_transcripts_gff3 pasa_.pasa_assemblies.gff3
pasa_to_gff.pl pasa_.assemblies.fasta.transdecoder.genome.gff3 -o pasa_.assemblies.fasta.transdecoder.genome.gff

## EVM
evidence_modeler.pl -G ref.genome.fasta -g gene_predictions.gff -w weights.txt -e transcript_alignments.gff -p protein_alignments.gff --exec_dir ./ >out
```

# 5.0 Genome evaluation 
```bash
## evaluting the genome/gene sets using BUSCO (v5.8.0)
busco -i genome.fa -o genome.busco.out -l ./brassicales_odb10 -m geno --offline
busco -i pro.fa -o gene.busco.out -l ./brassicales_odb10 -m prot --offline

## remapping by HiFi reads 
pbmm2 align ref.genome.fasta HiFi.reads.fasta.gz --sample AR AR.align.bam

## k-mer QV by Merqury (v1.3) (https://github.com/marbl/merqury)
meryl k=21 count threads=64 output read.meryl HiFi.reads.fasta.gz
merqury.sh read.meryl ref.genome.fasta AR_QV

## evaluating the genome using LAI (https://github.com/oushujun/LTR_retriever)

## To obtain raw input files with genometools and LTR_FINDER_parallel:
gt suffixerator -db ref.genome.fasta -indexname ref.genome.fasta -tis -suf -lcp -des -ssp -sds -dna
gt ltrharvest -index ref.genome.fasta -minlenltr 100 -maxlenltr 7000 -mintsd 4 -maxtsd 6 -motif TGCA -motifmis 1 -similar 90 -vic 10 -seed 20 -seqids yes > genome.fa.harvest.scn
ltr_finder -D 15000 -d 1000 -L 7000 -l 100 -p 20 -C -M 0.9
LTR_retriever -genome ref.genome.fasta -inharvest harvest.scn -infinder finder.scn -threads 10 -trf_path trf_path
LAI -genome genome.fa -intact genome.fa.pass.list -all genome.fa.out

## The phasing quality was calculated by calc_switchErr (https://github.com/tangerzhang/calc_switchErr) pipline
```

# 6.0 repeat annotation
```bash
## MITE-Hunter (v1.0)
MITE_Hunter_manager.pl -i ref.genome.fasta -g fa -n 5 -c 20 -S 12345678

## genometools (v1.6.2)
gt suffixerator -db ref.genome.fasta -indexname fa -tis -suf -lcp -des -ssp -dna && \
gt ltrharvest -index fa.00 -similar 90 -vic 10 -seed 20 -seqids yes -minlenltr 100 -maxlenltr 7000 -mintsd 4 -maxtsd 6 -motif TGCA -motifmis 1 > harvest.scn

## LTR_Finder (v1.07)
ltr_finder -D 15000 -d 1000 -L 7000 -l 100 -p 20 -C -M 0.9 ref.genome.fasta> finder.scn

## LTR_retriever (v2.9.0)
LTR_retriever -genome ref.genome.fasta  -inharvest harvest.scn -infinder finder.scn -threads 60 -trf_path trf_path

## RepeatMasker (v4.1.1)
cat repeatmasker.lib MITE.lib LTR.lib > combine.lib.
RepeatMasker -lib combine.lib -pa 20 -dir . ref.genome.fasta

```


# 7.0 ncRNA annotation
```bash
## tRNA
tRNAscan-SE -Q -G ref.genome.fasta -o tRNA.out -f out

## rRNA and sRNA
cmscan -Z `esl-seqstat --dna ref.genome.fasta | awk '{if($(0)~/^Total/) print $(4)*2/1000000;}'` --cut_ga --rfam --nohmmonly --tblout Rfam.out --cpu 20 --fmt 2 --clanin Rfam.clanin Rfam.cm Rfam.out  -t rfam_to_gff.pl ref.genome.fasta Rfam.out out.gff 
```

# 8.0  comparative genomic analyses

```bash
## generate orthogroups gene sets using OrthoMCL (v2.0.9) software
orthomclInstallSchema config orthomcl.log
orthomclBlastParser blast_result fasta >> similarSequences.txt
orthomclLoadBlast mysql.config similarSequences.txt
orthomclPairs mysql.config orthomcl.log cleanup=no
orthomclDumpPairsFiles mysql.config orthomcl.log
/mcl  mclInput --abc -o result.out -I 1.5

## construct the species tree using RaxML (v8.0.19)
raxmlHPC-PTHREADS-SSE3 -s species.phy -n cinevo -m PROTGAMMALGX -f a -x 12345 -p 12345 -# 100 -T 60 -o AR

##positive_selection
codeml ctl

##divergence_time
mcmctree mcmctree_n.ctl 

##expansion_contraction
cafe tree in.tree load -i in.tab -p 0.05 -t 4 -l cafe.log

##WGD
MCScanX ./gene
python synonymous_calc.py3 paralogous.pep paralogous.cds > out.ks
```
