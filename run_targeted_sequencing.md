# Running on targeted sequencing data


This function leverages off-target reads from pull-down experiments
(exome or targeted panels, including clinical panels) to derive
genome-wide copy-number profiles. 

This drastically increase the genome
coverage of the copy-number profiles (as typically panels cover a few
tens of MB at most) but should complement
copy-number profiles based on on-target reads, as these carry
allele-specific signal (heterozygous SNPs) and have high
local discriminatory power due to the high read depth on the targets.

This function can also be used on whole-exome data for which the on-target-based
copy-number profiles with ASCATv3 are too noisy; or in the case of
inbred mice, for which there are too little heterozygous SNPs to infer the allele-specific profiles. 


## Typical run for human or mouse


### Minimal with default values



#### Human

```{r}
library(ASCAT.sc)

res <- run_targeted_sequencing(tumour_bams=bams, #full paths to your BAMs
                               bed_file=bed, #your bed file definition of the targets
                               sex=rep("female",length(bams)),#sex of bam's patient
                               chrstring_bam="chr",#string for contig names
                               allchr=paste0("chr",c(1:22,"X", "Y")),#contig names
							   build="hg38", #build 
                               normal_bams=NULL) #path to normal_bams 
```


#### Mouse


So far, there are precomputed tracks for mouse mm39 only.


```{r}
library(ASCAT.sc)

res <- run_targeted_sequencing(tumour_bams=bams, #full paths to your BAMs
                               bed_file=bed, #your bed file definition of the targets
                               sex=rep("female",length(bams)),#sex of bam's patient
                               chrstring_bam="chr",#string for contig names
                               allchr=paste0("chr",c(1:22,"X", "Y")),#contig names
							   build="mm39", #build 
                               normal_bams=NULL) #path to normal_bams 
```


### Other parameters

You can change purity/ploidy values to consider; add padding around the regions in
the bed definition to remove more on-target reads; change binsize
which defines the resolution; and change the number of cores used
durig parallelisation.



```{r}
library(ASCAT.sc)

res <- run_targeted_sequencing(tumour_bams=bams, #full paths to your BAMs
                               bed_file=bed, #your bed file definition of the targets
                               allchr=paste0("",c(1:22,"X","Y")),
                               sex=rep("female",length(bams)),
                               chrstring_bam="",
							   build="hg19",
                               purs = seq(0.1, 1, 0.01),#purity values to search from
                               ploidies = seq(1.7,5, 0.01),#ploidy values to search from
                               maxtumourpsi=5,#maximum tumour ploidy to consider
                               bed_padding=1000, #added bases toremove on target regions
                               binsize=500000,#bin size - decrease asdepth increases
                               normal_bams=NULL, #paths to diploid bam files
                               MC.CORES=8)#number of cores to use
```


### Genome builds

Current builds included are human hg19 and hg39, as well as mouse
mm39. 

To be done: add function to derive these for any genome/fasta.


## Derive bins, GC and regions to exclude from panel of normals

Preparing reference files for each genome requires relatively involved R code. 

Here we provide simplified R code to derive:

1) genomic bins
2) GC content in each bin
3) a bed file with all the regions to
exclude from the analyses, these will include on-target and "bad
regions" in terms of how noisy they are in diploid samples.


You will need: 

1) a fasta file for your reference genome
2) a panel of normal diploid bam files (ideally from females or exclude chrX/Y) , the larger the better (!watch
out for tumor contaminant!)



```{r}
library(ASCAT.sc)
library(Biostrings)

fasta <- "/PATH/TO/YOUR/REFERENCE/GENOME/fasta.fa"

REFGENOME <- Biostrings::readDNAStringSet(fasta, format = "fasta")
CHRS = paste0("", c(1:19, "X")) #contig names
REFGENOME <- lapply(1:length(CHRS),function(x) REFGENOME[[x]]) #make sure contigs in same order in your fasta as CHRS
names(REFGENOME) <- CHRS
allchr <- ALLCHR <- CHRS
LENGTHCHR <- sapply(REFGENOME,length)
WINDOW <- 5000


## Derive bins
lSe <- lapply(ALLCHR,function(chr)
{
    cat(".")
    getStartsEnds(window=WINDOW,
                  chr=chr,
                  lengthChr=LENGTHCHR[chr],
                  dna=REFGENOME)
})
names(lSe) <- ALLCHR

## Derive GC content within bins
lGCT <- lapply(ALLCHR,function(chr)
{
    cat(".")
    gcT <- gcTrack(chr,lSe[[chr]]$starts,
                   lSe[[chr]]$ends,
                   dna=REFGENOME)
})
names(lGCT) <- ALLCHR

## Derive bed file from exome/targeted data

normal_bams <-c("/path/to/diploid.bam1.bam",
"/path/to/diploid.bamiminus1.bam",
"/path/to/diploid.bami.bam",
"/path/to/diploid.bamiplus1.bam",
"/path/to/diploid.bamN.bam")

allchr <- ALLCHR
MC.CORES <- 10
allTracks <- mclapply(normal_bams,
                      function(bamfile)
                      {
                          cat(".")
                          lCTS.tumour <- lapply(paste0("", allchr),
                                                function(chr) getCoverageTrack(bamPath = bamfile,
                                                                               chr = chr,
                                                                               lSe[[chr]]$starts,
                                                                               lSe[[chr]]$ends,
                                                                               mapqFilter = 30))
                      },
                      mc.cores = MC.CORES)


rr <- do.call("cbind",lapply(allTracks,function(x) unlist(lapply(x,function(y) y$records))))
rranks <- apply(rr,2,rank)
rranks.n <- rranks
NN <- nrow(rranks)
for(i in 1:ncol(rranks)) rranks.n[,i] <- rranks.n[,i]/(NN+1-rranks.n[,i])
rs <- rowSums(log(rranks.n))

llS <- sapply(1:length(lSe),function(x) length(lSe[[x]]$starts))
lInds <- lapply(1:length(lSe),function(x) if(x==1) 1:length(lSe[[x]]$starts) else 1:length(lSe[[x]]$starts)+sum(llS[1:(x-1)]))


## plot the density of the rank-products and identify the thresholds to remove the tails where outliers are
plot(density(rs))

## ---------------------------------##
## set thresholds: change here start.
## ---------------------------------##
threshold_low <- -40
threshold_high <- 100
## ---------------------------------##
## set thresholds: change here end.
## ---------------------------------##

lExclude <- lapply(1:length(lSe),function(x)
{
    cond <- rs[lInds[[x]]]< threshold_low | rs[lInds[[x]]]>threshold_high
    list(starts=lSe[[x]]$starts[cond],
         ends=lSe[[x]]$ends[cond])
})
bed <- do.call("rbind",lapply(1:length(lExclude),function(x)
{
    data.frame(chr=x,start=lExclude[[x]]$starts,end=lExclude[[x]]$ends)
}))
write.table(bed,file="bed.fasta.targetedexome.bed",
                sep="\t",
                col.names=F,
                row.names=F,
                quote=F)


```
