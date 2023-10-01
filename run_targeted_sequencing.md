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
