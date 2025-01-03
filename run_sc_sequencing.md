# Running on single-cell or shallow-coverage sequencing data


Here we give examples of parametrisation of the function to run in the
context of different experimental setups.


All the runs will save all the profiles (one per input bam file), a
summary of the purities and ploidies and the corresponding figures to
your output directory. 


## Bulk shallow-coverage whole-genome sequencing

Shallow-coverage WGS can be anything from <0.1X to >10X. If the read depth higher,
we recommend running higher reoslution tools, i.e.
Battenberg or ASCATv3 (faster than Battenberg but lower
resolution and not calling subclonal CNAs), which count reads at SNP positions rather than bins for
the logR.


### Total copy-number profiles

Here is a commented example run for total copy-number calls. Note that
default purities will go down to 10%, but this can be reduced if needed.

```{r}
library(ASCAT.sc)

res <- run_sc_sequencing(tumour_bams=bams, ##vector of full paths to your bam files
                          sex=rep("female",length(bams)), ##sex for each bam
                          binsize=500000, ##bin size - reduce at higher depths
                          purs = seq(0.1, 1, 0.01),##value of purity
                          ploidies = seq(1.7,5, 0.01), ##value of ploidy
                          maxtumourpsi=5, ## maximum tumour poidy considered
                          build="hg19", ##build, either hg19 or hg38
                          MC.CORES=1,##how many cores to use
                          outdir="/path/to/your/output/directory/",
                          projectname="name_of_your_project")

```




### Allele-specific copy-number 


The first step before running this mode is to gather phasing
information across 1000G SNPs and the allele counts at those positions
within each single cells.

This can be done by running the first steps of the Battenberg
pipeline. It provides all the positions and the reference files for
phasing; runs alleleCounter to get allele counts from the BAMs and
then leverages Beagle5 to phase heterozygous SNPs.

ASCAT.sc takes the phased VCFs and allele count files as input to
derive allele-specific copy-number from the single cells.


```{r}
library(ASCAT.sc)


## paths to the phases
## this can either be: 1) if each bam is from another patient, a list of the same length as the number of bams
## for which each element is a character vector of full paths to the
## phased vcfs; or 2) if all the
## bams are from the same patient a list of length 1 with the first
## element being a character vector of full paths to the phased VCFs.
## Example:
path_to_phases=lapply(samplenames, function(SAMPLENAME)
{
	paste0("/path/to/phases/",SAMPLENAME,"_phased/",SAMPLENAME,
        ".chr",c(1:22,"X","X_par1","X_par2"),".phased.ref.vcf.gz")
})


## paths to the allele counts
## a list of the same length as the number of bams. each element is a
## character vector to the full paths to the allele count files for
## each BAM. Example:
list_ac_counts_paths=lapply(samplenames, function(SAMPLENAME)
{
    paste0("/path/to/allelecounts/",SAMPLENAME,"/",SAMPLENAME,
           ".chr",c(1:22,"X"),".allelefreq.txt")
})


res <- run_sc_sequencing(tumour_bams=bams,
                         allchr=paste0("chr",c(1:22,"X", "Y")),
                         sex=rep("male",length(bams)),
                         binsize=500000,
                         chrstring_bam="chr",
                         purs = seq(0.01, 1, 0.001),
                         ploidies = seq(1.7,5, 0.01),
                         maxtumourpsi=5,
                         build="hg38",
                         MC.CORES=1,
                         outdir="/path/to/output/",
                         projectname="ctdna_project",
                         segmentation_alpha=0.01,
                         path_to_phases=path_to_phases,
                         list_ac_counts_paths=list_ac_counts_paths,
                         predict_refit=TRUE,
                         multipcf=FALSE)
```						 
						 
						 
## Single-cell whole-genome sequencing							 

For running on single cells, follow the same instructions as for
shallow-coverage sequencing, except:

set the purity estimates to be close to 1. The grid search needs at
least two values so something like purs=seq(0.999,1,.001) would work.

Ideally, also provide a single bam per cell. There is
also a function for bam files from the 10X Genomics CNV platform, but this was
discontinued. So here we work with 1 BAM/cell.


### Total copy-number profiles

Example:


```{r}

library(ASCAT.sc)

res <- run_sc_sequencing(tumour_bams=bams, ##vector of full paths to your bam files
                          sex=rep("female",length(bams)), ##sex for each bam
                          allchr=paste0("chr",c(1:22,"X", "Y")),
                          binsize=500000, ##bin size - reduce at higher depths
                          purs = seq(.999, 1, 0.001),##value of purity
		 			      chrstring_bam="chr",
                          ploidies = seq(1.7,5, 0.01), ##value of ploidy
                          maxtumourpsi=5, ## maximum tumour poidy considered
                          build="hg38", ##build, either hg19 or hg38
                          MC.CORES=1,##how many cores to use
                          outdir="/path/to/your/output/directory/",
                          projectname="name_of_your_project",
						  multipcf=T)

```


### Allele-specific copy-number 

Add allele counts for each bam and phasing information. 

Follow the same input format as for bulk shallow-coverage WGS (see
above section).


## Run these modes on any organisms


Currently, there are precomputed tracks for human hg19, and hg38, as
well as mouse mm39.

However, if tracks for another build needs to be used, or even another
organism, one can derive the tracks (GC and bin definition) directly
from the fasta file. This is done with the function
*getBins_lSe_GC_from_fasta* as in the example code below.


```{r}
fasta="~/Downloads/GRCm38.primary_assembly.genome.fa.gz"
CHRS = paste0("", c(1:19, "X")) ##contig names
WINDOW=5000##starting WINDOW - expert only - do not change
outdir="./" ## output directory for the tracks
filename_save="mm10" ## name ofthe build
################################################
test=getBins_lSe_GC_from_fasta(fasta,
CHRS=CHRS,
WINDOW=WINDOW,
outdir=outdir,
filename_save=filename_save)
```

Once the function is run, it will produce two .Rda files with the bin
definition and their GC content. These need to be loaded in the global
envrionment before running run_sc_sequencing.

```{r}
################################################
load(file=paste(outdir,"/lGCT_",filename_save,".",WINDOW,".Rda",sep=""))
load(file=paste(outdir,"/lSe_",filename_save,".",WINDOW,".Rda",sep=""))
################################################
```

After loading the tracks, simply run the function with the argument
"build" set to the name of your new build and provide the
corresponding contig names.


```{r}

library(ASCAT.sc)

res <- run_sc_sequencing(tumour_bams=bams, ##vector of full paths to your bam files
                          sex=rep("female",length(bams)), ##sex for each bam
                          allchr=paste0("chr",c(1:19,"X")),
                          binsize=500000, ##bin size - reduce at higher depths
                          purs = seq(.2, 1, 0.01),##value of purity
                          ploidies = seq(1.7,5, 0.01), ##value of ploidy
                          maxtumourpsi=5, ## maximum tumour poidy considered
                          build="mm10", ##build, something other than mm10, hg19 or hg38
                          MC.CORES=1,##how many cores to use
                          outdir="/path/to/your/output/directory/",
                          projectname="name_of_your_project",
						  multipcf=F)

```



## Multipcf - multiple BAM files from the same tumor 

Whether running on shallow-coverage bulk or single-cell data, if
multiple regions/samples from the same patient's tumor were
collected, run each set of BAM files separately through *run_sc_sequencing*
call and set the parameter *multipcf=TRUE*.

This will allow the segmentation to run across all the samples at
once, identify the common breakpoints with higher accuracy and provide
a common set of breakpoints for all the samples from the same tumor. 

You will have to play with the segmentation parameter to get good
results. Typically alpha values as high as 1/4, 1/5 (corresponding to
values of 4 and 5 for multipcf) might be considered.



## Get allele counts with alleleCounter
See alleleCounter.

## Get phasing with Beagle5
See Battenberg. 

## Get phasing from CNA in tumor bulk or pseudo-bulk
This is very useful to keep track of phases across cells and look at
mirrored subclonal allelic imbalances. 

You can construct your own phased VCF where phases can be assumed
*perfect*, i.e. without switch errors and thus phases can be traced
across all samples.

This is done upstream of ASCAT.sc.

ASCAT.sc fits the allele counts within haplotype blocks to infer the BAF of
segments in two different ways: 1) assuming the presence of switch
error (i.e. using small blocks); and 2) assuming perfect phasing from
CNA (using a single block per segment).

Which type of profiles to be used (switch error +/-) depends on which
phasing method was applied upstream. 

In each profile, two values of the BAF are calculated (BAF and
BAF_noswitch), assuming the presence or absence of switch errors in
the phases, respectively. 


## Inputting SV breakpoints


You can now input breakpoints in the run_sc_sequencing with the
argument "svinput". 

For now, it will only work for run_sc_sequencing.

The svinput should be a data.frame with:
- column 1 = contig name (should follow the same logic as argument
allchr); 
- column 2 = breakpoint position.


Example format:

```{r}
svinput=data.frame(chr=c("chr1","chr1","chr1","chr2","chr6"),
                   pos=c(40000000,40100000,120000000,40000000,40000000))
```


