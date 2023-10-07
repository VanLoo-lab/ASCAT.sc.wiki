# Manual refitting of the profiles

Because of the ambiguous nature of copy-number profile fitting (the
system is undetermined), manually reviewing and refitting copy-number
profiles is crucial in ASCAT.sc. This is especially important when
fitting total copy-number as many solutions of copy-number +N or -N
will be local optima for the distance to integers.

This is also true for allele-specific copy-number calling, although
the BAF adds a constrain that restricts the space to xN or /N
solutions.

Therefore, in ASCAT.sc, there is an automated refitting that was
trained on total copy-number profiles from WGS. However, this also can
make mistakes and manual refitting is thus required. We provide
two main functions for this: 

- one that allows users to fix the total
copy-number of two large copy-number segments (they should have
differnet number of copies)

- and one that allows users to ask for shifts in ploidy (+1 or -1) from
the current fit.

## Fix the copy-number of two large segments

We recommend having a look at the pdf with all the profiles and for
each sample if needed, running this function, where two large segments
are selected and their copy-number is user-defined such that the whole
profile will be refitted to match those.

The user can first load the res object that is automatically output to
the output directory when running ASCAT.sc; then select the index of
the sample to be refitted; and run the refitting function. 

```{r}
library(ASCAT.sc)

# Load output object of first run
load("res_object_PROJECTNAME.Rda")

# nn: index of the sample to refit in the outputs
nn <- 1

# plot automated refitting solution
plotSolution(res$allTracks.processed[[nn]],
             purity=res$allSolutions.refitted.auto[[nn]]$purity,
             ploidy=res$allSolutions.refitted.auto[[nn]]$ploidy,
             gamma=.55)

# refit from two largest segments on chr2 (3 copies) and chr11 (6 copies)
res <- run_any_refitProfile(res,
                            sample_indice=nn,
                            chr1="chr2",
                            ind1=NA,
                            n1=3,
                            chr2="chr11",
                            ind2=NA,
                            n2=6,
                            CHRS=c(1:22,"X","Y"),
						    outdir="./",
                            gridpur=seq(-.05,.05,.01),
                            gridpl=seq(-.1,.2,.01))

# plot new solution (adapt width of device)
#pdf("refitted.pdf",width=15,height=4)
plotSolution(res$allTracks.processed[[nn]],
             purity=res$allSolutions.refitted.manual[[nn]]$purity,
             ploidy=res$allSolutions.refitted.manual[[nn]]$ploidy,
             gamma=.55)#0.55 for arrays; 1 for sequencing
#dev.off()
```


Running the function will write the refitted profile in outdir with
the tag "manual_refit" and the name of the sample.

## Shift the profiles by -1 or +1

```{r}
library(ASCAT.sc)

# Load output object of first run
load("res_object_PROJECTNAME.Rda")

# nn: index of the sample to refit in the outputs
nn <- 1

# plot automated refitting solution
plotSolution(res$allTracks.processed[[nn]],
             purity=res$allSolutions.refitted.auto[[nn]]$purity,
             ploidy=res$allSolutions.refitted.auto[[nn]]$ploidy,
             gamma=.55)

# refit by shifting all profile +1 or -1
res <- run_any_refitProfile_shift(res,
                            sample_indice=nn,
						    shift=1,
	                        CHRS=c(1:22,"X","Y"),
							outdir="./",
                            gridpur=seq(-.05,.05,.01),
                            gridpl=seq(-.1,.2,.01))

# plot new solution (adapt width of device)
#pdf("refitted.pdf",width=15,height=4)
plotSolution(res$allTracks.processed[[nn]],
             purity=res$allSolutions.refitted.manual[[nn]]$purity,
             ploidy=res$allSolutions.refitted.manual[[nn]]$ploidy,
             gamma=.55)#0.55 for arrays; 1 for sequencing
#dev.off()
```

Running the function will write the refitted profile in outdir with
the tag "manual_refit" and the name of the sample.
