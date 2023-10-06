# Manual refitting of the profiles


## Fix the copy-number of two large segments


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
