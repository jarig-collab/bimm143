# Lab Class 17: Genome Informatics
Joaquin Jalova Arig

> Section 4: Population Scale Analysis \[HOMEWORK\]

One sample is obviously not enough to know what is happening in a
population. You are interested in assessing genetic differences on a
population scale. So, you processed about ~230 samples and did the
normalization on a genome level. Now, you want to find whether there is
any association of the 4 asthma-associated SNPs (rs8067378…) on ORMDL3
expression.

**Q13:** Read this file into R and determine the sample size for each
genotype and their corresponding median expression levels for each of
these genotypes. Hint: The read.table(), summary() and boxplot()
functions will likely be useful here. There is an example R script
online to be used ONLY if you are struggling in vein. Note that you can
find the medium value from saving the output of the boxplot() function
to an R object and examining this object. There is also the medium() and
summary() function that you can use to check your understanding.

``` r
expr <- read.table("https://bioboot.github.io/bggn213_W19/class-material/rs8067378_ENSG00000172057.6.txt")
head(expr)
```

       sample geno      exp
    1 HG00367  A/G 28.96038
    2 NA20768  A/G 20.24449
    3 HG00361  A/A 31.32628
    4 HG00135  A/A 34.11169
    5 NA18870  G/G 18.25141
    6 NA11993  A/A 32.89721

``` r
nrow(expr)
```

    [1] 462

``` r
table(expr$geno)
```

    A/A A/G G/G 
    108 233 121 

**Q14:** Generate a boxplot with a box per genotype, what could you
infer from the relative expression value between A/A and G/G displayed
in this plot? Does the SNP effect the expression of ORMDL3? Hint: An
example boxplot is provided overleaf – yours does not need to be as
polished as this one.

``` r
library(ggplot2)

ggplot(expr, aes(geno, exp, fill = geno)) +
  geom_boxplot(notch = TRUE) +
  labs(x = "Genotype", y = "Expression") +
  theme(legend.position = "none")
```

![](Class17_files/figure-commonmark/unnamed-chunk-4-1.png)

Yes, the SNP likely affects the expression of ORMDL3, and having the G
allele is associated with the reduced expression of ORMDL3. Since the
notches do not overlap, this suggests that the difference is
significant.
