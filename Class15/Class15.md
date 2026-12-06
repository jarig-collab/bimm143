# Class15
Joaquin Jalova Arig

> > **Q1.** What does the star character accomplish in gunzip \*.faa.gz
> > command here? Ask Barry, or your class neighbor, if you are not
> > sure!

Wildcard, matches anything

> > **Q2.** How many sequences are in this mouse.1.protein.faa file?
> > Hint: Try using grep to figure this out…

57055

> > **Q3.** What happens if you run the above head command without the
> > \> mm-first.fa part?

Lines will be printed on the screen

> > **Q4.** What happens if you were to use two ‘\>’ symbols (i.e. \>\>
> > mm-first.fa)?

It will be saved as mm-first.fa without the output being printed

> > **Q5.** How would you determine how many sequences are in the
> > mm-second.fa file?

grep -c “^\>” mm-second.fa

> > **Q6.** From reading your results into R how many alignments did we
> > generate statistics for in total?

``` r
res <- read.delim("mm-second.x.zebrafish.tsv", header = FALSE)

# Set the colnames
colnames(res) <- c("qseqid", "sseqid", "pident",
                   "length", "mismatch", "gapopen",
                   "qstart", "qend", "sstart",
                   "send", "evalue", "bitscore")

head(res)
```

           qseqid         sseqid pident length mismatch gapopen qstart qend sstart
    1 NP_034603.2 XP_002663941.1 44.444     90       46       1    644  733    295
    2 NP_034603.2 XP_021335885.1 41.667     96       46       2    644  733    295
    3 NP_034603.2 XP_087079376.1 33.333     90       33       2    644  733    295
    4 NP_036084.2 XP_073785644.1 24.265    136       97       1     87  216     18
    5 NP_036084.2 NP_001032795.1 23.392    171      124       2     52  216     53
    6 NP_036084.2 NP_001032763.1 26.573    143       98       3     87  224     87
      send   evalue bitscore
    1  380 4.71e-20     94.4
    2  386 3.44e-18     88.6
    3  357 5.03e-11     66.2
    4  153 1.72e-07     50.4
    5  222 1.74e-07     51.6
    6  227 1.83e-06     48.5

``` r
nrow(res)
```

    [1] 52447

> > **Q7.** Using the ggplot2 package make a histogram of the bitscore
> > values. What do you notice here? Recall that larger bitscores are
> > better. What are the 6 number summary statistics of these bitscore
> > values?

``` r
library(ggplot2)

ggplot(res, aes(bitscore)) +
  geom_histogram(bins = 20)
```

![](Class15_files/figure-commonmark/unnamed-chunk-3-1.png)

``` r
# 6-number summary
summary(res$bitscore)
```

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
       26.2   184.0   225.0   223.3   266.0   897.0 

> > **Q8.** From a new plot determine if there is a straightforward
> > relationship between percent identity (pident) and bitscore
> > (bitscore) for the alignments we generated (i.e. a plot of pident vs
> > bitscore)?

Bitscores are only somewhat related to pident; they take into account
not only the percent identity but also the length of the alignment.

``` r
ggplot(res, aes(pident, bitscore)) +
  geom_point(alpha = 0.09)
```

![](Class15_files/figure-commonmark/unnamed-chunk-5-1.png)

> > **Q9.** Finally, generate the following plot with associated trend
> > line?

Hint: The “alignment length” is in the length column. You could also
estimate it from qend - qstart; why are these two not quite the same?

``` r
ggplot(res, aes(pident * length, bitscore)) +
  geom_point(alpha = 0.1) +
  geom_smooth(method="lm", col="red") +
  labs(x = "Percent Identity * Alignment Length", y = "Bit Score")
```

    `geom_smooth()` using formula = 'y ~ x'

![](Class15_files/figure-commonmark/unnamed-chunk-6-1.png)

``` r
ggplot(res, aes(pident * length, -log(evalue))) +
  geom_point(alpha = 0.1) +
  geom_smooth(method = "lm", color = "red") +
  labs(x = "Percent Identity * Alignment Length", y = "-log(E-value)")
```

    `geom_smooth()` using formula = 'y ~ x'

    Warning: Removed 284 rows containing non-finite outside the scale range
    (`stat_smooth()`).

![](Class15_files/figure-commonmark/unnamed-chunk-7-1.png)

e-values are typically small numbers, more so for good e-values (e.g.,
1e-150). On a normal axis they’d all be squashed together near zero and
look the same. Taking the log “scales” them across orders of magnitude,
and the minus sign flips the direction so that higher means better, the
same as bitscore.
