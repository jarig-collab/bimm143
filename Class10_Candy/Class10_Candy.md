# Class10: Candy Mini-Project
Joaquin Jalova Arig

- [1. Background](#1-background)
- [2. Importing Candy Data](#2-importing-candy-data)
  - [What’s in the dataset?](#whats-in-the-dataset)
  - [What’s your favorite candy?](#whats-your-favorite-candy)
- [3. Exploratory Analysis](#3-exploratory-analysis)
- [4. Overall Candy Rankings](#4-overall-candy-rankings)
  - [Time to add some useful color](#time-to-add-some-useful-color)
- [5. Taking a look at pricepercent](#5-taking-a-look-at-pricepercent)
  - [\[OPTIONAL\]](#optional)
- [6. Exploring the correlation
  structure](#6-exploring-the-correlation-structure)
- [7. Principal Component Analysis](#7-principal-component-analysis)
- [8. Summary](#8-summary)

## 1. Background

In this mini-project, you will explore FiveThirtyEight’s Halloween Candy
dataset. FiveThirtyEight, sometimes rendered as just 538, is an American
website that focuses mostly on opinion poll analysis, politics,
economics, and sports blogging. They recently ran a rather large poll to
determine which candy their readers like best. From their website:
“While we don’t know who exactly voted, we do know this: 8,371 different
IP addresses voted on about 269,000 randomly generated candy matchups”.

## 2. Importing Candy Data

``` r
candy_file <- "candy-data.csv"
```

``` r
candy = read.csv(candy_file, row.names=1)
head(candy)
```

                 chocolate fruity caramel peanutyalmondy nougat crispedricewafer
    100 Grand            1      0       1              0      0                1
    3 Musketeers         1      0       0              0      1                0
    One dime             0      0       0              0      0                0
    One quarter          0      0       0              0      0                0
    Air Heads            0      1       0              0      0                0
    Almond Joy           1      0       0              1      0                0
                 hard bar pluribus sugarpercent pricepercent winpercent
    100 Grand       0   1        0        0.732        0.860   66.97173
    3 Musketeers    0   1        0        0.604        0.511   67.60294
    One dime        0   0        0        0.011        0.116   32.26109
    One quarter     0   0        0        0.011        0.511   46.11650
    Air Heads       0   0        0        0.906        0.511   52.34146
    Almond Joy      0   1        0        0.465        0.767   50.34755

### What’s in the dataset?

The dataset includes all sorts of information about different kinds of
candy. For example, is a candy chocolaty? Does it have nougat? How does
its cost compare to other candies? How many people prefer one candy over
another?

> **Q1.** How many different candy types are in this dataset?

``` r
nrow(candy)
```

    [1] 85

> **Q2.** How many fruity candy types are in the dataset?

``` r
sum(candy$fruity)
```

    [1] 38

### What’s your favorite candy?

One of the most interesting variables in the dataset is `winpercent`.
For a given candy this value is the percentage of people who prefer this
candy over another randomly chosen candy from the dataset (what 538 term
a matchup). Higher values indicate a more popular candy.

> **Q3.** What is your favorite candy (other than Twix) in the dataset
> and what is it’s winpercent value?

A: I like milk duds. Based on the dplyr package below, the winpercent
value is 55.06%

``` r
library(dplyr)
```

    Attaching package: 'dplyr'

    The following objects are masked from 'package:stats':

        filter, lag

    The following objects are masked from 'package:base':

        intersect, setdiff, setequal, union

``` r
candy |> 
  filter(row.names(candy)=="Milk Duds") |> 
  select(winpercent)
```

              winpercent
    Milk Duds   55.06407

> **Q4.** What is the winpercent value for “Kit Kat”?

``` r
candy |> 
  filter(row.names(candy)=="Kit Kat") |> 
  select(winpercent)
```

            winpercent
    Kit Kat    76.7686

> **Q5.** What is the winpercent value for “Tootsie Roll Snack Bars”?

``` r
candy |> 
  filter(row.names(candy)=="Tootsie Roll Snack Bars") |> 
  select(winpercent)
```

                            winpercent
    Tootsie Roll Snack Bars    49.6535

There is a useful `skim()` function in the skimr package that can help
give you a quick overview of a given dataset. Let’s install this package
and try it on our candy data.

``` r
library("skimr")
skim(candy)
```

|                                                  |       |
|:-------------------------------------------------|:------|
| Name                                             | candy |
| Number of rows                                   | 85    |
| Number of columns                                | 12    |
| \_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_   |       |
| Column type frequency:                           |       |
| numeric                                          | 12    |
| \_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_ |       |
| Group variables                                  | None  |

Data summary

**Variable type: numeric**

| skim_variable | n_missing | complete_rate | mean | sd | p0 | p25 | p50 | p75 | p100 | hist |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| chocolate | 0 | 1 | 0.44 | 0.50 | 0.00 | 0.00 | 0.00 | 1.00 | 1.00 | ▇▁▁▁▆ |
| fruity | 0 | 1 | 0.45 | 0.50 | 0.00 | 0.00 | 0.00 | 1.00 | 1.00 | ▇▁▁▁▆ |
| caramel | 0 | 1 | 0.16 | 0.37 | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | ▇▁▁▁▂ |
| peanutyalmondy | 0 | 1 | 0.16 | 0.37 | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | ▇▁▁▁▂ |
| nougat | 0 | 1 | 0.08 | 0.28 | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | ▇▁▁▁▁ |
| crispedricewafer | 0 | 1 | 0.08 | 0.28 | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | ▇▁▁▁▁ |
| hard | 0 | 1 | 0.18 | 0.38 | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | ▇▁▁▁▂ |
| bar | 0 | 1 | 0.25 | 0.43 | 0.00 | 0.00 | 0.00 | 0.00 | 1.00 | ▇▁▁▁▂ |
| pluribus | 0 | 1 | 0.52 | 0.50 | 0.00 | 0.00 | 1.00 | 1.00 | 1.00 | ▇▁▁▁▇ |
| sugarpercent | 0 | 1 | 0.48 | 0.28 | 0.01 | 0.22 | 0.47 | 0.73 | 0.99 | ▇▇▇▇▆ |
| pricepercent | 0 | 1 | 0.47 | 0.29 | 0.01 | 0.26 | 0.47 | 0.65 | 0.98 | ▇▇▇▇▆ |
| winpercent | 0 | 1 | 50.32 | 14.71 | 22.45 | 39.14 | 47.83 | 59.86 | 84.18 | ▃▇▆▅▂ |

> **Q6.** Is there any variable/column that looks to be on a different
> scale to the majority of the other columns in the dataset?

A: Yes, winpercent appears to be on a different scale, which is notably
higher in magnitude compared to the other column variables in the
dataset.

> **Q7.** What do you think a zero and one represent for the
> candy\$chocolate column?

A: The 1s and 0s represent a binary where 1=TRUE, 0=FALSE. In other
words, 1 if a candy contains chocolate and 0 if it does not.

``` r
sum(candy$chocolate)
```

    [1] 37

## 3. Exploratory Analysis

A good place to start any exploratory analysis is with a histogram. You
can do this most easily with the base R function `hist()`.
Alternatively, you can use `ggplot()` with `geom_hist()`. Either works
well in this case and (as always) its your choice.

``` r
library(ggplot2)
```

> **Q8.** Plot a histogram of winpercent values using both base R and
> ggplot2.

``` r
# base R
hist(candy$winpercent)
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-11-1.png)

``` r
# ggplot

ggplot(candy, aes(winpercent,)) +
  geom_histogram(bins=7)
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-11-2.png)

> **Q9.** Is the distribution of winpercent values symmetrical?

A: No, based on the histograms in Q8, the distributions are skewed
right.

> **Q10.** Is the center of the distribution above or below 50%?

A: Based on the code below, the distribution is slighlty below 50% at
47.83%. Since mean \> median, the distribution is skewed right.

``` r
median(candy$winpercent)
```

    [1] 47.82975

``` r
mean(candy$winpercent)
```

    [1] 50.31676

``` r
## or better
summary(candy$winpercent)
```

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
      22.45   39.14   47.83   50.32   59.86   84.18 

> **Q11.** On average is chocolate candy higher or lower ranked than
> fruit candy?

``` r
choc.win  <- candy$winpercent[as.logical(candy$chocolate)]
fruit.win <- candy$winpercent[as.logical(candy$fruity)]

mean(choc.win)
```

    [1] 60.92153

``` r
mean(fruit.win)
```

    [1] 44.11974

> **Q12.** Is this difference statistically significant?

Yes, the p-value is \<\< 0.05

``` r
t.test(choc.win, fruit.win)
```

        Welch Two Sample t-test

    data:  choc.win and fruit.win
    t = 6.2582, df = 68.882, p-value = 2.871e-08
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     11.44563 22.15795
    sample estimates:
    mean of x mean of y 
     60.92153  44.11974 

## 4. Overall Candy Rankings

Let’s use the base R `order()` function together with `head()` to sort
the whole dataset by a variable/column of interest. Or if you have been
getting into the tidyverse and the dplyr package you can use the
`arrange()` function together with `head()` to do the same thing and
answer the following questions:

> **Q13.** What are the five least liked candy types in this set?

A: Nik L Nip, Boston Baked Beans, Chiclets, Super Bubble, Jawbusters

``` r
candy |> arrange(winpercent) |> head(5)
```

                       chocolate fruity caramel peanutyalmondy nougat
    Nik L Nip                  0      1       0              0      0
    Boston Baked Beans         0      0       0              1      0
    Chiclets                   0      1       0              0      0
    Super Bubble               0      1       0              0      0
    Jawbusters                 0      1       0              0      0
                       crispedricewafer hard bar pluribus sugarpercent pricepercent
    Nik L Nip                         0    0   0        1        0.197        0.976
    Boston Baked Beans                0    0   0        1        0.313        0.511
    Chiclets                          0    0   0        1        0.046        0.325
    Super Bubble                      0    0   0        0        0.162        0.116
    Jawbusters                        0    1   0        1        0.093        0.511
                       winpercent
    Nik L Nip            22.44534
    Boston Baked Beans   23.41782
    Chiclets             24.52499
    Super Bubble         27.30386
    Jawbusters           28.12744

> **Q14.** What are the top 5 all time favorite candy types out of this
> set

A: Reese’s Peanut Butter cup, Reese’s Miniatures, Twix, Kit Kat,
Snickers

``` r
candy |> arrange(desc(winpercent)) |> head(5)
```

                              chocolate fruity caramel peanutyalmondy nougat
    Reese's Peanut Butter cup         1      0       0              1      0
    Reese's Miniatures                1      0       0              1      0
    Twix                              1      0       1              0      0
    Kit Kat                           1      0       0              0      0
    Snickers                          1      0       1              1      1
                              crispedricewafer hard bar pluribus sugarpercent
    Reese's Peanut Butter cup                0    0   0        0        0.720
    Reese's Miniatures                       0    0   0        0        0.034
    Twix                                     1    0   1        0        0.546
    Kit Kat                                  1    0   1        0        0.313
    Snickers                                 0    0   1        0        0.546
                              pricepercent winpercent
    Reese's Peanut Butter cup        0.651   84.18029
    Reese's Miniatures               0.279   81.86626
    Twix                             0.906   81.64291
    Kit Kat                          0.511   76.76860
    Snickers                         0.651   76.67378

To examine more of the dataset in this vain we can make a barplot to
visualize the overall rankings. As always we will use an iterative
approach to building a useful visualization by getting a rough starting
plot and then refining and adding useful details in a stepwise process.

> **Q15.** Make a first barplot of candy ranking based on winpercent
> values.

``` r
ggplot(candy) + 
  aes(winpercent, rownames(candy)) +
  geom_col()
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-17-1.png)

> **Q16.** This is quite ugly, use the reorder() function to get the
> bars sorted by winpercent?

``` r
ggplot(candy) +
  aes(winpercent, reorder(rownames(candy), winpercent)) +
  geom_col()
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-18-1.png)

### Time to add some useful color

``` r
my_cols=rep("black", nrow(candy))
my_cols[as.logical(candy$chocolate)] = "chocolate"

my_cols[as.logical(candy$bar)] = "brown"
my_cols[as.logical(candy$fruity)] = "pink"
```

Now let’s try our barplot with these colors. Note that we use
fill=my_cols for `geom_col()`. Experiment to see what happens if you use
col=mycols.

``` r
ggplot(candy) + 
  aes(winpercent, reorder(rownames(candy),winpercent)) +
  geom_col(fill=my_cols) +
  ylab("")
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-20-1.png)

Now, for the first time, using this plot we can answer questions like:

> **Q17.** What is the worst ranked chocolate candy?

A: Sixlets

> **Q18.** What is the best ranked fruity candy?

A: Starburst

## 5. Taking a look at pricepercent

What about value for money? What is the best candy for the least money?
One way to get at this would be to make a plot of `winpercent` vs the
`pricepercent` variable. The `pricepercent` variable records the
percentile rank of the candy’s price against all the other candies in
the dataset. Lower values are less expensive and higher values are more
expensive.

To this plot we will add text labels so we can more easily identify a
given candy. There is a regular `geom_label()` that comes with ggplot2.
However, as there are quite a few candies in our dataset lots of these
labels will be overlapping and hard to read. To help with this we can
use the `geom_text_repel()` function from the **ggrepel** package.

``` r
library(ggrepel)

# How about a plot of win vs price
ggplot(candy) +
  aes(winpercent, pricepercent, label=rownames(candy)) +
  geom_point(col=my_cols) + 
  geom_text_repel(col=my_cols, size=3.3, max.overlaps = 5)
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-21-1.png)

> **Q19.** Which candy type is the highest ranked in terms of winpercent
> for the least money - i.e. offers the most bang for your buck?

A: Reese’s miniatures offers the most bang for buck with the second
highest winpercent and a relatively low pricepercent.

``` r
ord <- order(candy$winpercent, decreasing = TRUE)
head( candy[ord,c(11,12)], n=5 )
```

                              pricepercent winpercent
    Reese's Peanut Butter cup        0.651   84.18029
    Reese's Miniatures               0.279   81.86626
    Twix                             0.906   81.64291
    Kit Kat                          0.511   76.76860
    Snickers                         0.651   76.67378

> **Q20.** What are the top 5 most expensive candy types in the dataset
> and of these which is the least popular?

A: Nik L Nip, Nestle Smarties, Ring pop, Hershey’s Krackel, Hershey’s
Milk Chocolate; Among these, Nik L Nip is the least popular.

``` r
ord <- order(candy$pricepercent, decreasing = TRUE)
head( candy[ord,c(11,12)], n=5 )
```

                             pricepercent winpercent
    Nik L Nip                       0.976   22.44534
    Nestle Smarties                 0.976   37.88719
    Ring pop                        0.965   35.29076
    Hershey's Krackel               0.918   62.28448
    Hershey's Milk Chocolate        0.918   56.49050

``` r
## or using dplyr

candy |>
  arrange(-pricepercent) |> 
  select(pricepercent, winpercent) |> 
  head(n=5)
```

                             pricepercent winpercent
    Nik L Nip                       0.976   22.44534
    Nestle Smarties                 0.976   37.88719
    Ring pop                        0.965   35.29076
    Hershey's Krackel               0.918   62.28448
    Hershey's Milk Chocolate        0.918   56.49050

### \[OPTIONAL\]

> **Q21.** Make a barplot again with `geom_col()` this time using
> pricepercent and then improve this step by step, first ordering the
> x-axis by value and finally making a so called “dot chat” or
> “lollipop” chart by swapping `geom_col()` for `geom_point()` +
> `geom_segment().`

``` r
# Make a lollipop chart of pricepercent
ggplot(candy) +
  aes(pricepercent, reorder(rownames(candy), pricepercent)) +
  geom_segment(aes(yend = reorder(rownames(candy), pricepercent), 
                   xend = 0), col="gray40") +
  geom_point()
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-24-1.png)

## 6. Exploring the correlation structure

Before we dive into PCA in the next section, it’s worth pausing to look
more closely at the correlations between all pairs of variables.

We have already seen that being a chocolate candy tends to imply being
relatively expensive and popular - in other words, these variables are
positively correlated with one another. Here we will examine the
magnitude and direction of all variable pair combinations to see how
they relate to each other more broadly.

The code below calculates the pairwise correlation between all variables
and views the results with the corrplot package to plot a correlation
matrix.

``` r
library(corrplot)
```

    corrplot 0.95 loaded

``` r
cij <- cor(candy)
corrplot(cij)
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-25-1.png)

> **Q22.** Examining this plot what two variables are anti-correlated
> (i.e. have minus values)?

A: Based on the plot, fruity and chocolate are the most anti-correlated,
followed by pluribus and bar.

> **Q23.** Use your corrplot result to make a prediction: which
> variables do you expect will have the largest contributions
> (i.e. loadings) to PC1 (i.e., drive the most separation between
> candies along the first principal component)?

## 7. Principal Component Analysis

Let’s apply PCA using the `prcomp()` function to our candy dataset
remembering to set the `scale=TRUE argument`.

``` r
pca <- prcomp(candy, scale=TRUE)
summary(pca)
```

    Importance of components:
                              PC1    PC2    PC3     PC4    PC5     PC6     PC7
    Standard deviation     2.0788 1.1378 1.1092 1.07533 0.9518 0.81923 0.81530
    Proportion of Variance 0.3601 0.1079 0.1025 0.09636 0.0755 0.05593 0.05539
    Cumulative Proportion  0.3601 0.4680 0.5705 0.66688 0.7424 0.79830 0.85369
                               PC8     PC9    PC10    PC11    PC12
    Standard deviation     0.74530 0.67824 0.62349 0.43974 0.39760
    Proportion of Variance 0.04629 0.03833 0.03239 0.01611 0.01317
    Cumulative Proportion  0.89998 0.93832 0.97071 0.98683 1.00000

Now we can plot our main PCA score plot of PC1 vs PC2.

``` r
plot(pca$x[,1:2])
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-27-1.png)

``` r
# We can change the plotting character and add some color:
plot(pca$x[,1:2], col=my_cols, pch=16)
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-28-1.png)

We can make a much nicer plot with the **ggplot2** package but it is
important to note that ggplot works best when you supply an input
data.frame that includes a separate column for each of the aesthetics
you would like displayed in your final plot. To accomplish this we make
a new data.frame here that contains our PCA results with all the rest of
our candy data. We will then use this for making plots below:

``` r
# Make a new data-frame with our PCA results and candy data
my_data <- cbind(candy, pca$x[,1:3])
```

``` r
p <- ggplot(my_data) + 
        aes(x=PC1, y=PC2, 
            size=winpercent/100,  
            text=rownames(my_data),
            label=rownames(my_data)) +
        geom_point(col=my_cols)

p
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-30-1.png)

Again we can use the **ggrepel** package and the function
ggrepel::geom_text_repel() to label up the plot with non overlapping
candy names like. We will also add a title and subtitle like so:

``` r
p + geom_text_repel(size=3.3, col=my_cols, max.overlaps = 7)  + 
  theme(legend.position = "none") +
  labs(title="Halloween Candy PCA Space",
       subtitle="Colored by type: chocolate bar (dark brown), chocolate other (light brown), fruity (red), other (black)",
       caption="Data from 538")
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-31-1.png)

Let’s finish by taking a quick look at PCA our loadings. Do these make
sense to you? Notice the opposite effects of `chocolate` and `fruity`
and the similar effects of `chocolate` and `bar` (i.e. we already know
they are correlated).

``` r
ggplot(pca$rotation) +
  aes(PC1, reorder(rownames(pca$rotation), PC1)) +
  geom_col()
```

![](Class10_Candy_files/figure-commonmark/unnamed-chunk-32-1.png)

> **Q24.** Complete the code to generate the loadings plot above. What
> original variables are picked up strongly by PC1 in the positive
> direction? Do these make sense to you? Where did you see this
> relationship highlighted previously?

A: PC1 picked up fruity, pluribus, and hard in the positive direction,
while chocolate, bar, etc. are in the negative direction. This makes
sense because candies tend to be either chocolate or fruity but rarely
both, which is reflected by the robust differences between chocolate and
fruity. We saw this in the pairwise correlation plot in Q22 where fruity
and chocolate were the most anti-correlated.

## 8. Summary

> Q25. Based on your exploratory analysis, correlation findings, and PCA
> results, what combination of characteristics appears to make a
> “winning” candy? How do these different analyses (visualization,
> correlation, PCA) support or complement each other in reaching this
> conclusion?

A: From the analyswes we performed above, a winning candy appears to be
either chocolate or fruity, but rarely both. PCA shows that “chocolate”
and “fruity” are picked up strongly in opposite directions, clearly
separated in the PCA space plot, and are anti-correlated in the
correlation plot. On top of these categories, those with lower price
points appear to be more popular among consumers, which is why sixlets
despite being a chocolate candy, performed poorly in this survey.
Overall, because we consume candy to satisfy our sweet cravings, there
is no surprise that candy chocolate and candy bars are the most
preferred relative to fruity candies *(p\<\<0.05)*.
