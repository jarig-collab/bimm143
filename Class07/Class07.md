# Class 7: Machine Learning 1
Joaaquin Jalova

- [Background](#background)
- [K-means](#k-means)
- [Hierarchical Clustering](#hierarchical-clustering)
- [Principal Component Analysis
  (PCA)](#principal-component-analysis-pca)
  - [Analysis of UK foot data](#analysis-of-uk-foot-data)
  - [Data import](#data-import)
  - [Pair plots and heatmaps](#pair-plots-and-heatmaps)
- [Digging Deeper (variable
  loadings)](#digging-deeper-variable-loadings)

## Background

Today we will explore some core machine learning methods that are very
popular in bioinformatics. These include **clustering** and
**dimensionality reduction**.

## K-means

The main function in “base R” for K-means clustering is called
`kmeans()`

Before we go too deep let’s make some “simple” data that we can cluster
and know if we are getting good result or not.

``` r
rnorm(10)
```

     [1] -1.53974887  1.71868787  0.89058830 -0.33430449 -0.04016977 -0.36254094
     [7] -0.56769626 -0.35421448 -0.21793893 -1.67717140

``` r
hist(rnorm(100000))
```

![](Class07_files/figure-commonmark/unnamed-chunk-2-1.png)

Give me 30 points centered at -3 and a second set with a mean of +3

``` r
tmp <- c(rnorm(30, mean = -3), rnorm(30, mean = +3))

x <- cbind(x=tmp, y=rev(tmp))
x
```

                  x         y
     [1,] -3.343308  1.391170
     [2,] -3.031453  2.387088
     [3,] -2.421076  2.145041
     [4,] -4.878971  3.526827
     [5,] -4.168227  1.034478
     [6,] -3.170780  3.739933
     [7,] -2.028576  3.317396
     [8,] -2.419870  2.728165
     [9,] -2.378284  3.152746
    [10,] -3.724353  4.599270
    [11,] -3.422861  3.182329
    [12,] -1.601175  4.260582
    [13,] -1.977692  2.548490
    [14,] -2.118462  3.283503
    [15,] -3.178433  2.464847
    [16,] -2.706279  2.037707
    [17,] -5.365345  5.550121
    [18,] -2.799104  2.737402
    [19,] -1.703627  3.870395
    [20,] -1.181720  1.730801
    [21,] -2.872464  3.275079
    [22,] -2.131700  4.495940
    [23,] -4.043148  3.428553
    [24,] -2.941359  3.809886
    [25,] -2.468231  1.450402
    [26,] -4.218577  3.401429
    [27,] -3.227610  2.018124
    [28,] -3.953261  2.306424
    [29,] -1.772459  3.055900
    [30,] -1.787584  2.386075
    [31,]  2.386075 -1.787584
    [32,]  3.055900 -1.772459
    [33,]  2.306424 -3.953261
    [34,]  2.018124 -3.227610
    [35,]  3.401429 -4.218577
    [36,]  1.450402 -2.468231
    [37,]  3.809886 -2.941359
    [38,]  3.428553 -4.043148
    [39,]  4.495940 -2.131700
    [40,]  3.275079 -2.872464
    [41,]  1.730801 -1.181720
    [42,]  3.870395 -1.703627
    [43,]  2.737402 -2.799104
    [44,]  5.550121 -5.365345
    [45,]  2.037707 -2.706279
    [46,]  2.464847 -3.178433
    [47,]  3.283503 -2.118462
    [48,]  2.548490 -1.977692
    [49,]  4.260582 -1.601175
    [50,]  3.182329 -3.422861
    [51,]  4.599270 -3.724353
    [52,]  3.152746 -2.378284
    [53,]  2.728165 -2.419870
    [54,]  3.317396 -2.028576
    [55,]  3.739933 -3.170780
    [56,]  1.034478 -4.168227
    [57,]  3.526827 -4.878971
    [58,]  2.145041 -2.421076
    [59,]  2.387088 -3.031453
    [60,]  1.391170 -3.343308

``` r
plot(x)
```

![](Class07_files/figure-commonmark/unnamed-chunk-4-1.png)

Now try `kmeans()` on this input data `x`

``` r
k <- kmeans(x, centers = 2)
k
```

    K-means clustering with 2 clusters of sizes 30, 30

    Cluster means:
              x         y
    1 -2.901200  2.977203
    2  2.977203 -2.901200

    Clustering vector:
     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

    Within cluster sum of squares by cluster:
    [1] 60.26509 60.26509
     (between_SS / total_SS =  89.6 %)

    Available components:

    [1] "cluster"      "centers"      "totss"        "withinss"     "tot.withinss"
    [6] "betweenss"    "size"         "iter"         "ifault"      

To get to the results we can use `k$size` etc. to access each component
result:

> Q. How many points are in each cluster?

``` r
k$size
```

    [1] 30 30

> Q. What “component” of your results object details cluster membership?

``` r
k$cluster
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

> Q. What “component” of your results object details cluster centers?

``` r
k$centers
```

              x         y
    1 -2.901200  2.977203
    2  2.977203 -2.901200

> Q. Make a results figure of your data with points colored by cluster
> along with cluster centers?

``` r
plot(x, col = k$cluster)
points(k$centers, col="magenta", pch=15)
```

![](Class07_files/figure-commonmark/unnamed-chunk-9-1.png)

> Q. Run kmeans again and cluster into 4 clusters producing a result
> figure with points colored by cluster and showing the cluster centers?

``` r
k4 <- kmeans(x, centers = 4)
k4
```

    K-means clustering with 4 clusters of sizes 30, 7, 14, 9

    Cluster means:
              x         y
    1 -2.901200  2.977203
    2  3.918352 -4.117719
    3  3.189454 -2.122434
    4  1.915031 -3.166431

    Clustering vector:
     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 3 3 4 4 2 4 3 2
    [39] 3 3 3 3 3 2 4 4 3 3 3 2 2 3 3 3 2 4 2 4 4 4

    Within cluster sum of squares by cluster:
    [1] 60.265094  8.046354 10.797143  4.953455
     (between_SS / total_SS =  92.7 %)

    Available components:

    [1] "cluster"      "centers"      "totss"        "withinss"     "tot.withinss"
    [6] "betweenss"    "size"         "iter"         "ifault"      

``` r
plot(x, col = k4$cluster)
points(k4$centers, col="magenta", pch=15)
```

![](Class07_files/figure-commonmark/unnamed-chunk-10-1.png)

> **N.B.** You need to tell K-means the number of clusters (i.e., set
> `centers=2`)

One approach is to try different values for `centers` and then pick the
best one:

``` r
ans <- NULL

for(i in 1:10) {
  #cat(i, "\n")
  km <- kmeans(x, centers = i)
  ans <- c(ans, km$tot.withinss)

}
```

``` r
plot(ans, typ="o",
     xlab="Number of clusters",
     ylab="Total sum of Squares Distance")
```

![](Class07_files/figure-commonmark/unnamed-chunk-12-1.png)

## Hierarchical Clustering

The main function in “base” R for Hierarchical Clustering is called
`hclust()`

This function does not take your “raw” data for clustering. You must
first build a “distance matrix” from your data and pass this as input
for `hclust()`.

``` r
d <- dist(x)
hc <- hclust(d)
hc
```

    Call:
    hclust(d = d)

    Cluster method   : complete 
    Distance         : euclidean 
    Number of objects: 60 

``` r
#hclust()
```

``` r
plot(hc)
abline(h=8, col="red")
```

![](Class07_files/figure-commonmark/unnamed-chunk-14-1.png)

Once we have our `hclust` ojects (our “tree” or “cluster dendrogram”) we
can “cut” the tree to reveal the clustering patterns:

``` r
cutree(hc, h=8)
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

You can use either `h=` or `k=` arguments to `cutree()`

``` r
cutree(hc, k=4)
```

     [1] 1 1 1 2 1 2 1 1 1 2 2 1 1 1 1 1 2 1 1 1 2 1 2 2 1 2 1 1 1 1 3 3 3 3 4 3 4 4
    [39] 3 4 3 3 3 4 3 3 3 3 3 4 4 3 3 3 4 3 4 3 3 3

> Q. Make a plot of input data `x` with your clusters from `hclust()`
> (i.e., colored by cluster membership from cutting the tree)

``` r
grps <- cutree(hc, k=8)
plot(x, col = grps)
```

![](Class07_files/figure-commonmark/unnamed-chunk-17-1.png)

## Principal Component Analysis (PCA)

PCA is a dimensionality reduction method that is popular for revealing
patterns in complex datasets.

### Analysis of UK foot data

Let’s look at some data on eating habits of folks from the UK to see if
there are patterns and trends that have some regions being distinct from
others

### Data import

The dats is made available in CSV format so we can use `read.csv()` :

``` r
x <- read.csv( "https://tinyurl.com/UK-foods", row.names=1)
x
```

                        England Wales Scotland N.Ireland
    Cheese                  105   103      103        66
    Carcass_meat            245   227      242       267
    Other_meat              685   803      750       586
    Fish                    147   160      122        93
    Fats_and_oils           193   235      184       209
    Sugars                  156   175      147       139
    Fresh_potatoes          720   874      566      1033
    Fresh_Veg               253   265      171       143
    Other_Veg               488   570      418       355
    Processed_potatoes      198   203      220       187
    Processed_Veg           360   365      337       334
    Fresh_fruit            1102  1137      957       674
    Cereals                1472  1582     1462      1494
    Beverages                57    73       53        47
    Soft_drinks            1374  1256     1572      1506
    Alcoholic_drinks        375   475      458       135
    Confectionery            54    64       62        41

> **Q1.** How many rows and columns are in your new data frame named x?
> What R functions could you use to answer this questions?

``` r
nrow(x)
```

    [1] 17

``` r
ncol(x)
```

    [1] 4

> **Q2.** Which approach to solving the ‘row-names problem’ mentioned
> above do you prefer and why? Is one approach more robust than another
> under certain circumstances?

A: A: We fix this up with the following code, which sets the rownames()
to the first column and then removes the troublesome first column (with
the -1 column index):

rownames(x) \<- x\[,1\] x \<- x\[,-1\] head(x)

``` r
barplot(as.matrix(x), beside=T, col=rainbow(nrow(x)))
```

![](Class07_files/figure-commonmark/unnamed-chunk-20-1.png)

> **Q3:** Changing what optional argument in the above barplot()
> function results in the following plot

A: “beside” argument

``` r
barplot(as.matrix(x), beside=F, col=rainbow(nrow(x)))
```

![](Class07_files/figure-commonmark/unnamed-chunk-21-1.png)

``` r
library(tidyr)

# Convert data to long format for ggplot with `pivot_longer()`
x_long <- x |> 
          tibble::rownames_to_column("Food") |> 
          pivot_longer(cols = -Food, 
                       names_to = "Country", 
                       values_to = "Consumption")

dim(x_long)
```

    [1] 68  3

``` r
library(ggplot2)
ggplot(x_long) +
  aes(x = Country, y = Consumption, fill = Food) +
  geom_col(position = "dodge") +
  theme_bw()
```

![](Class07_files/figure-commonmark/unnamed-chunk-23-1.png)

> **Q4.** Changing what optional argument in the above ggplot() code
> results in a stacked barplot figure?

A: Removing the position argument results in the following barplot
figure. Alternatively, we can set position = “stack”, although stack is
the default in this case

``` r
ggplot(x_long) +
  aes(x = Country, y = Consumption, fill = Food) +
  geom_col() +
  theme_bw()
```

![](Class07_files/figure-commonmark/unnamed-chunk-24-1.png)

### Pair plots and heatmaps

One plot that can be useful for relatively small data sets is a
`pairs()` plot:

Pairs plots, also known as scatterplot matrices, are collections of
bivariate scatter plots used to visualize relationships between multiple
variables simultaneously. For small datasets, pairs plots are a
particularly valuable exploratory analysis technique.

> **Q5.** We can use the pairs() function to generate all pairwise plots
> for our countries. Can you make sense of the following code and
> resulting figure? What does it mean if a given point lies on the
> diagonal for a given plot?

A: The `pairs()` function plots every country against every other
country, with each point representing one of the 17 food categories. A
point on the diagonal means that food is consumed in roughly equal
amounts by the two countries being compared, while points off the
diagonal indicate a difference.

``` r
pairs(x, col=rainbow(nrow(x)), pch=16)
```

![](Class07_files/figure-commonmark/unnamed-chunk-25-1.png)

``` r
library(pheatmap)
pheatmap( as.matrix(x) )
```

![](Class07_files/figure-commonmark/unnamed-chunk-26-1.png)

> **Q6.** Based on the pairs and heatmap figures, which countries
> cluster together and what does this suggest about their food
> consumption patterns? Can you easily tell what the main differences
> between N. Ireland and the other countries of the UK in terms of this
> data-set?

A: In both the pairs plot and the heatmap, England, Wales, and Scotland
cluster together: their points fall close to the diagonal when plotted
against each other, and they group together in the heatmap’s dendrogram.
However, there is still ambiguity, because it’s hard to identify from
which of the 17 food categories drive theue differences.

**Key Point**: Relatively small datasets can prove challenging to
interpret

Given that it is quite difficult to make sense of even this relatively
small data set. Hopefully, we can clearly see that a powerful analytical
method is absolutely necessary if we wish to observe trends and patterns
in larger datasets.

\#PCA to the Rescue

The main function in “base” R for PCA is called `prcomp()`:

This function will require the transpose of our dataset

``` r
pca <- prcomp(t(x))

#We can see how well our PCA results are doing in terms of the *variance captured* from the original data in each PC

summary(pca)
```

    Importance of components:
                                PC1      PC2      PC3       PC4
    Standard deviation     324.1502 212.7478 73.87622 2.921e-14
    Proportion of Variance   0.6744   0.2905  0.03503 0.000e+00
    Cumulative Proportion    0.6744   0.9650  1.00000 1.000e+00

I can see what is in my `pca` result object by:

``` r
attributes (pca)
```

    $names
    [1] "sdev"     "rotation" "center"   "scale"    "x"       

    $class
    [1] "prcomp"

Of these `pca$x` is our main result. We can use it to make our result
figure often called a PCA plot (or score-plot)

``` r
pca$x
```

                     PC1         PC2        PC3           PC4
    England   -144.99315   -2.532999 105.768945 -9.152022e-15
    Wales     -240.52915 -224.646925 -56.475555  5.560040e-13
    Scotland   -91.86934  286.081786 -44.415495 -6.638419e-13
    N.Ireland  477.39164  -58.901862  -4.877895  1.329771e-13

> **Q7.** Complete the code below to generate a plot of PC1 vs PC2. The
> second line adds text labels over the data points.

``` r
df <- as.data.frame(pca$x)
df$Country <- rownames(df)

# Plot PC1 vs PC2 with ggplot
ggplot(pca$x) +
  aes(x = PC1, y = PC2, label = rownames(pca$x)) +
  geom_point(size = 3) +
  geom_text(vjust = -0.5) +
  xlim(-270, 500) +
  xlab("PC1") +
  ylab("PC2") +
  theme_bw()
```

![](Class07_files/figure-commonmark/unnamed-chunk-30-1.png)

> **Q8.** Customize your plot so that the colors of the country names
> match the colors in our UK and Ireland map and table at start of this
> document.

``` r
pc <- as.data.frame(pca$x)

ggplot(pc, aes(PC1, PC2, label = rownames(pc))) +
  geom_point(col = c("orange", "red", "blue", "darkgreen")) +
  geom_text(vjust = -0.5) +
  xlim(-270, 500) +
  xlab("PC1") +
  ylab("PC2") +
  theme_bw()
```

![](Class07_files/figure-commonmark/unnamed-chunk-31-1.png)

> > Below we can use the square of pca\$sdev , which stands for
> > “standard deviation”, to calculate how much variation in the
> > original data each PC accounts for.

``` r
v <- round( pca$sdev^2/sum(pca$sdev^2) * 100 )
v
```

    [1] 67 29  4  0

``` r
## or the second row here...
z <- summary(pca)
z$importance
```

                                 PC1       PC2      PC3          PC4
    Standard deviation     324.15019 212.74780 73.87622 2.921348e-14
    Proportion of Variance   0.67444   0.29052  0.03503 0.000000e+00
    Cumulative Proportion    0.67444   0.96497  1.00000 1.000000e+00

This information can be summarized in a plot of the variances
(eigenvalues) with respect to the principal component number
(eigenvector number), which is given below.

``` r
# Create scree plot with ggplot
variance_df <- data.frame(
  PC = factor(paste0("PC", 1:length(v)), levels = paste0("PC", 1:length(v))),
  Variance = v
)

ggplot(variance_df) +
  aes(x = PC, y = Variance) +
  geom_col(fill = "steelblue") +
  xlab("Principal Component") +
  ylab("Percent Variation") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 0))
```

![](Class07_files/figure-commonmark/unnamed-chunk-34-1.png)

## Digging Deeper (variable loadings)

A “loadings” plot can show us how the original dimensions/variables
contribute to our new PC axis. This is detailed in the `pca$rotation`
component of our result object:

``` r
pca$rotation
```

                                 PC1          PC2         PC3          PC4
    Cheese              -0.056955380  0.016012850  0.02394295 -0.409382587
    Carcass_meat         0.047927628  0.013915823  0.06367111  0.729481922
    Other_meat          -0.258916658 -0.015331138 -0.55384854  0.331001134
    Fish                -0.084414983 -0.050754947  0.03906481  0.022375878
    Fats_and_oils       -0.005193623 -0.095388656 -0.12522257  0.034512161
    Sugars              -0.037620983 -0.043021699 -0.03605745  0.024943337
    Fresh_potatoes       0.401402060 -0.715017078 -0.20668248  0.021396007
    Fresh_Veg           -0.151849942 -0.144900268  0.21382237  0.001606882
    Other_Veg           -0.243593729 -0.225450923 -0.05332841  0.031153231
    Processed_potatoes  -0.026886233  0.042850761 -0.07364902 -0.017379680
    Processed_Veg       -0.036488269 -0.045451802  0.05289191  0.021250980
    Fresh_fruit         -0.632640898 -0.177740743  0.40012865  0.227657348
    Cereals             -0.047702858 -0.212599678 -0.35884921  0.100043319
    Beverages           -0.026187756 -0.030560542 -0.04135860 -0.018382072
    Soft_drinks          0.232244140  0.555124311 -0.16942648  0.222319484
    Alcoholic_drinks    -0.463968168  0.113536523 -0.49858320 -0.273126013
    Confectionery       -0.029650201  0.005949921 -0.05232164  0.001890737

We can also consider the influence of each of the original variables
upon the principal components (typically known as **loading scores**).
This information can be obtained from the `prcomp()` returned \$rotation
component. It can also be summarized with a call to `biplot()`, see
below:

``` r
## Lets focus on PC1 as it accounts for > 90% of variance 
ggplot(pca$rotation) +
  aes(x = PC1, 
      y = reorder(rownames(pca$rotation), PC1)) +
  geom_col(fill = "steelblue") +
  xlab("PC1 Loading Score") +
  ylab("") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 9))
```

![](Class07_files/figure-commonmark/unnamed-chunk-36-1.png)

> **Q9.** Q9: Generate a similar ‘loadings plot’ for PC2. What two food
> groups feature prominentely and what does PC2 maninly tell us about?

A: In the PC2 loadings plot, the two most prominent food groups are
Fresh_potatoes (large negative loading) and Soft_drinks (large positive
loading). PC2, therefore, mainly describes a contrast between fresh
potato and soft drink consumption. Countries with high PC2 scores, like
Scotland, consume relatively more soft drinks, while countries with low
PC2 scores, like Wales, consume relatively more fresh potatoes.

``` r
ggplot(pca$rotation) +
  aes(PC2, row.names(pca$rotation)) +
  geom_col(fill = "steelblue") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 9))
```

![](Class07_files/figure-commonmark/unnamed-chunk-37-1.png)
