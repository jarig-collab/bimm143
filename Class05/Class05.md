# Class05: Data Viz with ggplot
Joaquin (TSN: 200044033)

- [Background](#background)
- [Let’s add some features (more
  layers)](#lets-add-some-features-more-layers)
- [Gene Expression Plot](#gene-expression-plot)
- [Going Further](#going-further)
  - [Limit to 1977 and 2007](#limit-to-1977-and-2007)

## Background

There are many *graphic systems* in R for making plots and figures.
These include **“base R graphics”** like the `plot()` and add-on
packages like **ggplot2**.

Let’s compare how we make a simple graph with these two systems.

We can use the in-bult `cars` dataset:

``` r
head(cars)
```

      speed dist
    1     4    2
    2     4   10
    3     7    4
    4     7   22
    5     8   16
    6     9   10

A base R plot:

``` r
plot(cars)
```

![](Class05_files/figure-commonmark/unnamed-chunk-2-1.png)

Now for **ggplot2**. Before I can use ggplot2, I need to install it on
my computer. To do this, we can use the function
`install.packages("ggplot2")`

> **N.B.** We never run an `install.packages()` in our quarto doc (we
> run it in our R console) as it would re-install the package every time
> I render my document.

Once installed, we still need to load up the package into our R session.
We do this with a `library()` call.

``` r
library(ggplot2)
ggplot(cars)
```

![](Class05_files/figure-commonmark/unnamed-chunk-3-1.png)

Every ggplot needs at least 3 inputs:

- the **data** (a data.frame of the stuff we can to plot)
- the **aes** (how the data maps to the plot)
- the **geom** layer (how you want the plot drawn, points, lines, etc.)

``` r
ggplot(cars) +
  aes(x=speed, y=dist) +
  geom_point()
```

![](Class05_files/figure-commonmark/unnamed-chunk-4-1.png)

## Let’s add some features (more layers)

Let’s add a trend line that shows the relationship between `speed` and
`distance`:

``` r
ggplot(cars) +
  aes(x=speed, y=dist) +
  geom_point(color = "black", size = 1) +
  geom_smooth(method = lm, se = FALSE, color = "black", linewidth = 0.5)
```

    `geom_smooth()` using formula = 'y ~ x'

![](Class05_files/figure-commonmark/unnamed-chunk-5-1.png)

Add a theme, custom axis labels and plot title:

``` r
ggplot(cars) +
  aes(x=speed, y=dist) +
  geom_point(color = "black", size = 1.5) +
  geom_smooth(method = lm, se = FALSE, color = "black", linewidth = 0.5) +
  theme_bw() +
  labs(x ="Speed (MPH)",
       y ="Stopping Distance (ft)",
       title = "Stopping distance of some old cars")
```

    `geom_smooth()` using formula = 'y ~ x'

![](Class05_files/figure-commonmark/unnamed-chunk-6-1.png)

## Gene Expression Plot

First we will read some expression data for the effects of GLP-1 drug

``` r
url <- "https://bioboot.github.io/bimm143_S20/class-material/up_down_expression.txt"
genes <- read.delim(url)
head(genes)
```

            Gene Condition1 Condition2      State
    1      A4GNT -3.6808610 -3.4401355 unchanging
    2       AAAS  4.5479580  4.3864126 unchanging
    3      AASDH  3.7190695  3.4787276 unchanging
    4       AATF  5.0784720  5.0151916 unchanging
    5       AATK  0.4711421  0.5598642 unchanging
    6 AB015752.4 -3.6808610 -3.5921390 unchanging

``` r
ggplot(genes) +
  aes(x=Condition1, y=Condition2, col=State) +
  geom_point(size = 0.5) +
  theme_bw()
```

![](Class05_files/figure-commonmark/unnamed-chunk-7-1.png)

> Q. Use the nrow() function to find out how many genes are in this
> dataset. What is your answer?

> Q. Use the colnames() function and the ncol() function on the genes
> data frame to find out what the column names are (we will need these
> later) and how many columns there are. How many columns did you find?

> Q. Use the table() function on the State column of this data.frame to
> find out how many ‘up’ regulated genes there are. What is your answer?

> Q. Using your values above and 2 significant figures. What fraction of
> total genes is up-regulated in this dataset?

``` r
nrow(genes)
```

    [1] 5196

``` r
colnames(genes)
```

    [1] "Gene"       "Condition1" "Condition2" "State"     

``` r
ncol(genes)
```

    [1] 4

``` r
table(genes$State)
```

          down unchanging         up 
            72       4997        127 

``` r
n.total <- nrow(genes)
n.up <- sum(genes$state == "up")
n.up/n.total
```

    [1] 0

``` r
round(table(genes$State) / nrow(genes) * 100, 2 )
```

          down unchanging         up 
          1.39      96.17       2.44 

``` r
#or

round((n.up / n.total*100), 2)
```

    [1] 0

``` r
url <- "https://bioboot.github.io/bimm143_S20/class-material/up_down_expression.txt"
genes <- read.delim(url)
head(genes)
```

            Gene Condition1 Condition2      State
    1      A4GNT -3.6808610 -3.4401355 unchanging
    2       AAAS  4.5479580  4.3864126 unchanging
    3      AASDH  3.7190695  3.4787276 unchanging
    4       AATF  5.0784720  5.0151916 unchanging
    5       AATK  0.4711421  0.5598642 unchanging
    6 AB015752.4 -3.6808610 -3.5921390 unchanging

``` r
p <- ggplot(genes) +
  aes(x=Condition1, y=Condition2, col=State) +
  geom_point(size = 1) +
  theme_bw() +
  labs (x = "No Drug",
        y = "Drug",
        title = "GLP-1 Inhibitor Effects on Gene Expression")

p + scale_colour_manual( values=c("magenta","cyan","blue") )
```

![](Class05_files/figure-commonmark/unnamed-chunk-9-1.png)

## Going Further

Here we read the famous *gapminder* dataset:

``` r
# File location online
url <- "https://raw.githubusercontent.com/jennybc/gapminder/master/inst/extdata/gapminder.tsv"

gapminder <- read.delim(url)

head(gapminder)
```

          country continent year lifeExp      pop gdpPercap
    1 Afghanistan      Asia 1952  28.801  8425333  779.4453
    2 Afghanistan      Asia 1957  30.332  9240934  820.8530
    3 Afghanistan      Asia 1962  31.997 10267083  853.1007
    4 Afghanistan      Asia 1967  34.020 11537966  836.1971
    5 Afghanistan      Asia 1972  36.088 13079460  739.9811
    6 Afghanistan      Asia 1977  38.438 14880372  786.1134

> Q. How many entries are in this data set?

``` r
nrow(gapminder)
```

    [1] 1704

> Q. How many different “country” values are in this data set?
> Experiment with the following: nrow(), table(), unique(), length()

``` r
length(unique(table(gapminder$country)))
```

    [1] 1

Let’s make our first plot of `gdpPercap` vs `lifeExp`:

``` r
ggplot(gapminder) +
  aes(x=gdpPercap, y=lifeExp, col=continent) +
  geom_point(alpha = 0.3) +
  theme_bw()
```

![](Class05_files/figure-commonmark/unnamed-chunk-13-1.png)

``` r
ggplot(gapminder) +
  aes(x=gdpPercap, y=lifeExp, col=continent) +
  geom_point() +
  theme_bw()
```

![](Class05_files/figure-commonmark/unnamed-chunk-14-1.png)

One useful layer we can add to explore big datasets like this is called
“facetting”

``` r
ggplot(gapminder) +
  aes(x=gdpPercap, y=lifeExp, col=continent) +
  geom_point(alpha = 0.3) +
  theme_bw() +
  facet_wrap(~continent)
```

![](Class05_files/figure-commonmark/unnamed-chunk-15-1.png)

### Limit to 1977 and 2007

We can install and use the **dplyr** package to help us “filter” the
full dataset down to a smaller subset that only incudes the years we
want.

First, we need to run `install.packages("dplyr")` and then lpad it with
`library(dplyr)`

``` r
library(dplyr)
```

    Attaching package: 'dplyr'

    The following objects are masked from 'package:stats':

        filter, lag

    The following objects are masked from 'package:base':

        intersect, setdiff, setequal, union

``` r
filter(gapminder, year == 2007, country == "Germany")
```

      country continent year lifeExp      pop gdpPercap
    1 Germany    Europe 2007  79.406 82400996  32170.37

``` r
filter(gapminder, year == 1977, country == "Germany")
```

      country continent year lifeExp      pop gdpPercap
    1 Germany    Europe 1977    72.5 78160773  20512.92

``` r
gapminder$year
```

       [1] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
      [15] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
      [29] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
      [43] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
      [57] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
      [71] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
      [85] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
      [99] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
     [113] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
     [127] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
     [141] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
     [155] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
     [169] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
     [183] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
     [197] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
     [211] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
     [225] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
     [239] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
     [253] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
     [267] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
     [281] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
     [295] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
     [309] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
     [323] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
     [337] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
     [351] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
     [365] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
     [379] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
     [393] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
     [407] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
     [421] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
     [435] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
     [449] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
     [463] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
     [477] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
     [491] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
     [505] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
     [519] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
     [533] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
     [547] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
     [561] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
     [575] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
     [589] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
     [603] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
     [617] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
     [631] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
     [645] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
     [659] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
     [673] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
     [687] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
     [701] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
     [715] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
     [729] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
     [743] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
     [757] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
     [771] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
     [785] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
     [799] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
     [813] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
     [827] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
     [841] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
     [855] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
     [869] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
     [883] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
     [897] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
     [911] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
     [925] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
     [939] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
     [953] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
     [967] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
     [981] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
     [995] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
    [1009] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
    [1023] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
    [1037] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
    [1051] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
    [1065] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
    [1079] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
    [1093] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
    [1107] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
    [1121] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
    [1135] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
    [1149] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
    [1163] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
    [1177] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
    [1191] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
    [1205] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
    [1219] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
    [1233] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
    [1247] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
    [1261] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
    [1275] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
    [1289] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
    [1303] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
    [1317] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
    [1331] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
    [1345] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
    [1359] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
    [1373] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
    [1387] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
    [1401] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
    [1415] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
    [1429] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
    [1443] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
    [1457] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
    [1471] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
    [1485] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
    [1499] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
    [1513] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
    [1527] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
    [1541] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
    [1555] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
    [1569] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
    [1583] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
    [1597] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
    [1611] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967
    [1625] 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977
    [1639] 1982 1987 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987
    [1653] 1992 1997 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997
    [1667] 2002 2007 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007
    [1681] 1952 1957 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007 1952 1957
    [1695] 1962 1967 1972 1977 1982 1987 1992 1997 2002 2007

> Q. Make a histogram of lifeExp fill color by continent

``` r
ggplot(gapminder) +
  aes(lifeExp, fill=continent) +
  geom_histogram() 
```

    `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](Class05_files/figure-commonmark/unnamed-chunk-17-1.png)

``` r
ggplot(gapminder) +
  aes(lifeExp, fill=continent) +
  geom_boxplot() 
```

![](Class05_files/figure-commonmark/unnamed-chunk-18-1.png)
