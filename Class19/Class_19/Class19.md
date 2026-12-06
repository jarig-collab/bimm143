# Class 19: Pertussis
Joaquin Jalova Arig

- [1. Investigating pertussis cases by
  year](#1-investigating-pertussis-cases-by-year)
- [2. A tale of two vaccines (wP &
  aP)](#2-a-tale-of-two-vaccines-wp--ap)
- [3. Exploring CMI-PB Data](#3-exploring-cmi-pb-data)
- [4. Examine IgG Ab titer levels](#4-examine-igg-ab-titer-levels)
- [5. Obtaining CMI-PB RNAseq data](#5-obtaining-cmi-pb-rnaseq-data)

## 1. Investigating pertussis cases by year

> > **Q1.** Using either the archival file (pertussis.csv) or the most
> > recent data on the NNDSS assign the CDC pertussis case number data
> > to a data frame called cdc and use ggplot to make a plot of cases
> > numbers over time

``` r
cdc <- read.csv("pertussis.csv")

# I came up with the code below using the help of generative AI in response to an error "scale_y_continuous ! Discrete value supplied to a continuous scale" that showed up in the next code chunk
cdc$Cases <- as.numeric(gsub(",", "", cdc$Cases))

head(cdc)
```

      Year  Cases    Status
    1 1922 107473 Finalized
    2 1923 164191 Finalized
    3 1924 165418 Finalized
    4 1925 152003 Finalized
    5 1926 202210 Finalized
    6 1927 181411 Finalized

``` r
library(ggplot2)
ggplot(cdc) +
  aes(Year, Cases) +
  geom_point() +
  geom_line() +
  labs(title = "Pertussis Cases by Year (1922-2025)",
       x = "Year",
       y = "Number of cases")
```

![](Class19_files/figure-commonmark/unnamed-chunk-2-1.png)

## 2. A tale of two vaccines (wP & aP)

> > **Q2.** Using the ggplot geom_vline() function add lines to your
> > previous plot for the 1948 introduction of the wP vaccine (DTP) and
> > the 1992 switch to aP vaccine (DTaP), along with the roll-out of
> > “booster shots” in 2005 (Tdap). See example in the hint below. What
> > do you notice?

A: After the wP vaccine (1948), cases dropped sharply, from roughly
200,000 per year to baseline around 1975. About 10 years after the
switch to the aP vaccine (1992), cases started climbing again.

``` r
ggplot(cdc) +
  aes(Year, Cases) +
  geom_point() +
  geom_line() +
  geom_vline(xintercept = 1948, col = "blue", linetype = "dashed") +
  geom_vline(xintercept = 1992, col = "red", linetype = "dashed") +
  geom_vline(xintercept = 2005, col = "darkgreen", linetype = "dashed") +
  geom_vline(xintercept = 2020, col = "gray", linetype = "dashed") +
  annotate("text", x = 1948, y = 260000, label = "wP (1948)", col = "blue", hjust = -0.1) +
  annotate("text", x = 1992, y = 260000, label = "aP (1992)", col = "red", hjust = 1.1) +
  annotate("text", x = 2005, y = 260000, label = "ap (2005)", col = "darkgreen", hjust = -0.1) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(title = "Pertussis Cases by Year (1922-2025)",
       x = "Year", y = "Number of cases")
```

![](Class19_files/figure-commonmark/unnamed-chunk-3-1.png)

> > **Q3.** Describe what happened after the introduction of the aP
> > vaccine? Do you have a possible explanation for the observed trend?

A: A likely main driver is decreased or waning immunity from the aP
vaccine as result of bacterial evolution. The resurgence began roughly
13 years after the switch, which is about when the first cohorts
vaccinated with aP as infants reached adolescence. That timing suggests
aP protection fades faster than protection from the older whole-cell
(wP) vaccine.

## 3. Exploring CMI-PB Data

To read these types of files into R we will use the `read_json()`
function from the jsonlite package. Note that if you want to do more
advanced querys of APIs directly from R you will likely want to explore
the more full featured rjson package. The big advantage of using
jsonlite for our current purposes is that it can simplify JSON key-value
pair arrays into R data frames without much additional effort on our
part.

``` r
# Allows us to read, write and process JSON data
library(jsonlite)
```

Let’s now read the main subject database table from the CMI-PB API. You
can find out more about the content and format of this and other tables
here: https://www.cmi-pb.org/blog/understand-data/

``` r
subject <- read_json("https://www.cmi-pb.org/api/subject", simplifyVector = TRUE) 
```

``` r
head(subject, 3)
```

      subject_id infancy_vac biological_sex              ethnicity  race
    1          1          wP         Female Not Hispanic or Latino White
    2          2          wP         Female Not Hispanic or Latino White
    3          3          wP         Female                Unknown White
      year_of_birth date_of_boost      dataset
    1    1986-01-01    2016-09-12 2020_dataset
    2    1968-01-01    2019-01-28 2020_dataset
    3    1983-01-01    2016-10-10 2020_dataset

> > **Q4.** How many aP and wP infancy vaccinated subjects are in the
> > dataset?

``` r
table(subject$infancy_vac)
```

    aP wP 
    87 85 

> > **Q5.** How many Male and Female subjects/patients are in the
> > dataset?

``` r
table(subject$biological_sex)
```

    Female   Male 
       112     60 

> > **Q6.** What is the breakdown of race and biological sex
> > (e.g. number of Asian females, White males etc…)?

``` r
table(subject$race, subject$biological_sex)
```

                                               
                                                Female Male
      American Indian/Alaska Native                  0    1
      Asian                                         32   12
      Black or African American                      2    3
      More Than One Race                            15    4
      Native Hawaiian or Other Pacific Islander      1    1
      Unknown or Not Reported                       14    7
      White                                         48   32

> > **Q7.** Using this approach determine (i) the average age of wP
> > individuals, (ii) the average age of aP individuals; and (iii) are
> > they significantly different

``` r
library(lubridate)
```

    Attaching package: 'lubridate'

    The following objects are masked from 'package:base':

        date, intersect, setdiff, union

``` r
library(dplyr)
```

    Attaching package: 'dplyr'

    The following objects are masked from 'package:stats':

        filter, lag

    The following objects are masked from 'package:base':

        intersect, setdiff, setequal, union

``` r
# Age in days for every subject
subject$age <- today() - ymd(subject$year_of_birth)

# (i) aP individuals
ap <- subject |> filter(infancy_vac == "aP")
round(summary(time_length(ap$age, "years")))
```

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
         24      28      29      29      30      36 

``` r
# (ii) wP individuals
wp <- subject |> filter(infancy_vac == "wP")
round(summary(time_length(wp$age, "years")))
```

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
         24      34      36      38      41      59 

``` r
# (iii) Are they significantly different?
t.test(time_length(wp$age, "years"),
       time_length(ap$age, "years"))
```

        Welch Two Sample t-test

    data:  time_length(wp$age, "years") and time_length(ap$age, "years")
    t = 12.918, df = 104.03, p-value < 2.2e-16
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
      7.407351 10.094058
    sample estimates:
    mean of x mean of y 
     37.57555  28.82485 

> > **Q8.** Determine the age of all individuals at time of boost?

``` r
int <- ymd(subject$date_of_boost) - ymd(subject$year_of_birth)
age_at_boost <- time_length(int, "year")
head(age_at_boost)
```

    [1] 30.69678 51.07461 33.77413 28.65982 25.65914 28.77481

> > **Q9.** With the help of a faceted boxplot or histogram (see below),
> > do you think these two groups are significantly different?

A: There is some overlap between the two groups, so we need to calculate
a statistic (ie., p-value). In the code chunk following the graph below,
p = 2.37e-23, which is \<\< 0.05. Hence, the two groups are
statistically different.

``` r
ggplot(subject) +
  aes(time_length(age, "year"),
      fill=as.factor(infancy_vac)) +
  geom_histogram(show.legend=FALSE) +
  facet_wrap(vars(infancy_vac), nrow=2) +
  xlab("Age in years")
```

    `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](Class19_files/figure-commonmark/unnamed-chunk-12-1.png)

``` r
# Or use wilcox.test() 
x <- t.test(time_length( wp$age, "years" ),
       time_length( ap$age, "years" ))

x$p.value
```

    [1] 2.372101e-23

**Joining Multiple Tables**

Read the specimen and ab_titer tables into R and store the data as
`specimen` and `titer` named data frames.

``` r
specimen <- read_json("https://www.cmi-pb.org/api/specimen", simplifyVector = TRUE)
titer <- read_json("https://www.cmi-pb.org/api/plasma_ab_titer", simplifyVector = TRUE)
```

> > **Q10.** Complete the code to join specimen and subject tables to
> > make a new merged data frame containing all specimen records along
> > with their associated subject details:

``` r
meta <- inner_join(specimen, subject)
```

    Joining with `by = join_by(subject_id)`

``` r
dim(meta)
```

    [1] 1503   14

``` r
head(meta)
```

      specimen_id subject_id actual_day_relative_to_boost
    1           1          1                           -3
    2           2          1                            1
    3           3          1                            3
    4           4          1                            7
    5           5          1                           11
    6           6          1                           32
      planned_day_relative_to_boost specimen_type visit infancy_vac biological_sex
    1                             0         Blood     1          wP         Female
    2                             1         Blood     2          wP         Female
    3                             3         Blood     3          wP         Female
    4                             7         Blood     4          wP         Female
    5                            14         Blood     5          wP         Female
    6                            30         Blood     6          wP         Female
                   ethnicity  race year_of_birth date_of_boost      dataset
    1 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    2 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    3 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    4 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    5 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    6 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
             age
    1 14949 days
    2 14949 days
    3 14949 days
    4 14949 days
    5 14949 days
    6 14949 days

> > **Q11.** Now using the same procedure join meta with titer data so
> > we can further analyze this data in terms of time of visit aP/wP,
> > male/female etc.

``` r
abdata <- inner_join(titer, meta)
```

    Joining with `by = join_by(specimen_id)`

``` r
dim(abdata)
```

    [1] 52576    21

> **Q12.** How many specimens (i.e. entries in abdata) do we have for
> each isotype?

``` r
table(abdata$isotype)
```

      IgE   IgG  IgG1  IgG2  IgG3  IgG4 
     6698  5389 10117 10124 10124 10124 

## 4. Examine IgG Ab titer levels

``` r
igg <- abdata |> filter(isotype == "IgG")
head(igg)
```

      specimen_id isotype is_antigen_specific antigen        MFI MFI_normalised
    1           1     IgG                TRUE      PT   68.56614       3.736992
    2           1     IgG                TRUE     PRN  332.12718       2.602350
    3           1     IgG                TRUE     FHA 1887.12263      34.050956
    4          19     IgG                TRUE      PT   20.11607       1.096366
    5          19     IgG                TRUE     PRN  976.67419       7.652635
    6          19     IgG                TRUE     FHA   60.76626       1.096457
       unit lower_limit_of_detection subject_id actual_day_relative_to_boost
    1 IU/ML                 0.530000          1                           -3
    2 IU/ML                 6.205949          1                           -3
    3 IU/ML                 4.679535          1                           -3
    4 IU/ML                 0.530000          3                           -3
    5 IU/ML                 6.205949          3                           -3
    6 IU/ML                 4.679535          3                           -3
      planned_day_relative_to_boost specimen_type visit infancy_vac biological_sex
    1                             0         Blood     1          wP         Female
    2                             0         Blood     1          wP         Female
    3                             0         Blood     1          wP         Female
    4                             0         Blood     1          wP         Female
    5                             0         Blood     1          wP         Female
    6                             0         Blood     1          wP         Female
                   ethnicity  race year_of_birth date_of_boost      dataset
    1 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    2 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    3 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    4                Unknown White    1983-01-01    2016-10-10 2020_dataset
    5                Unknown White    1983-01-01    2016-10-10 2020_dataset
    6                Unknown White    1983-01-01    2016-10-10 2020_dataset
             age
    1 14949 days
    2 14949 days
    3 14949 days
    4 16045 days
    5 16045 days
    6 16045 days

> > **Q13.** Complete the following code to make a summary boxplot of Ab
> > titer levels (MFI) for all antigens:

``` r
ggplot(igg) +
  aes(MFI_normalised, antigen) +
  geom_boxplot() + 
    xlim(0,75) +
  facet_wrap(vars(visit), nrow=2)
```

    Warning: Removed 5 rows containing non-finite outside the scale range
    (`stat_boxplot()`).

![](Class19_files/figure-commonmark/unnamed-chunk-19-1.png)

> > **Q14.** What antigens show differences in the level of IgG antibody
> > titers recognizing them over time? Why these and not others?

A: From the plot, it appears that the FIM2/3, PT, PRN, and FHA antigents
show differences in IgG levels over time. This might be because these
antigens are components of the TDAP booster, so only they trigger a
recall antibody response.

``` r
igg |>
ggplot() +
  aes(MFI_normalised, antigen, col=infancy_vac ) +
  geom_boxplot(show.legend = FALSE) + 
  xlim(0,75) +
  facet_wrap(vars(infancy_vac, visit), nrow=2)
```

    Warning: Removed 5 rows containing non-finite outside the scale range
    (`stat_boxplot()`).

![](Class19_files/figure-commonmark/unnamed-chunk-20-1.png)

> > **Q15.** Filter to pull out only two specific antigens for analysis
> > and create a boxplot for each. You can chose any you like.

``` r
igg |>
  filter(antigen %in% c("TT", "FHA")) |>
  filter(visit %in% c(1:8)) |>
  ggplot() +
    aes(x = MFI_normalised,
        y = antigen,
        col = infancy_vac) +
  geom_boxplot(show.legend = TRUE) +
  facet_wrap(vars(visit), nrow = 2) +
  theme_bw()
```

![](Class19_files/figure-commonmark/unnamed-chunk-21-1.png)

> > **Q16.** What do you notice about these two antigens time courses?
> > What other antigens follow this trend of FIM2/3 and why?

A: Other antigens that follow the same time course pattern as FIM2/3
include PT, PRN and DT. These are all components of the TDAP booster
vaccine, so the booster functions to reactivate memory B cells against
them and drives a recall antibody response. Antigens that are not a
component of the vaccine, such as OVA, measles and PD1, do not change
over time.

> > **Q17.** Do you see any clear difference in aP vs. wP responses?

There is no clear difference betwee naP and wP responses, and the box
plots above are inconclusive.

``` r
abdata |> 
  filter(dataset == "2021_dataset") |> 
  filter(isotype == "IgG") |>
  filter(antigen == "PT") |>
  ggplot() +
    aes(x=planned_day_relative_to_boost,
        y=MFI_normalised,
        col=infancy_vac,
        group=subject_id) +
    geom_point() +
    geom_line() +
    geom_vline(xintercept=0, linetype="dashed") +
    geom_vline(xintercept=14, linetype="dashed") +
  labs(title="2021 dataset IgG PT",
       subtitle = "Dashed lines indicate day 0 (pre-boost) and 14 (apparent peak levels)")
```

![](Class19_files/figure-commonmark/unnamed-chunk-22-1.png)

## 5. Obtaining CMI-PB RNAseq data

``` r
url <- "https://www.cmi-pb.org/api/v2/rnaseq?versioned_ensembl_gene_id=eq.ENSG00000211896.7"
rna <- read_json(url, simplifyVector = TRUE) 
```

``` r
#meta <- inner_join(specimen, subject)
ssrna <- inner_join(rna, meta)
```

    Joining with `by = join_by(specimen_id)`

> > **Q18.** Make a plot of the time course of gene expression for IGHG1
> > gene (i.e. a plot of visit vs. tpm).

``` r
ggplot(ssrna) +
  aes(visit, tpm, group=subject_id) +
  geom_point() +
  geom_line(alpha=0.2)
```

![](Class19_files/figure-commonmark/unnamed-chunk-25-1.png)

> > **Q19.** Change your last plot to use x axis of
> > `planned_day_relative_to_boost` and filter to include only days less
> > than 100. What do you notice about the expression of this gene
> > (i.e. when is it at it’s maximum level)?

A: Based on the plot below, there is little to none expression before
the boost, and notably increases, and peaks around 7 days (or 1 week)
after the boost. Thereafter its expression decreases, and returns to
baselines roughly 3 weeks after the boost.

``` r
ssrna |>
  filter(planned_day_relative_to_boost < 100) |>
ggplot() +
  aes(planned_day_relative_to_boost, tpm, group=subject_id) +
  geom_point() +
  geom_line(alpha=0.2)
```

![](Class19_files/figure-commonmark/unnamed-chunk-26-1.png)

> > **Q20.** Does this pattern in time match the trend of antibody titer
> > data? If not, why not? What peaks first gene expression or antibody
> > levels?

A: No, gene expression peaks before antibody levels. DNA must be
transcribed into mRNA and translated into functional proteins before a
measurable immune response can occur. In the 2021 IgG dataset following
Q15-17, antigen levels peaked roughly 2-3 weeks after the booster shot,
while gene expression in Q20 peaked around a week after the booster
shot.
