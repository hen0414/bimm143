# Class 12: Genome Informatics
Heidi Nguyen (TSS: 200024574)

> Q13. Read this file into R and determine the sample size for each
> genotype and their corresponding median expression levels for each of
> these genotypes

First read the population data

``` r
# Read in the population data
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

``` r
library(ggplot2)
```

Let’s make a boxplot

``` r
ggplot(expr) + aes(geno, exp, fill=geno) + 
  geom_boxplot(notch=TRUE)
```

![](class17_files/figure-commonmark/unnamed-chunk-5-1.png)

Now, let’s find the median expression levels:

``` r
# Save boxplot statistics
b <- boxplot(exp ~ geno, data = expr, plot = FALSE)

# View the sample sizes for each genotypes
b$names
```

    [1] "A/A" "A/G" "G/G"

``` r
b$n
```

    [1] 108 233 121

``` r
#FInd median expression and check it 

b$stats[3, ]
```

    [1] 31.24847 25.06486 20.07363

``` r
tapply(expr$exp, expr$geno, median)
```

         A/A      A/G      G/G 
    31.24847 25.06486 20.07363 

> Q14. Generate a boxplot with a box per genotype, what could you infer
> from the relative expression value between A/A and G/G displayed in
> this plot? Does the SNP effect the expression of ORMDL3?

``` r
library(ggplot2)

ggplot(expr) + aes(geno, exp, fill = geno) +
  geom_boxplot(notch = TRUE) +
  labs(title = "ORMDL3 Expression by Genotype",
       x = "Genotype",
       y = "ORMDL3 Expression")
```

![](class17_files/figure-commonmark/unnamed-chunk-8-1.png)
