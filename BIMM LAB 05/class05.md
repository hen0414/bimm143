# Class 5: Data Visualization with GGPLOT
Heidi Nguyen (TSS: 200024574)

- [Background](#background)
- [Time for Our First **ggplot2**](#time-for-our-first-ggplot2)
  - [Basis of every ggplot](#basis-of-every-ggplot)
  - [Adding Different Features to Our
    Plot?](#adding-different-features-to-our-plot)
- [Real Life Example: Gene Expression
  Plot](#real-life-example-gene-expression-plot)
  - [Questions about our data](#questions-about-our-data)
  - [Let’s make our plot attempt!](#lets-make-our-plot-attempt)
- [Going Further](#going-further)
  - [Questions about our new data](#questions-about-our-new-data)
  - [Limiting our Years: 1977 and
    2007](#limiting-our-years-1977-and-2007)

# Background

There are different ways to create graphs in R including the **base R
graphics** such as ‘plot()’ but also, packages such as **ggplot2** !

First, we will visualize how these graphs can look when using these 2
different systems!

We can use the built in “cars” data set given:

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

A quick base R plot - this is NOT a ggplot:

``` r
plot(cars)
```

![](class05_files/figure-commonmark/unnamed-chunk-2-1.png)

# Time for Our First **ggplot2**

Next, **ggplot2**

**PAUSE**: Before I am able to use ggplot2, I need to install the
package on my computer using the function ‘install.packages(“ggplot2”)’

Try to avoid installing it inside a Quarto code chunk because it would
try to re-install the package every time I render. Instead, directly
install it into your **R console**.

After it is installed, we need to load it into the Quarto using
‘library()’

``` r
library(ggplot2)
ggplot(cars)
```

![](class05_files/figure-commonmark/unnamed-chunk-3-1.png)

## Basis of every ggplot

When creating ggplots, we must have 3 inputs: These can include:

- **data**: data frame of what we want to plot

- **aesthetics**: the variables from our data set to help show
  visualizations of the plot

- **geoms**: how we want the plot to be drawn, what type of plot I want
  to visualize

``` r
ggplot(data=cars) + 
  aes(x=speed, y=dist) + 
  geom_point()
```

![](class05_files/figure-commonmark/unnamed-chunk-4-1.png)

## Adding Different Features to Our Plot?

First, we can add trend line layer to show the relationship between the
variables of ‘speed’ and ‘distance’

``` r
ggplot(data=cars) + 
  aes(x=speed, y=dist) + 
  geom_point() + 
  geom_smooth(method = "lm", se =FALSE)
```

    `geom_smooth()` using formula = 'y ~ x'

![](class05_files/figure-commonmark/unnamed-chunk-5-1.png)

Next, add some label annotations and customize the theme to give our
graph more visually appealing and easier to understand!

``` r
ggplot(data=cars) + 
  aes(x=speed, y=dist) + 
  geom_point() + 
  geom_smooth(method = "lm", se =FALSE )+
  theme_bw()+
    labs(x="Speed (MPH)",
       y="Stopping Distance (ft)", 
       title = "Stopping Distance of Some Old Cars")
```

    `geom_smooth()` using formula = 'y ~ x'

![](class05_files/figure-commonmark/unnamed-chunk-6-1.png)

# Real Life Example: Gene Expression Plot

Turning to a real life example, given this data set on some gene
expression, we will dive in on the effects of a new anti-viral drug
being tested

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

## Questions about our data

> Q1. Use the nrow() function to find out how many genes are in this
> dataset. What is your answer?

``` r
nrow(genes)
```

    [1] 5196

> Q2. Use the colnames() function and the ncol() function on the genes
> data frame to find out what the column names are (we will need these
> later) and how many columns there are. How many columns did you find?

``` r
colnames(genes)
```

    [1] "Gene"       "Condition1" "Condition2" "State"     

``` r
ncol(genes)
```

    [1] 4

> Q3.Use the table() function on the State column of this data.frame to
> find out how many ‘up’ regulated genes there are. What is your answer?

``` r
table(genes$State)
```


          down unchanging         up 
            72       4997        127 

> Q4. Using your values above and 2 significant figures. What fraction
> of total genes is up-regulated in this data set?

``` r
n.total <- nrow(genes)
n.up <- table(genes$State == "up")
round(table(genes$State)/nrow(genes) * 100, 2 )
```


          down unchanging         up 
          1.39      96.17       2.44 

## Let’s make our plot attempt!

``` r
ggplot(data=genes) + 
  aes(x=Condition1, y=Condition2, col=State) +
  geom_point()+ 
  scale_color_manual( values = c("blue","gray", "red")) + 
  labs(x="Control (no drug)", y= "Drug Treatment", title ="Gene Expression Impacts from Drug Treatments")
```

![](class05_files/figure-commonmark/unnamed-chunk-12-1.png)

# Going Further

We will be exploring the gapminder dataset, which contains information
on both economic and demographic data about certain nations since 1952!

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

## Questions about our new data

> Q1. How many entries are in this dataset?

``` r
nrow(gapminder)
```

    [1] 1704

> Q2. How many different “country” values are in this dataset?

``` r
length(table(gapminder$country))
```

    [1] 142

Time to make our first plot of `gdpPercap` vs `lifeExp`

``` r
ggplot(gapminder) +
  aes(x=gdpPercap, y=lifeExp) +
  geom_point(alpha=0.2)
```

![](class05_files/figure-commonmark/unnamed-chunk-16-1.png)

Adding the continent variable to our color aesthetic, it creates an even
more detailed plot:

``` r
ggplot(gapminder) +
  aes(x=gdpPercap, y=lifeExp, col=continent) +
  geom_point()
```

![](class05_files/figure-commonmark/unnamed-chunk-17-1.png)

Another useful layer we can add to explore big datasets like the one
given is called “facetting”:

``` r
ggplot(gapminder) +
  aes(x=gdpPercap, y=lifeExp, col=continent) +
  geom_point() + 
  facet_wrap(~continent)
```

![](class05_files/figure-commonmark/unnamed-chunk-18-1.png)

## Limiting our Years: 1977 and 2007

To focus our data set and filter it down to a smaller subset that
includes only 1977 and 2007, we will install and use **dplyr** package.

The first step is to run `install.packages("dplyr")` into our R console
and then load it with `library(dplyr)`.

``` r
library(dplyr)
```


    Attaching package: 'dplyr'

    The following objects are masked from 'package:stats':

        filter, lag

    The following objects are masked from 'package:base':

        intersect, setdiff, setequal, union

``` r
filter(gapminder, year==2007, country=="Ireland") 
```

      country continent year lifeExp     pop gdpPercap
    1 Ireland    Europe 2007  78.885 4109086     40676

``` r
filter(gapminder, year==1977, country=="Ireland") 
```

      country continent year lifeExp     pop gdpPercap
    1 Ireland    Europe 1977   72.03 3271900  11150.98

``` r
#gapminder$year
```

> Q1. Make a histogram of lifeExp fill color by continent

``` r
ggplot(gapminder) + 
  aes(lifeExp, fill=continent) + 
  geom_histogram()
```

    `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](class05_files/figure-commonmark/unnamed-chunk-20-1.png)

> Q2. Make a boxplot of lifeExp fill color by continent

``` r
ggplot(gapminder) + 
  aes(lifeExp, fill=continent) + 
  geom_boxplot()
```

![](class05_files/figure-commonmark/unnamed-chunk-21-1.png)
