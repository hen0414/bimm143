# Class 7: Machine Learning 1
Heidi Nguyen (TSS: 200024574)

## Background

Today, we will explore some core machine learning methods that are very
popular in bioinformatics. THese include **clustering** and
**dimensionallity reduction**.

## K-means

The main function in “base R” from K-means clustering is called
`k-means()`

Before we go too deep, let’s make up some “simple” data that we can
cluster and know if we are getting good results or not. To do this we
can use the `rnorm()` function:

``` r
#tells us how many things we wanna get back AKA output 
rnorm(10)
```

     [1]  1.1067543  1.2485473 -0.2845083  1.1448254 -0.2455167 -0.9017669
     [7]  0.4095091  1.1303797 -0.9875616 -0.7930718

``` r
hist(rnorm(100000))
```

![](class7_files/figure-commonmark/unnamed-chunk-2-1.png)

Give me 30 points centered at +3 and a second set with a mean of +3

``` r
tmp <- c( rnorm(30, mean = -3), rnorm(30, mean=+3) )
x <- cbind(tmp, rev(tmp))
x
```

                 tmp           
     [1,] -3.1781858  2.4271340
     [2,] -3.0516794  2.2461413
     [3,] -0.5859336  1.5432173
     [4,] -3.7133189  2.7794921
     [5,] -1.3453053  1.7900188
     [6,] -2.8772171  3.1277349
     [7,] -5.6419782  1.7688757
     [8,] -3.2622460  3.9919323
     [9,] -3.9924461  4.0942238
    [10,] -1.7831004  3.0403234
    [11,] -5.6763662  2.7637090
    [12,] -4.5386878  4.8999542
    [13,] -2.4122999  4.9922143
    [14,] -3.1246247  4.0219771
    [15,] -5.7914348  2.9869868
    [16,] -2.9126033 -0.9651788
    [17,] -3.2341058  3.7632189
    [18,] -3.3101867  2.6513364
    [19,] -1.9377271  2.3274762
    [20,] -3.3047828  2.0044112
    [21,] -2.2016846  4.7244475
    [22,] -3.4499257  3.3267429
    [23,] -5.4280270  2.3420909
    [24,] -3.3045876  2.6121748
    [25,] -3.5173796  5.2809928
    [26,] -2.8858294  2.8118146
    [27,] -3.8758598  3.0448522
    [28,] -2.8464541  4.0425898
    [29,] -3.0957861  1.9038277
    [30,] -2.4335463  1.9310919
    [31,]  1.9310919 -2.4335463
    [32,]  1.9038277 -3.0957861
    [33,]  4.0425898 -2.8464541
    [34,]  3.0448522 -3.8758598
    [35,]  2.8118146 -2.8858294
    [36,]  5.2809928 -3.5173796
    [37,]  2.6121748 -3.3045876
    [38,]  2.3420909 -5.4280270
    [39,]  3.3267429 -3.4499257
    [40,]  4.7244475 -2.2016846
    [41,]  2.0044112 -3.3047828
    [42,]  2.3274762 -1.9377271
    [43,]  2.6513364 -3.3101867
    [44,]  3.7632189 -3.2341058
    [45,] -0.9651788 -2.9126033
    [46,]  2.9869868 -5.7914348
    [47,]  4.0219771 -3.1246247
    [48,]  4.9922143 -2.4122999
    [49,]  4.8999542 -4.5386878
    [50,]  2.7637090 -5.6763662
    [51,]  3.0403234 -1.7831004
    [52,]  4.0942238 -3.9924461
    [53,]  3.9919323 -3.2622460
    [54,]  1.7688757 -5.6419782
    [55,]  3.1277349 -2.8772171
    [56,]  1.7900188 -1.3453053
    [57,]  2.7794921 -3.7133189
    [58,]  1.5432173 -0.5859336
    [59,]  2.2461413 -3.0516794
    [60,]  2.4271340 -3.1781858

``` r
plot(x)
```

![](class7_files/figure-commonmark/unnamed-chunk-4-1.png)

Now Try `kmeans()` on this input data `x`

``` r
# components tell you how to get results of this cluster 
k <- kmeans(x, centers = 2)
k
```

    K-means clustering with 2 clusters of sizes 30, 30

    Cluster means:
            tmp          
    1 -3.290444  2.942527
    2  2.942527 -3.290444

    Clustering vector:
     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

    Within cluster sum of squares by cluster:
    [1] 90.43251 90.43251
     (between_SS / total_SS =  86.6 %)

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

            tmp          
    1 -3.290444  2.942527
    2  2.942527 -3.290444

> Q. Make a results figure of our data with points colored by cluster
> along with cluster centers?

``` r
plot(x, col = c(1,2) ) 
```

![](class7_files/figure-commonmark/unnamed-chunk-9-1.png)

``` r
plot(x, col = k$cluster) 
points(k$centers, col="blue", pch=15)
```

![](class7_files/figure-commonmark/unnamed-chunk-10-1.png)

> Q. Run kmeans again and cluster into 4 clusters producing a resuls
> figure with points colored by cluster and showing the cluster centers?

``` r
k4<- kmeans(x, centers = 4)
k4
```

    K-means clustering with 4 clusters of sizes 5, 24, 27, 4

    Cluster means:
             tmp           
    1 -0.8531607 -0.2260959
    2  3.2431718 -3.0282070
    3 -3.4766470  3.1817691
    4  2.4654156 -5.6344515

    Clustering vector:
     [1] 3 3 1 3 1 3 3 3 3 3 3 3 3 3 3 1 3 3 3 3 3 3 3 3 3 3 3 3 3 3 2 2 2 2 2 2 2 4
    [39] 2 2 2 2 2 2 1 4 2 2 2 4 2 2 2 4 2 2 2 1 2 2

    Within cluster sum of squares by cluster:
    [1] 25.3983321 38.1089126 58.1537683  0.9304607
     (between_SS / total_SS =  90.9 %)

    Available components:

    [1] "cluster"      "centers"      "totss"        "withinss"     "tot.withinss"
    [6] "betweenss"    "size"         "iter"         "ifault"      

``` r
k4$cluster
```

     [1] 3 3 1 3 1 3 3 3 3 3 3 3 3 3 3 1 3 3 3 3 3 3 3 3 3 3 3 3 3 3 2 2 2 2 2 2 2 4
    [39] 2 2 2 2 2 2 1 4 2 2 2 4 2 2 2 4 2 2 2 1 2 2

``` r
k4$centers
```

             tmp           
    1 -0.8531607 -0.2260959
    2  3.2431718 -3.0282070
    3 -3.4766470  3.1817691
    4  2.4654156 -5.6344515

``` r
plot(x, col = k4$cluster)
points(k$centers, col="blue", pch=15)
```

![](class7_files/figure-commonmark/unnamed-chunk-11-1.png)

> **N.B.** You need to tell K-means the number of clusters (i.e. selt
> `centers=2`)!!

One approach is to try different values for `centers` and then pick the
best one:

``` r
ans <- NULL 

for(i in 1:10) {
  cat(i, "\n")
km<- kmeans(x, centers = i)
ans <- c(ans,km$tot.withinss)
}
```

    1 
    2 
    3 
    4 
    5 
    6 
    7 
    8 
    9 
    10 

``` r
plot(ans, type="o", 
     xlab="Number of Clusters", 
     ylab="Total Sum of Square Distance")
```

![](class7_files/figure-commonmark/unnamed-chunk-13-1.png)

## Hierarchical Clustering

The main function in “base” R for is called `hclust()`

``` r
# hclust()
```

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
#one side of dendogram is below 30 while another side is above 30 
# main thing we look at is the crossbars 
abline(h=8, col="red")
```

![](class7_files/figure-commonmark/unnamed-chunk-16-1.png)

Once we have our `hclust` object (our “tree” or “cluster dendrogram”) we
can “cut” the tree to reveal the clustering pattern:

``` r
cutree(hc, h=8)
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 1 1 1 1 1 1 1 1 1 1 1 1 1 1 3 3 3 3 3 3 3 3
    [39] 3 3 3 3 3 3 2 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3

You can use either `h=` or `k=` arguments to `cutree()`

``` r
cutree(hc, k=4)
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 1 1 1 1 1 1 1 1 1 1 1 1 1 1 3 4 4 4 4 4 4 4
    [39] 4 4 4 3 4 4 2 4 4 4 4 4 3 4 4 4 4 3 4 3 4 4

> Q. Make a plot of input data `x` with my clusters from `hclust()` (i.e
> colored by cluster membership from cutting the tree)

``` r
grps <- cutree(hc, h=8)
plot(x, col = grps)
points(grps, col="blue", pch=15)
```

![](class7_files/figure-commonmark/unnamed-chunk-19-1.png)

## Principle Component Analysis (PCA)

PCA is a dimensionality reduction method that is popular for revealing
patterns in complex data sets.

### Analysis of UK Food Data

Let’s look at some data on eating habits of folks from the UK to see if
there are patterns and trends that have some regions being distinct from
others.

### Data Import

This data is made available in CSV format so we can use `read.csv()`:

``` r
url <- "https://tinyurl.com/UK-foods"
x <- read.csv(url, row.names=1)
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

> Q1. How many rows and columns are in your new data frame named x? What
> R functions could you use to answer this questions?

``` r
nrow(x)
```

    [1] 17

``` r
ncol(x)
```

    [1] 4

> Q2. Which approach to solving the ‘row-names problem’ mentioned above
> do you prefer and why? Is one approach more robust than another under
> certain circumstances? Some plots: HW

``` r
barplot(as.matrix(x), beside=T, col=rainbow(nrow(x)))
```

![](class7_files/figure-commonmark/unnamed-chunk-22-1.png)

> Q3. Changing what optional argument in the above barplot() function
> results in the following plot?:

``` r
barplot(as.matrix(x), beside=F, col=rainbow(nrow(x)))
```

![](class7_files/figure-commonmark/unnamed-chunk-23-1.png)

``` r
#changing T to F 
```

> Q4. Changing what optional argument in the above ggplot() code results
> in a stacked barplot figure?:

``` r
library(tidyr)
library(tibble)

x_long <- x |>
  rownames_to_column("Food") |>
  pivot_longer(
    cols = -Food,
    names_to = "Country",
    values_to = "Consumption"
  )

library(ggplot2)
ggplot(x_long) +
  aes(x = Country, y = Consumption, fill = Food) +
  geom_col(position = "stack") +
  theme_bw()
```

![](class7_files/figure-commonmark/unnamed-chunk-24-1.png)

### Pairs plots and heatmaps

One plot that can be useful fo relatively small datasets is a `pairs()`
plot.

> Q5. We can use the pairs() function to generate all pairwise plots for
> our countries. Can you make sense of the following code and resulting
> figure? What does it mean if a given point lies on the diagonal for a
> given plot?

``` r
pairs(x, col=rainbow(nrow(x)), pch=16)
```

![](class7_files/figure-commonmark/unnamed-chunk-25-1.png)

> Q6.Based on the pairs and heatmap figures, which countries cluster
> together and what does this suggest about their food consumption
> patterns? Can you easily tell what the main differences between N.
> Ireland and the other countries of the UK in terms of this data-set?:
> HW

Based on the pairs and heatmap figures, England and Wales cluter
together, suggesting that these countries have similar food consumption
habits! From the dataset, I can tell that Northern Ireland is the most
different from other nations but it can be hard to know what foods
contribute to its drastic differences!

> **Key Point**: Even relatively small datasets can prove challenging to
> interpret

Given that it is quite difficult to make sense of even this relatively
small data set. Hopefully, we can clearly see that a powerful analytical
method is absolutely necessary if we wish to observe trends and patterns
in larger datasets.

## PCA to the rescue!

The main function in “base” R for PCA is called `prcomp()`:

This function will require the transpose of our dataset

``` r
pca<- prcomp( t(x) )
```

We can see how well our PCA results are doing in terms of the *variance
captured* form the original data in each PC.

``` r
summary (pca)
```

    Importance of components:
                                PC1      PC2      PC3       PC4
    Standard deviation     324.1502 212.7478 73.87622 2.921e-14
    Proportion of Variance   0.6744   0.2905  0.03503 0.000e+00
    Cumulative Proportion    0.6744   0.9650  1.00000 1.000e+00

I can see what is in my `pca` result object by:

``` r
attributes(pca)
```

    $names
    [1] "sdev"     "rotation" "center"   "scale"    "x"       

    $class
    [1] "prcomp"

Of these `pca$x` is our main result. We can use it to make a results
figure often called a PCA plot (or score plot).

``` r
pca$x
```

                     PC1         PC2        PC3           PC4
    England   -144.99315   -2.532999 105.768945 -9.152022e-15
    Wales     -240.52915 -224.646925 -56.475555  5.560040e-13
    Scotland   -91.86934  286.081786 -44.415495 -6.638419e-13
    N.Ireland  477.39164  -58.901862  -4.877895  1.329771e-13

``` r
library(ggplot2)

ggplot(pca$x) + 
  aes(PC1, PC2) + 
  geom_point(col=c("orange", "red", "blue", "darkgreen"))
```

![](class7_files/figure-commonmark/unnamed-chunk-30-1.png)

> Q7. Complete the code below to generate a plot of PC1 vs PC2. The
> second line adds text labels over the data points.: HW

``` r
# Create a data frame for plotting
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

![](class7_files/figure-commonmark/unnamed-chunk-31-1.png)

> Q8. Customize your plot so that the colors of the country names match
> the colors in our UK and Ireland map and table at start of this
> document.

``` r
country_colors <- c("England" = "orange",
  "Wales" = "red",
  "Scotland" = "blue",
  "N.Ireland" = "darkgreen"
)

ggplot(pca$x) +
  aes(x = PC1, y = PC2, label = rownames(pca$x)) +
  geom_point(size = 3) +
  geom_text(vjust = -0.5,
            col = country_colors[rownames(pca$x)]) +
  xlim(-270, 500) +
  xlab("PC1") +
  ylab("PC2") +
  theme_bw()
```

![](class7_files/figure-commonmark/unnamed-chunk-32-1.png)

Now, we can calcuate how much variation in the original data each PC
accounts for!

``` r
v <- round( pca$sdev^2/sum(pca$sdev^2) * 100 )
v
```

    [1] 67 29  4  0

We can also examine the importance of each PC!

``` r
z <- summary(pca)
z$importance
```

                                 PC1       PC2      PC3          PC4
    Standard deviation     324.15019 212.74780 73.87622 2.921348e-14
    Proportion of Variance   0.67444   0.29052  0.03503 0.000000e+00
    Cumulative Proportion    0.67444   0.96497  1.00000 1.000000e+00

These results can be summarized into a scree plot:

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

![](class7_files/figure-commonmark/unnamed-chunk-35-1.png)

A “loadings” plot can show us how the original dimensions/variables
contribute to our new PC axis. THis is detailed in the `pca$rotation`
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

``` r
ggplot(pca$rotation) + 
  aes(PC1, row.names(pca$rotation))+ 
  geom_col()
```

![](class7_files/figure-commonmark/unnamed-chunk-37-1.png)

Let’s focus on PC1 loeading plots:

``` r
ggplot(pca$rotation) +
  aes(x = PC1, 
      y = reorder(rownames(pca$rotation), PC1)) +
  geom_col(fill = "steelblue") +
  xlab("PC1 Loading Score") +
  ylab("") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 9))
```

![](class7_files/figure-commonmark/unnamed-chunk-38-1.png)

> Q9. Generate a similar ‘loadings plot’ for PC2. What two food groups
> feature prominantely and what does PC2 maninly tell us about?

``` r
  ggplot(pca$rotation) +
aes(x = PC2, 
      y = reorder(rownames(pca$rotation), PC2)) +
  geom_col(fill = "steelblue") +
  xlab("PC2 Loading Score") +
  ylab("") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 9))
```

![](class7_files/figure-commonmark/unnamed-chunk-39-1.png)

The main two groups that feature preominantely are fresh potatoes and
soft drinks! This means that PC2 mainly shows differences in food
consumption patterns between nations!
