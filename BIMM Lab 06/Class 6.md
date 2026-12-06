# Class 6: R Functions
Heidi Nguyen (TSS: 200024574)

- [Background](#background)
- [Question 1: Write your first R function:
  add()](#question-1-write-your-first-r-function-add)
- [Question 2: Write a generate_dna()
  function](#question-2-write-a-generate_dna-function)
- [Question 3: Write a generate_protein()
  function](#question-3-write-a-generate_protein-function)
- [Question 4: Generate random protein sequences of length 6 to
  13](#question-4-generate-random-protein-sequences-of-length-6-to-13)
- [Question 5: BLASTp search against nr — are your peptides “unique in
  nature”?](#question-5-blastp-search-against-nr--are-your-peptides-unique-in-nature)
- [Question 6: Connecting your findings to immunology (MHC class II and
  T-cell
  activation)](#question-6-connecting-your-findings-to-immunology-mhc-class-ii-and-t-cell-activation)

# Background

This week we are introducing R functions and how to write our own
functions!

All functions in R should have at least 3 things:

- a *name* (we pick that and use it to call the function)
- input *arguments* (one or more comma separated inputs that go inside
  the brackets when we call the function)
- the *body* (the lines of R code that do the work of the function)

# Question 1: Write your first R function: add()

Here, we will create a simple function add() to add numbers together.

> **Q1A.** Your first version of the function should add two input
> numbers together. For example, add(4,7) should return 11. \[1 pt\]

``` r
#first, assign a function to the word add that considers 2 numbers. 
# in this code, i chose x and y to represent the numbers so the function can consider 
# **ANY** numbers the users want to put in! i am considering them as placeholders!

add <- function(x, y) {
  (x + y)
}
```

Now, I am going to test this function to make sure it works!

``` r
add(4,7)
```

    [1] 11

> **Q1B.** For you second version, adapt your first function so it can
> take a single input vector or two inputs as before. For example,
> add(4, 7) and add( c(4,7,10) ). \[1 pt\]

``` r
#here, i will modify my original function by making y = 0 

#doing this, the y input is not required by users and can still work if users 
#only want to enter a single input 

add <- function(x, y = 0) {

#I also modified the (x+y) to sum(x, y) #because this allows all numbers to be added together
#instead of doing it separately!
  sum(x, y)
}

#Doing this, we create a function that does BOTH single inputting vector 
#or two just as before
```

Again, I am going to test this function to make sure it works!

``` r
#Testing with two numbers
add(4,7)
```

    [1] 11

``` r
#Testing with a vector 
add( c(4,7,10))
```

    [1] 21

> **Q1C.** Finally, on your own (outside of class) create a third
> version of your function that can add any number of inputs that the
> user provides. For example, add(1, 2, 3, -4) should return 2. Hint:
> explore the … (dots) argument or the base R function sum(). \[2 pts\]

``` r
# Based on the requirements so users can add ANY number of inputs, we replace 
#the x and y with .... 

# This allows the different # of inputs to be considered

add <-function(...) {

#Now, I include the sum() base R function because it creates 
#one total of all the numbers that are inputted

sum(...)
}
```

Again, I am going to test this function to make sure it works with ALL
three functions!!

``` r
# Function with two numbers
add(4,7)
```

    [1] 11

``` r
# Function with vector 
add(c(4, 7, 10))
```

    [1] 21

``` r
# Function with 4 number of inputs
add(1, 2, 3, -4)
```

    [1] 2

# Question 2: Write a generate_dna() function

NOTE: this part was confusing as I was absent so I asked my classmate to
help guide me so the format matches as if I were in attendance(but I
still added comments in the code to show my understanding)

Here, we will explore the function generate_dna() that returns a random
DNA sequence specified by the user!

> **Q2A.** Your first version should return a multi-element vector of
> single character nucleotides. For example generate_dna(6) might return
> “A”, “T”, “T”, “G”, “A”, “C”. \[1 pt\]

Useful base R functions that you may (or may not) find useful for this
lab include: `sample()`, `paste()`, `paste0()`, `if()`, ‘for()’,
`sapply()`, `nchar()`, and `cat()`.

The `sample()` function looks useful. There are two **required
arguments** (i.e. inputs I must give that don’t have a default value)

``` r
#I am first testing sample() to see the purpose of it 

#The x=1:10 shows me a range of numbers from 1 to 10 and the size allows R to choose 4 numbers randomly from the range given 
sample(x=1:10, size=4)
```

    [1] 7 6 1 8

We can use this with “A”, “G”, “C”, and “T” as inputs x to random
nucleotide sequence:

``` r
# Using the same function, I replace the numbers with nucleotides

# C() combines the four nucleotides into one organized vector 

# Setting size to 15, R can choose the 15 nucleotides 

# Replace = TRUE gives the chance for the same nucleotides to be picked more than once 

sample(x=c("A", "G", "T", "C"), size=15, replace = TRUE)
```

     [1] "G" "T" "C" "C" "G" "T" "A" "A" "A" "T" "T" "G" "C" "C" "G"

YAY! We have a working snuppet of code that does something useful! This
we can serve as the “body” of our first `generate_dna()` function.

``` r
# the len inside function() represents the sequence's length 
#instead of committing to a specific number 

# the len for the `size = ` represents the number of nucleotides depending on the users 

generate_dna <- function(len) {
  sample(x=c("A", "G", "T", "C"), size=len, replace = TRUE)
}
```

Time to test our function!

``` r
generate_dna(6)
```

    [1] "G" "T" "A" "A" "C" "C"

> **Q2B.** Your second version should optionally be able to return
> either a multi-element vector of single character nucleotides (as
> before) or a single character string (not a vector of single letters
> but a singe vector of multiple letters). For example “AAGGCTG”. \[1
> pt\]

``` r
# paste() allows me to combine the nucleotides into one string of DNA 
# collapse = "" allows nucleotides to join w/o spaces as i want the sequence to be continous 
paste( c("A", "G", "T", "C"), collapse="")
```

    [1] "AGTC"

``` r
#this allows me to see how the system can pick between 2 results 

flag <- FALSE 
# this flag allows me to see what happens when conditions are just not true 

if(flag) {
  cat("look at me! We are in here")
} else{
  cat("NOOOOO!")
  
# if the flag is true, the first message will print but if false, 
#it will print the second message
}
```

    NOOOOO!

Let’s combine these two new things into our new improved function:

``` r
# the purpose of this modification is to have the choice of separate nucleotides 
#vs one DNA string 

generate_dna <- function(len, collapse=FALSE) {
# collapse = FALSE creates two output possibilities by making the function #return as separate nucleotides unless asked otherwise 
  
  #Multi-element nucleotide vector 
   s <- sample(x=c("A", "G", "T", "C"), size=len, replace = TRUE)

if(collapse){
  #Make a single element vector 
  s <- paste(s, collapse = "")
  #cat("you picked TRUEEE!")
}
  #depending on if users enter TRUE or FALSE in the collapse part of the function, 
  #it will either combine or separate the nucleotide letters!

# if(collapse) to see if TRUE was chosen 
  return(s)

}
```

Time to test our functions!

``` r
generate_dna(6, collapse = F)
```

    [1] "A" "G" "G" "T" "T" "G"

``` r
# this part tests to see if function spits out separate nucleotides 

generate_dna(6, collapse = T)
```

    [1] "ACTGTA"

``` r
# this part tests to see if function combines all nucleotides into one 

generate_dna(6)
```

    [1] "A" "C" "A" "T" "G" "G"

``` r
# this part ensures the default of FALSE is still working 
```

> **Q2C.** Finally, create a final version of your function that prints
> out a FASTA format sequence with an id line indicating the sequence
> length. For example: len9 CGAAGGCTG Be sure to include clear comments
> that explain each step of your function. \[2 pts\]

``` r
#in this part, we are seeing how a FASTA id line can be created # paste() here helps us create a header that stgates how long the DNA is (a common theme in this format)
len <- 9 
paste(">len", len, sep="")
```

    [1] ">len9"

``` r
#modifying the og code once again so users have the option 
#to print the sequence in the specifc FASTA format 
#length is chosen by user and 
#fasta = FALSE because users can decide if #they want their sequence to be in the fasta format or not
generate_dna <- function(len, fasta=FALSE) {

  #Multi-element nucleotide vector 
   s <- sample(x=c("A", "G", "T", "C"), size=len, replace = TRUE)
   
# used sample() to generate random nuelcotides based on length users insert and saved them as s for later use
  
if(fasta){
  #Make a single element vector 
  s <- paste(s, collapse = "")

# if(fasta) statement helps determine the format; 
#if users pick TRUE, then it will be formatted as FASTA 
# paste() combines the nucleotides into one string 
  
  ##Add fasta id line 
  # combining id line and the string with \n because the format requires
#header and sequences on different lines
  id <- paste(">length", len, sep="")
  s <- paste(id, s, sep="\n")
  
#cat() prints the FASTA sequences
  cat(s)
}
   return(s)
}
```

Again, time to test our function!

``` r
x <- generate_dna(10, fasta=T)
```

    >length10
    AGCCCAGCGC

# Question 3: Write a generate_protein() function

Write a function generate_protein() that returns a random
peptide/protein sequence of a length specified by the user. For example
generate_protein(6) might return “WQRTAG”. Your function should:

- Use the single-letter code for all 20 standard amino acids and no
  other letters (see earlier list at the beginning of this handout)and
  include clear comments that explain each step of your function. \[2
  pts\]

``` r
#using almost same format to q2 (with some small additions/tweaks) B/C 
#this is similar structure to question 2 where i am creating a function to randomly #generating a protein sequence of a length specified by user with option to use fasta form 

#using c() to organize all 20 amino acids into one vector and saved it as aa
aa <- c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I",
        "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V")

# length is chosen by user and fasta = FALSE 
#because users can decide if they want their sequence to be in the fasta format or not
generate_protein <- function(len, fasta=FALSE) {
  
  #Multi-element amino acid vector 
  #the sample() allows users to select amino acids randomly from the stored aa 
  #size = len decides how many amino acids are picked 
  # replace = TRUE allows same amino acids to be used again
  # saved as s for later use
  s <- sample(x=aa, size=len, replace = TRUE)
  
  if(fasta) {
    # if(fasta) checks to see if users chose TRUE and if that happens, 
  #the format will be FASTA
    #Make a single element vector AKA combining amino acids into one continous sequence 
    s <- paste(s, collapse = "")
    
  #Add fasta ID line
   id <- paste(">length", len, sep="")
  s <- paste(id, s, "\n", sep="\n")
  cat(s)
  }
  return(s)
}
```

Time to test function:

``` r
x <- generate_protein(6, fasta=T)
```

    >length6
    CMLFGR

# Question 4: Generate random protein sequences of length 6 to 13

Adapt and use your generate_protein() function to generate a series of
random protein sequences ranging from 6 to 13 amino acids in length (one
sequence per length). Take advantage of the base R function for() or
sapply() so that you do not have to call generate_protein() eight times
by hand.

``` r
#this shows what we are trying NOT to do 
#this method showcases manually inserting the function 8x with 
#different lengths to get 8 different sequences 

x <- generate_protein(6, fasta=T)
```

    >length6
    DIWEGM

``` r
x <- generate_protein(7, fasta=T)
```

    >length7
    NCWDVNT

``` r
x <- generate_protein(8, fasta=T)
```

    >length8
    DMMTWNAE

``` r
x <- generate_protein(9, fasta=T)
```

    >length9
    CCHREKLRV

``` r
x <- generate_protein(10, fasta=T)
```

    >length10
    ANLYLDDPQM

``` r
x <- generate_protein(11, fasta=T)
```

    >length11
    AWSSEPFDKAC

``` r
x <- generate_protein(12, fasta=T)
```

    >length12
    SPIMWTCPETVC

``` r
x <- generate_protein(13, fasta=T)
```

    >length13
    YIMSGNGYDRVHV

We can do this with a \`for()’ loop. A for loop iterates over each
element.

``` r
#using i in 1:10 to go through each of the numbers from 1-10 and repeat code within loop 
for(i in 1:10) {
  cat(i, "\n")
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
# using len in 6:13 alters length of sequences from 6-13 amino acids 
for(len in 6:13){
  cat("length=", len, "\n")
  x <- generate_protein(len, fasta=T)
}
```

    length= 6 
    >length6
    CGKEQW

    length= 7 
    >length7
    CGLMENG

    length= 8 
    >length8
    GQQACLEQ

    length= 9 
    >length9
    IFFENMPYH

    length= 10 
    >length10
    FDKCMMRNPE

    length= 11 
    >length11
    YYVPIGVIVWH

    length= 12 
    >length12
    FLTKHIWWEKQP

    length= 13 
    >length13
    MNRDNDDHTLASL

``` r
#sapply() is just another method to repeat/loop the generate_protein()
sapply(3:13, generate_protein, fasta=T)
```

    >length3
    EVW

    >length4
    SRMN

    >length5
    SQFWR

    >length6
    NDANYC

    >length7
    GLTWKAK

    >length8
    VICFLQTE

    >length9
    HIRIRAMCT

    >length10
    SIVVNGPTSE

    >length11
    YNHSNYPLRFE

    >length12
    MLKFSTFCDCWG

    >length13
    LHSELDYQPFKYM

     [1] ">length3\nEVW\n\n"            ">length4\nSRMN\n\n"          
     [3] ">length5\nSQFWR\n\n"          ">length6\nNDANYC\n\n"        
     [5] ">length7\nGLTWKAK\n\n"        ">length8\nVICFLQTE\n\n"      
     [7] ">length9\nHIRIRAMCT\n\n"      ">length10\nSIVVNGPTSE\n\n"   
     [9] ">length11\nYNHSNYPLRFE\n\n"   ">length12\nMLKFSTFCDCWG\n\n" 
    [11] ">length13\nLHSELDYQPFKYM\n\n"

# Question 5: BLASTp search against nr — are your peptides “unique in nature”?

> **Q5Graph**. In your quarto report create a fill in table along the
> lines of the following:

| Length (aa) | Best hit % identity | Best hit % coverage | Unique? (Y/N) |
|:-----------:|:-------------------:|:-------------------:|:-------------:|
|      6      |        100%         |        100%         |       N       |
|      7      |        100%         |        100%         |       N       |
|      8      |        100%         |        100%         |       N       |
|      9      |        100%         |         89%         |       Y       |
|     10      |        100%         |         90%         |       Y       |
|     11      |         90%         |         91%         |       Y       |
|     12      |       81.82%        |         92%         |       Y       |
|     13      |       83.33%        |         92%         |       Y       |

> **Q5A**.At which sequence length do your randomly generated peptides
> start to look “unique in nature”(i.e. no 100% coverage + 100% identity
> hit)?

Based on the given results of my BLASTP, the peptides began to look
unique in nature around sequence length 9 AKA 9 amino acids. This is
where they did not have both 100% coverage and 100% identity hit as it
only had an 89% coverage but had an 100% identity hit!

> **Q5B**.Speculate why very short random peptides are almost always
> found in nr, while longer ones typically are not. Your answer should
> refer both to the size of the sequence space (20^𝐿 for a peptide of
> length 𝐿) and to the size of the known protein universe.

Short random peptides are almost always found in the nr database because
it would result in less possible combinations of amino acid. When we
look at 20^L, we know it refers to the different sequences that can be
possible for a given length. When the length continues to increase in a
peptide, the amount of possible combinations also increase. However,
because the size of the known protein universe only contains a certain
number of sequences, longer peptides provide less of a likelihood in
showing a true match as there would be too many possibilites to
consider!

# Question 6: Connecting your findings to immunology (MHC class II and T-cell activation)

In 3–6 sentences total and using your Q5 data and the reasoning from
Q5b, what do you think this minimum length is and why might it be a bad
design choice for the immune system to present very short peptides?

Based on the blast results seen in Q5, my prediction for the minimum
length would be 9 amino acids because based on my own data, this was the
actual length where my peptide did not have an exact match in our
database. Just like we had recapped, short random peptides do not have
as many amino acid combinations and can result in showing up more in the
proteins that are already present. Because of this, if the immune system
presented very short peptides it would be difficult to differentiate
between what are our body’s true proteins vs foreign subjects such as
pathogens.
