# Class 9: Structural Bioinformatics (pt1)
Heidi Nguyen (TSS: 200024574)

## Background

The [PDB database](http://www.rcsb.org/) is the main repository of the
biomolecular structure information. Let’s have a look at the composition
of this database:

Visit PDB and Click: Analyze \> PDB Statistics \> Experimental Method \>
Summary

We can “scrape” data from this page with the **datapasta** package that
we can install from CRAN `install.packages("datapasta")`

Then “Addins \> Paste as data.frame”:

``` r
pdb
```

               Molecular.Type X-ray.▼    EM   NMR Integrative Multiple.methods
    1          Protein (only)  184731 25754 12904         365              232
    2 Protein/Oligosaccharide   10716  4037    34           8               11
    3              Protein/NA    9341  7520   288          27                8
    4     Nucleic acid (only)    3216   347  1599           3               15
    5                   Other     178    27    35           4                0
    6  Oligosaccharide (only)      11     1     6           0                1
    7                   Total  208193 37686 14866         407              267
      Neutron Other  Total
    1      86    32 224104
    2       1     0  14807
    3       0     0  17184
    4       3     1   5184
    5       0     0    244
    6       0     4     23
    7      90    37 261546

> Q1. What percentage of structures in the PDB are solved by X-Ray and
> Electron Microscopy

``` r
pdb$`X-ray.▼`[7]/pdb$Total[7] * 100
```

    [1] 79.60091

``` r
pdb$EM[7]/pdb$Total[7] * 100
```

    [1] 14.40894

> Q2. What proportion of structures in the PDB are protein?

``` r
prot.ind <- pdb$Molecular.Type == "Protein (only)"
pdb$Total[prot.ind]
```

    [1] 224104

``` r
total.ind <- pdb$Molecular.Type == "Total"
pdb$Total[total.ind]
```

    [1] 261546

> Q3. Type HIV in the PDB website search box on the home page and
> determine how many HIV-1 protease structures are in the current PDB?

Typing HIV-1 protease in the PDB website, it revealed that there were
around 1,198 structures that exists!

## The Mole-star viewer

This viewer is embeded into many newer bioinformatics databses including
the PDB and UniProt. The viwer is also accesible from its homepage:
https://molstar.org

![The HIV-Pr dimer bound to a drug molecule](1HSG.png)

HIV-Protease (or HIV-PR for short) is a critical HIV enzyme required for
virus replication. It is an Aspartal prtease, which means it uses Asp
amino acid residues to cleave viral proteins.

![The HIV-Pr dimer w/ water](1HSGwater.png) \>Q4. Water molecules
normally have 3 atoms. Why do we see just one atom per water molecule in
this structure?

While water molecules usually have the structure of two hydrogen atoms
and one oxygen atoms, we only see the oxygen because hydrogens are
usually too small. Their lack of electron density make it hard for the
system to detect them whereas oxygens are easier to view because it
contains. more electrons.

> Q5. There is a critical “conserved” water molecule in the binding
> site. Can you identify this water molecule? What residue number does
> this water molecule have.

The critical conserved water molecule is located in chain B of the
residue \# 308 aka HOH 308.

> Q6. Generate and save a figure clearly showing the two distinct chains
> of HIV-protease along with the ligand. You might also consider showing
> the catalytic residues ASP 25 in each chain and the critical water (we
> recommend “Ball & Stick” for these side-chains). Add this figure to
> your Quarto document.

![Molecular surface display showing binding site/inhibitor
fit](1HSGligand.png)

## Bio3D in R

The **bio3d** package is for structural bioinformatics and allows us to
read structural data and perform bioinformatics analysis all within R
itself:

``` r
library(bio3d)

hiv <- read.pdb("1hsg")
```

      Note: Accessing on-line PDB file

``` r
hiv 
```


     Call:  read.pdb(file = "1hsg")

       Total Models#: 1
         Total Atoms#: 1686,  XYZs#: 5058  Chains#: 2  (values: A B)

         Protein Atoms#: 1514  (residues/Calpha atoms#: 198)
         Nucleic acid Atoms#: 0  (residues/phosphate atoms#: 0)

         Non-protein/nucleic Atoms#: 172  (residues: 128)
         Non-protein/nucleic resid values: [ HOH (127), MK1 (1) ]

       Protein sequence:
          PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGGFIKVRQYD
          QILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPQITLWQRPLVTIKIGGQLKE
          ALLDTGADDTVLEEMSLPGRWKPKMIGGIGGFIKVRQYDQILIEICGHKAIGTVLVGPTP
          VNIIGRNLLTQIGCTLNF

    + attr: atom, xyz, seqres, helix, sheet,
            calpha, remark, call

``` r
head(hiv$atom)
```

      type eleno elety  alt resid chain resno insert      x      y     z o     b
    1 ATOM     1     N <NA>   PRO     A     1   <NA> 29.361 39.686 5.862 1 38.10
    2 ATOM     2    CA <NA>   PRO     A     1   <NA> 30.307 38.663 5.319 1 40.62
    3 ATOM     3     C <NA>   PRO     A     1   <NA> 29.760 38.071 4.022 1 42.64
    4 ATOM     4     O <NA>   PRO     A     1   <NA> 28.600 38.302 3.676 1 43.40
    5 ATOM     5    CB <NA>   PRO     A     1   <NA> 30.508 37.541 6.342 1 37.87
    6 ATOM     6    CG <NA>   PRO     A     1   <NA> 29.296 37.591 7.162 1 38.40
      segid elesy charge
    1  <NA>     N   <NA>
    2  <NA>     C   <NA>
    3  <NA>     C   <NA>
    4  <NA>     O   <NA>
    5  <NA>     C   <NA>
    6  <NA>     C   <NA>

``` r
pdbseq(hiv)
```

      1   2   3   4   5   6   7   8   9  10  11  12  13  14  15  16  17  18  19  20 
    "P" "Q" "I" "T" "L" "W" "Q" "R" "P" "L" "V" "T" "I" "K" "I" "G" "G" "Q" "L" "K" 
     21  22  23  24  25  26  27  28  29  30  31  32  33  34  35  36  37  38  39  40 
    "E" "A" "L" "L" "D" "T" "G" "A" "D" "D" "T" "V" "L" "E" "E" "M" "S" "L" "P" "G" 
     41  42  43  44  45  46  47  48  49  50  51  52  53  54  55  56  57  58  59  60 
    "R" "W" "K" "P" "K" "M" "I" "G" "G" "I" "G" "G" "F" "I" "K" "V" "R" "Q" "Y" "D" 
     61  62  63  64  65  66  67  68  69  70  71  72  73  74  75  76  77  78  79  80 
    "Q" "I" "L" "I" "E" "I" "C" "G" "H" "K" "A" "I" "G" "T" "V" "L" "V" "G" "P" "T" 
     81  82  83  84  85  86  87  88  89  90  91  92  93  94  95  96  97  98  99   1 
    "P" "V" "N" "I" "I" "G" "R" "N" "L" "L" "T" "Q" "I" "G" "C" "T" "L" "N" "F" "P" 
      2   3   4   5   6   7   8   9  10  11  12  13  14  15  16  17  18  19  20  21 
    "Q" "I" "T" "L" "W" "Q" "R" "P" "L" "V" "T" "I" "K" "I" "G" "G" "Q" "L" "K" "E" 
     22  23  24  25  26  27  28  29  30  31  32  33  34  35  36  37  38  39  40  41 
    "A" "L" "L" "D" "T" "G" "A" "D" "D" "T" "V" "L" "E" "E" "M" "S" "L" "P" "G" "R" 
     42  43  44  45  46  47  48  49  50  51  52  53  54  55  56  57  58  59  60  61 
    "W" "K" "P" "K" "M" "I" "G" "G" "I" "G" "G" "F" "I" "K" "V" "R" "Q" "Y" "D" "Q" 
     62  63  64  65  66  67  68  69  70  71  72  73  74  75  76  77  78  79  80  81 
    "I" "L" "I" "E" "I" "C" "G" "H" "K" "A" "I" "G" "T" "V" "L" "V" "G" "P" "T" "P" 
     82  83  84  85  86  87  88  89  90  91  92  93  94  95  96  97  98  99 
    "V" "N" "I" "I" "G" "R" "N" "L" "L" "T" "Q" "I" "G" "C" "T" "L" "N" "F" 

> Q7. How many amino acid residues are there in this pdb object

198 residues

> Q8. Name one of the two non-protein residues?

HOH

> Q9. How many protein chains are in this structure?

2

### Quick Structure viz in R

We can use the new **bio3d.view** package to more easily view structures
quickly in R: 1

``` r
library(bio3dview)
```

``` r
view.pdb(hiv)
```

![](class09_files/figure-commonmark/unnamed-chunk-11-1.png)

``` r
#select our two ASP 25 amino acids
asp <- atom.select(hiv, resno=25)

#draw them highlighted in spacefill
view.pdb(hiv,
        highlight = asp, 
        highlight.style = "spacefill", 
        backgroundColor = "pink")
```

![](class09_files/figure-commonmark/unnamed-chunk-12-1.png)

## Predict the dyanmics of ADK

``` r
adk <- read.pdb("6s36")
```

      Note: Accessing on-line PDB file
       PDB has ALT records, taking A only, rm.alt=TRUE

``` r
m <- nma(adk)
```

     Building Hessian...        Done in 0.019 seconds.
     Diagonalizing Hessian...   Done in 0.472 seconds.

``` r
plot(m)
```

![](class09_files/figure-commonmark/unnamed-chunk-13-1.png)

Also make a little molecular movie (trajectory) for viewing in Mol-star

``` r
mktrj(m, file="adk_dynamics.pdb")
```

``` r
view.nma(m)
```

![](class09_files/figure-commonmark/unnamed-chunk-15-1.png)
