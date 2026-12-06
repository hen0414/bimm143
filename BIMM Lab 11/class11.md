# Class 11: AlphaFold Analysis
Heidi Nguyen (TSS: 200024574)

## Background

We ran 3 AlphaFold2 predictions,

-HIV-PR_monomer -HIV-PR_dimer -my find-a-gene protein sequence

Here we analyze the resulting models and make some diagnostic plots that
inform on model reliability.

## 1.HIV-PR Monomer

Read the 5 AF models.

``` r
list.files(path="HIV_monomer_94b5b",
           full.names=F,
           pattern=".pdb")
```

    [1] "HIV_monomer_94b5b_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb"
    [2] "HIV_monomer_94b5b_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb"
    [3] "HIV_monomer_94b5b_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb"
    [4] "HIV_monomer_94b5b_unrelaxed_rank_004_alphafold2_ptm_model_1_seed_000.pdb"
    [5] "HIV_monomer_94b5b_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb"

``` r
pdb_files <- list.files(path="HIV_monomer_94b5b",
           full.names=T,
           pattern=".pdb")

# Print our PDB file names
basename(pdb_files)
```

    [1] "HIV_monomer_94b5b_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb"
    [2] "HIV_monomer_94b5b_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb"
    [3] "HIV_monomer_94b5b_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb"
    [4] "HIV_monomer_94b5b_unrelaxed_rank_004_alphafold2_ptm_model_1_seed_000.pdb"
    [5] "HIV_monomer_94b5b_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb"

``` r
library(bio3d)

pdbs <- pdbaln(pdb_files, fit=TRUE, exefile="msa")
```

    Reading PDB files:
    HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb
    HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb
    HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb
    HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_004_alphafold2_ptm_model_1_seed_000.pdb
    HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb
    .....

    Extracting sequences

    pdb/seq: 1   name: HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb 
    pdb/seq: 2   name: HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb 
    pdb/seq: 3   name: HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb 
    pdb/seq: 4   name: HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_004_alphafold2_ptm_model_1_seed_000.pdb 
    pdb/seq: 5   name: HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb 

``` r
pdbs
```

                                   1        .         .         .         .         50 
    [Truncated_Name:1]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:2]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:3]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:4]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:5]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
                                   ************************************************** 
                                   1        .         .         .         .         50 

                                  51        .         .         .         .        99 
    [Truncated_Name:1]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:2]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:3]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:4]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:5]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
                                   ************************************************* 
                                  51        .         .         .         .        99 

    Call:
      pdbaln(files = pdb_files, fit = TRUE, exefile = "msa")

    Class:
      pdbs, fasta

    Alignment dimensions:
      5 sequence rows; 99 position columns (99 non-gap, 0 gap) 

    + attr: xyz, resno, b, chain, id, ali, resid, sse, call

\###RMSD

Calculate the RMSD of all models to each other (i.e pairwise RSMD)

``` r
rd <- rmsd(pdbs, fit=T)
```

    Warning in rmsd(pdbs, fit = T): No indices provided, using the 99 non NA positions

``` r
range(rd)
```

    [1] 0.000 1.226

and a heatmap display

``` r
library(pheatmap)

colnames(rd) <- paste0("m",1:5)
rownames(rd) <- paste0("m",1:5)
pheatmap(rd)
```

![](class11_files/figure-commonmark/unnamed-chunk-5-1.png)

### AF scores(pLDDT)

``` r
# Read a reference PDB structure
pdb <- read.pdb("1hsg")
```

      Note: Accessing on-line PDB file

``` r
plotb3(pdbs$b[1,], typ="l", lwd=2,
       sse=trim.pdb(pdb, chain="A"))
points(pdbs$b[2,], typ="l", col="red")
points(pdbs$b[3,], typ="l", col="blue")
points(pdbs$b[4,], typ="l", col="darkgreen")
points(pdbs$b[5,], typ="l", col="orange")
```

![](class11_files/figure-commonmark/unnamed-chunk-7-1.png)

``` r
core <- core.find(pdbs)
```

     core size 98 of 99  vol = 2.164 
     core size 97 of 99  vol = 1.874 
     core size 96 of 99  vol = 1.65 
     core size 95 of 99  vol = 1.441 
     core size 94 of 99  vol = 1.154 
     core size 93 of 99  vol = 0.923 
     core size 92 of 99  vol = 0.712 
     core size 91 of 99  vol = 0.488 
     FINISHED: Min vol ( 0.5 ) reached

``` r
core.inds <- print(core, vol=0.5)
```

    # 92 positions (cumulative volume <= 0.5 Angstrom^3) 
      start end length
    1     2   3      2
    2     7  96     90

``` r
xyz <- pdbfit(pdbs, core.inds, outpath="corefit_structures")
```

\###RMSF

Calculate RMSF - how far apart each amino acid is across all 5 AlphaFold
models

``` r
# Calculate RMSF
rf <- rmsf(xyz)

# Plot RMSF
plotb3(rf, sse=trim.pdb(pdb, chain="A"),
       ylab="RMSF")
```

![](class11_files/figure-commonmark/unnamed-chunk-11-1.png)

### AF scores(PAE score plots)

First, read the JSON files:

``` r
library(jsonlite)

# List all PAE JSON files
pae_files <- list.files(path="HIV_monomer_94b5b",
                        pattern=".*model.*\\.json",
                        full.names=TRUE)

basename(pae_files)
```

    [1] "HIV_monomer_94b5b_scores_rank_001_alphafold2_ptm_model_4_seed_000.json"
    [2] "HIV_monomer_94b5b_scores_rank_002_alphafold2_ptm_model_5_seed_000.json"
    [3] "HIV_monomer_94b5b_scores_rank_003_alphafold2_ptm_model_3_seed_000.json"
    [4] "HIV_monomer_94b5b_scores_rank_004_alphafold2_ptm_model_1_seed_000.json"
    [5] "HIV_monomer_94b5b_scores_rank_005_alphafold2_ptm_model_2_seed_000.json"

Then, read the PAE values

``` r
pae1 <- read_json(pae_files[1], simplifyVector=TRUE)
pae5 <- read_json(pae_files[5], simplifyVector=TRUE)

attributes(pae1)
```

    $names
    [1] "plddt"   "max_pae" "pae"     "ptm"    

``` r
# Per-residue pLDDT scores 
#  same as B-factor of PDB..
head(pae1$plddt) 
```

    [1] 90.62 93.00 91.12 91.81 92.88 92.88

Calculate MAX PAE scores and compare them:

``` r
pae1$max_pae
```

    [1] 15.98438

``` r
pae5$max_pae
```

    [1] 19.5

Time to plot the PAE heatmaps:

First for PAE 1

``` r
plot.dmat(pae1$pae, 
          xlab="Residue Position (i)",
          ylab="Residue Position (j)",
          grid.col = "black",
          zlim=c(0,30))
```

![](class11_files/figure-commonmark/unnamed-chunk-16-1.png)

Then, for PAE 5

``` r
plot.dmat(pae5$pae,
          xlab="Residue Position (i)",
          ylab="Residue Position (j)",
          grid.col="black",
          zlim=c(0,30))
```

![](class11_files/figure-commonmark/unnamed-chunk-17-1.png)

### Residue Conservation

Read the AF MSA

``` r
aln_file <- list.files(path="HIV_monomer_94b5b",
                       pattern=".a3m$",
                        full.names = TRUE)
aln <- read.fasta(aln_file[1], to.upper = TRUE)
```

    [1] " ** Duplicated sequence id's: 101 **"

Now, we can check the number of sequences in the alignment:

``` r
dim(aln$ali)
```

    [1] 5397  132

We can score the residue conservation in the alignment with the
conserv() function.

``` r
sim <- conserv(aln)
```

Plot this conservation result:

``` r
plotb3(sim[1:99], sse=trim.pdb(pdb, chain="A"),
       ylab="Conservation Score")
```

![](class11_files/figure-commonmark/unnamed-chunk-21-1.png)

``` r
con <- consensus(aln, cutoff = 0.9)
con$seq
```

      [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [19] "-" "-" "-" "-" "-" "-" "D" "T" "G" "A" "-" "-" "-" "-" "-" "-" "-" "-"
     [37] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [55] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [73] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [91] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [109] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [127] "-" "-" "-" "-" "-" "-"

For a final visualization of these functionally important sites we can
map this conservation score to the Occupancy column of a PDB file for
viewing in molecular viewer programs such as Mol\*, PyMol, VMD, chimera
etc.

``` r
m1.pdb <- read.pdb(pdb_files[1])

occ <- vec2resno(sim[1:99], m1.pdb$atom$resno)

write.pdb(m1.pdb, o=occ, file="monomer_conserv.pdb")
```

## 2. HIV-PR Dimer

Read the 5 AF models.

``` r
list.files(path="hiv_dimer_23119_0",
           full.names=F,
           pattern=".pdb")
```

    [1] "hiv_dimer_23119_0_unrelaxed_rank_001_alphafold2_multimer_v3_model_4_seed_000.pdb"
    [2] "hiv_dimer_23119_0_unrelaxed_rank_002_alphafold2_multimer_v3_model_1_seed_000.pdb"
    [3] "hiv_dimer_23119_0_unrelaxed_rank_003_alphafold2_multimer_v3_model_5_seed_000.pdb"
    [4] "hiv_dimer_23119_0_unrelaxed_rank_004_alphafold2_multimer_v3_model_2_seed_000.pdb"
    [5] "hiv_dimer_23119_0_unrelaxed_rank_005_alphafold2_multimer_v3_model_3_seed_000.pdb"

``` r
dimer_pdb_files <- list.files(
  path="hiv_dimer_23119_0",
  full.names=T,
  pattern=".pdb")

basename(dimer_pdb_files)
```

    [1] "hiv_dimer_23119_0_unrelaxed_rank_001_alphafold2_multimer_v3_model_4_seed_000.pdb"
    [2] "hiv_dimer_23119_0_unrelaxed_rank_002_alphafold2_multimer_v3_model_1_seed_000.pdb"
    [3] "hiv_dimer_23119_0_unrelaxed_rank_003_alphafold2_multimer_v3_model_5_seed_000.pdb"
    [4] "hiv_dimer_23119_0_unrelaxed_rank_004_alphafold2_multimer_v3_model_2_seed_000.pdb"
    [5] "hiv_dimer_23119_0_unrelaxed_rank_005_alphafold2_multimer_v3_model_3_seed_000.pdb"

``` r
library(bio3d)
dimer_pdbs <- pdbaln(dimer_pdb_files,
                     fit=TRUE, exefile="msa")
```

    Reading PDB files:
    hiv_dimer_23119_0/hiv_dimer_23119_0_unrelaxed_rank_001_alphafold2_multimer_v3_model_4_seed_000.pdb
    hiv_dimer_23119_0/hiv_dimer_23119_0_unrelaxed_rank_002_alphafold2_multimer_v3_model_1_seed_000.pdb
    hiv_dimer_23119_0/hiv_dimer_23119_0_unrelaxed_rank_003_alphafold2_multimer_v3_model_5_seed_000.pdb
    hiv_dimer_23119_0/hiv_dimer_23119_0_unrelaxed_rank_004_alphafold2_multimer_v3_model_2_seed_000.pdb
    hiv_dimer_23119_0/hiv_dimer_23119_0_unrelaxed_rank_005_alphafold2_multimer_v3_model_3_seed_000.pdb
    .....

    Extracting sequences

    pdb/seq: 1   name: hiv_dimer_23119_0/hiv_dimer_23119_0_unrelaxed_rank_001_alphafold2_multimer_v3_model_4_seed_000.pdb 
    pdb/seq: 2   name: hiv_dimer_23119_0/hiv_dimer_23119_0_unrelaxed_rank_002_alphafold2_multimer_v3_model_1_seed_000.pdb 
    pdb/seq: 3   name: hiv_dimer_23119_0/hiv_dimer_23119_0_unrelaxed_rank_003_alphafold2_multimer_v3_model_5_seed_000.pdb 
    pdb/seq: 4   name: hiv_dimer_23119_0/hiv_dimer_23119_0_unrelaxed_rank_004_alphafold2_multimer_v3_model_2_seed_000.pdb 
    pdb/seq: 5   name: hiv_dimer_23119_0/hiv_dimer_23119_0_unrelaxed_rank_005_alphafold2_multimer_v3_model_3_seed_000.pdb 

``` r
dimer_pdbs
```

                                   1        .         .         .         .         50 
    [Truncated_Name:1]hiv_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:2]hiv_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:3]hiv_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:4]hiv_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:5]hiv_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
                                   ************************************************** 
                                   1        .         .         .         .         50 

                                  51        .         .         .         .         100 
    [Truncated_Name:1]hiv_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:2]hiv_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:3]hiv_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:4]hiv_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:5]hiv_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
                                   ************************************************** 
                                  51        .         .         .         .         100 

                                 101        .         .         .         .         150 
    [Truncated_Name:1]hiv_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:2]hiv_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:3]hiv_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:4]hiv_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:5]hiv_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
                                   ************************************************** 
                                 101        .         .         .         .         150 

                                 151        .         .         .         .       198 
    [Truncated_Name:1]hiv_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:2]hiv_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:3]hiv_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:4]hiv_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:5]hiv_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
                                   ************************************************ 
                                 151        .         .         .         .       198 

    Call:
      pdbaln(files = dimer_pdb_files, fit = TRUE, exefile = "msa")

    Class:
      pdbs, fasta

    Alignment dimensions:
      5 sequence rows; 198 position columns (198 non-gap, 0 gap) 

    + attr: xyz, resno, b, chain, id, ali, resid, sse, call

\###RMSD

Calculate the RMSD of all models

``` r
dimer_rd <- rmsd(dimer_pdbs, fit=TRUE)
```

    Warning in rmsd(dimer_pdbs, fit = TRUE): No indices provided, using the 198 non NA positions

``` r
range(dimer_rd)
```

    [1]  0.000 13.941

Heat Map Display:

``` r
library(pheatmap)

colnames(dimer_rd) <- paste0("m",1:5)
rownames(dimer_rd) <- paste0("m",1:5)

pheatmap(dimer_rd)
```

![](class11_files/figure-commonmark/unnamed-chunk-28-1.png)

### AF scores (pLDDT)

Read the reference PDB structure:

``` r
dimer_ref <- read.pdb("1hsg")
```

      Note: Accessing on-line PDB file

    Warning in get.pdb(file, path = tempdir(), verbose = FALSE):
    /var/folders/sb/wf6n0qps27q0kbg3fnj9p3940000gn/T//Rtmp0kYWDp/1hsg.pdb exists.
    Skipping download

``` r
plotb3(dimer_pdbs$b[1,], typ="l", lwd=2,
       sse=dimer_ref)

points(dimer_pdbs$b[2,], typ="l", col="red")
points(dimer_pdbs$b[3,], typ="l", col="blue")
points(dimer_pdbs$b[4,], typ="l", col="darkgreen")
points(dimer_pdbs$b[5,], typ="l", col="orange")

abline(v=100, col="gray")
```

![](class11_files/figure-commonmark/unnamed-chunk-30-1.png)

``` r
dimer_core <- core.find(dimer_pdbs)
```

     core size 197 of 198  vol = 7003.123 
     core size 196 of 198  vol = 6823.417 
     core size 195 of 198  vol = 6434.772 
     core size 194 of 198  vol = 5609.86 
     core size 193 of 198  vol = 4468.736 
     core size 192 of 198  vol = 3859.382 
     core size 191 of 198  vol = 3572.9 
     core size 190 of 198  vol = 3395.516 
     core size 189 of 198  vol = 3238.865 
     core size 188 of 198  vol = 3138.199 
     core size 187 of 198  vol = 3056.872 
     core size 186 of 198  vol = 2979.944 
     core size 185 of 198  vol = 2919.491 
     core size 184 of 198  vol = 2858.546 
     core size 183 of 198  vol = 2811.88 
     core size 182 of 198  vol = 2733.964 
     core size 181 of 198  vol = 2691.102 
     core size 180 of 198  vol = 2575.146 
     core size 179 of 198  vol = 2425.488 
     core size 178 of 198  vol = 2357.047 
     core size 177 of 198  vol = 2287.687 
     core size 176 of 198  vol = 2223.445 
     core size 175 of 198  vol = 2112.547 
     core size 174 of 198  vol = 2043.307 
     core size 173 of 198  vol = 1967.727 
     core size 172 of 198  vol = 1904.361 
     core size 171 of 198  vol = 1857.516 
     core size 170 of 198  vol = 1795.633 
     core size 169 of 198  vol = 1752.864 
     core size 168 of 198  vol = 1695.134 
     core size 167 of 198  vol = 1638.105 
     core size 166 of 198  vol = 1585.177 
     core size 165 of 198  vol = 1525.052 
     core size 164 of 198  vol = 1472.901 
     core size 163 of 198  vol = 1427.079 
     core size 162 of 198  vol = 1375.361 
     core size 161 of 198  vol = 1331.103 
     core size 160 of 198  vol = 1255.344 
     core size 159 of 198  vol = 1185.955 
     core size 158 of 198  vol = 1144.178 
     core size 157 of 198  vol = 1081.626 
     core size 156 of 198  vol = 1020.289 
     core size 155 of 198  vol = 957.035 
     core size 154 of 198  vol = 916.021 
     core size 153 of 198  vol = 873.66 
     core size 152 of 198  vol = 831.73 
     core size 151 of 198  vol = 796.853 
     core size 150 of 198  vol = 764.104 
     core size 149 of 198  vol = 726.551 
     core size 148 of 198  vol = 680.27 
     core size 147 of 198  vol = 654.253 
     core size 146 of 198  vol = 627.019 
     core size 145 of 198  vol = 602.859 
     core size 144 of 198  vol = 564.578 
     core size 143 of 198  vol = 541.21 
     core size 142 of 198  vol = 519.127 
     core size 141 of 198  vol = 490.326 
     core size 140 of 198  vol = 465.12 
     core size 139 of 198  vol = 442.239 
     core size 138 of 198  vol = 419.573 
     core size 137 of 198  vol = 398.567 
     core size 136 of 198  vol = 375.004 
     core size 135 of 198  vol = 351.798 
     core size 134 of 198  vol = 326.702 
     core size 133 of 198  vol = 306.127 
     core size 132 of 198  vol = 286.209 
     core size 131 of 198  vol = 267.275 
     core size 130 of 198  vol = 254.701 
     core size 129 of 198  vol = 237.718 
     core size 128 of 198  vol = 218.18 
     core size 127 of 198  vol = 205.647 
     core size 126 of 198  vol = 195.77 
     core size 125 of 198  vol = 181.085 
     core size 124 of 198  vol = 169.98 
     core size 123 of 198  vol = 155.605 
     core size 122 of 198  vol = 145.162 
     core size 121 of 198  vol = 132.888 
     core size 120 of 198  vol = 122.264 
     core size 119 of 198  vol = 115.375 
     core size 118 of 198  vol = 107.453 
     core size 117 of 198  vol = 99.418 
     core size 116 of 198  vol = 92.491 
     core size 115 of 198  vol = 85.273 
     core size 114 of 198  vol = 77.997 
     core size 113 of 198  vol = 72.465 
     core size 112 of 198  vol = 66.071 
     core size 111 of 198  vol = 60.85 
     core size 110 of 198  vol = 54.587 
     core size 109 of 198  vol = 49.543 
     core size 108 of 198  vol = 45.915 
     core size 107 of 198  vol = 44.832 
     core size 106 of 198  vol = 42.176 
     core size 105 of 198  vol = 40.851 
     core size 104 of 198  vol = 35.254 
     core size 103 of 198  vol = 31.991 
     core size 102 of 198  vol = 25.941 
     core size 101 of 198  vol = 21.93 
     core size 100 of 198  vol = 19.006 
     core size 99 of 198  vol = 16.41 
     core size 98 of 198  vol = 13.961 
     core size 97 of 198  vol = 11.865 
     core size 96 of 198  vol = 9.23 
     core size 95 of 198  vol = 7.466 
     core size 94 of 198  vol = 5.696 
     core size 93 of 198  vol = 4.502 
     core size 92 of 198  vol = 3.604 
     core size 91 of 198  vol = 2.846 
     core size 90 of 198  vol = 2.2 
     core size 89 of 198  vol = 1.652 
     core size 88 of 198  vol = 1.266 
     core size 87 of 198  vol = 1.024 
     core size 86 of 198  vol = 0.831 
     core size 85 of 198  vol = 0.627 
     core size 84 of 198  vol = 0.511 
     core size 83 of 198  vol = 0.45 
     FINISHED: Min vol ( 0.5 ) reached

``` r
dimer_core.inds <- print(dimer_core, vol=0.5)
```

    # 84 positions (cumulative volume <= 0.5 Angstrom^3) 
      start end length
    1     9  48     40
    2    52  95     44

``` r
dimer_xyz <- pdbfit(dimer_pdbs,
                    dimer_core.inds,
                    outpath="corefit_dimer")
```

\###RMSF

Calculate RMSF:

``` r
dimer_rf <- rmsf(dimer_xyz)
```

Plot RMSF:

``` r
plotb3(dimer_rf, sse=dimer_ref,
       ylab="RMSF")

abline(v=100, col="gray", ylab="RMSF")
```

![](class11_files/figure-commonmark/unnamed-chunk-35-1.png)

### AF scores (PAE score plots)

First, read JSON Files

``` r
library(jsonlite)
```

``` r
dimer_pae_files <- list.files(
  path="hiv_dimer_23119_0",
  pattern=".*model.*\\.json$",
  full.names=TRUE
)

basename(dimer_pae_files)
```

    [1] "hiv_dimer_23119_0_scores_rank_001_alphafold2_multimer_v3_model_4_seed_000.json"
    [2] "hiv_dimer_23119_0_scores_rank_002_alphafold2_multimer_v3_model_1_seed_000.json"
    [3] "hiv_dimer_23119_0_scores_rank_003_alphafold2_multimer_v3_model_5_seed_000.json"
    [4] "hiv_dimer_23119_0_scores_rank_004_alphafold2_multimer_v3_model_2_seed_000.json"
    [5] "hiv_dimer_23119_0_scores_rank_005_alphafold2_multimer_v3_model_3_seed_000.json"

``` r
dimer_pae1 <- read_json(dimer_pae_files[1], simplifyVector=TRUE)
dimer_pae5 <- read_json(dimer_pae_files[5], simplifyVector=TRUE)

attributes(dimer_pae1)
```

    $names
    [1] "plddt"   "max_pae" "pae"     "ptm"     "iptm"    "ipsae"   "pdockq" 
    [8] "pdockq2"

``` r
head(dimer_pae1$plddt)
```

    [1] 91.38 93.75 94.25 93.44 95.62 90.06

``` r
dimer_pae1$max_pae
```

    [1] 12.47656

``` r
dimer_pae5$max_pae
```

    [1] 30.125

Now Plot the models:

PAE1

``` r
plot.dmat(dimer_pae1$pae,
          xlab="Residue Position (i)",
          ylab="Residue Position (j)",
          grid.col="black",
          zlim=c(0,30))
```

![](class11_files/figure-commonmark/unnamed-chunk-40-1.png)

PAE 5

``` r
plot.dmat(dimer_pae5$pae,
          xlab="Residue Position (i)",
          ylab="Residue Position (j)",
          grid.col="black",
          zlim=c(0,30))
```

![](class11_files/figure-commonmark/unnamed-chunk-41-1.png)

### Residue Conservation

``` r
dimer_aln_file <- list.files(
  path="hiv_dimer_23119_0",
  pattern=".a3m$",
  full.names=TRUE
)

dimer_aln_file
```

    [1] "hiv_dimer_23119_0/hiv_dimer_23119_0.a3m"

``` r
dimer_aln <- read.fasta(dimer_aln_file[1],
                       to.upper=TRUE)
```

    [1] " ** Duplicated sequence id's: 101 **"
    [2] " ** Duplicated sequence id's: 101 **"

``` r
dim(dimer_aln$ali)
```

    [1] 5397  132

``` r
dimer_sim <- conserv(dimer_aln)
```

``` r
plotb3(dimer_sim[1:99],
       sse=trim.pdb(dimer_ref, chain="A"),
       ylab="Conservation Score")
```

![](class11_files/figure-commonmark/unnamed-chunk-46-1.png)

``` r
dimer_con <- consensus(dimer_aln, cutoff=0.9)

dimer_con$seq
```

      [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [19] "-" "-" "-" "-" "-" "-" "D" "T" "G" "A" "-" "-" "-" "-" "-" "-" "-" "-"
     [37] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [55] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [73] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [91] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [109] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [127] "-" "-" "-" "-" "-" "-"

``` r
dimer_m1.pdb <- read.pdb(dimer_pdb_files[1])

dimer_occ <- vec2resno(
  c(dimer_sim[1:99], dimer_sim[1:99]),
  dimer_m1.pdb$atom$resno
)

write.pdb(dimer_m1.pdb,
          o=dimer_occ,
          file="dimer_conserv.pdb")
```

## 3. My Find-A-Gene Sequence

Read the 5 AF models.

``` r
list.files(path="findagene_a7d40",
           full.names=F,
           pattern=".pdb")
```

    [1] "findagene_a7d40_unrelaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb"
    [2] "findagene_a7d40_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb"
    [3] "findagene_a7d40_unrelaxed_rank_003_alphafold2_ptm_model_2_seed_000.pdb"
    [4] "findagene_a7d40_unrelaxed_rank_004_alphafold2_ptm_model_4_seed_000.pdb"
    [5] "findagene_a7d40_unrelaxed_rank_005_alphafold2_ptm_model_1_seed_000.pdb"

``` r
gene_pdb_files <- list.files(
  path="findagene_a7d40",
  full.names=T,
  pattern=".pdb")

basename(gene_pdb_files)
```

    [1] "findagene_a7d40_unrelaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb"
    [2] "findagene_a7d40_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb"
    [3] "findagene_a7d40_unrelaxed_rank_003_alphafold2_ptm_model_2_seed_000.pdb"
    [4] "findagene_a7d40_unrelaxed_rank_004_alphafold2_ptm_model_4_seed_000.pdb"
    [5] "findagene_a7d40_unrelaxed_rank_005_alphafold2_ptm_model_1_seed_000.pdb"

``` r
library(bio3d)

gene_pdbs <- pdbaln(gene_pdb_files,
                    fit=TRUE, exefile="msa")
```

    Reading PDB files:
    findagene_a7d40/findagene_a7d40_unrelaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb
    findagene_a7d40/findagene_a7d40_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb
    findagene_a7d40/findagene_a7d40_unrelaxed_rank_003_alphafold2_ptm_model_2_seed_000.pdb
    findagene_a7d40/findagene_a7d40_unrelaxed_rank_004_alphafold2_ptm_model_4_seed_000.pdb
    findagene_a7d40/findagene_a7d40_unrelaxed_rank_005_alphafold2_ptm_model_1_seed_000.pdb
    .....

    Extracting sequences

    pdb/seq: 1   name: findagene_a7d40/findagene_a7d40_unrelaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb 
    pdb/seq: 2   name: findagene_a7d40/findagene_a7d40_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb 
    pdb/seq: 3   name: findagene_a7d40/findagene_a7d40_unrelaxed_rank_003_alphafold2_ptm_model_2_seed_000.pdb 
    pdb/seq: 4   name: findagene_a7d40/findagene_a7d40_unrelaxed_rank_004_alphafold2_ptm_model_4_seed_000.pdb 
    pdb/seq: 5   name: findagene_a7d40/findagene_a7d40_unrelaxed_rank_005_alphafold2_ptm_model_1_seed_000.pdb 

``` r
gene_pdbs
```

                                   1        .         .         .         .         50 
    [Truncated_Name:1]findagene_   MGRHKFYLDKLSRFFQIRNLLLRQALAECLGTLILVMFGCGSVAQLVLSD
    [Truncated_Name:2]findagene_   MGRHKFYLDKLSRFFQIRNLLLRQALAECLGTLILVMFGCGSVAQLVLSD
    [Truncated_Name:3]findagene_   MGRHKFYLDKLSRFFQIRNLLLRQALAECLGTLILVMFGCGSVAQLVLSD
    [Truncated_Name:4]findagene_   MGRHKFYLDKLSRFFQIRNLLLRQALAECLGTLILVMFGCGSVAQLVLSD
    [Truncated_Name:5]findagene_   MGRHKFYLDKLSRFFQIRNLLLRQALAECLGTLILVMFGCGSVAQLVLSD
                                   ************************************************** 
                                   1        .         .         .         .         50 

                                  51        .         .         .         .         100 
    [Truncated_Name:1]findagene_   GSHGMFLTVNFAFGFAATLGILVCGQVSGGHLNPAVTFALCLLGRDRWRK
    [Truncated_Name:2]findagene_   GSHGMFLTVNFAFGFAATLGILVCGQVSGGHLNPAVTFALCLLGRDRWRK
    [Truncated_Name:3]findagene_   GSHGMFLTVNFAFGFAATLGILVCGQVSGGHLNPAVTFALCLLGRDRWRK
    [Truncated_Name:4]findagene_   GSHGMFLTVNFAFGFAATLGILVCGQVSGGHLNPAVTFALCLLGRDRWRK
    [Truncated_Name:5]findagene_   GSHGMFLTVNFAFGFAATLGILVCGQVSGGHLNPAVTFALCLLGRDRWRK
                                   ************************************************** 
                                  51        .         .         .         .         100 

                                 101        .         .         .         .         150 
    [Truncated_Name:1]findagene_   FPMYFLFQTIGGFFGAAIIFGMYYDALCDRPGSFDVNGPNGTAGIFATYP
    [Truncated_Name:2]findagene_   FPMYFLFQTIGGFFGAAIIFGMYYDALCDRPGSFDVNGPNGTAGIFATYP
    [Truncated_Name:3]findagene_   FPMYFLFQTIGGFFGAAIIFGMYYDALCDRPGSFDVNGPNGTAGIFATYP
    [Truncated_Name:4]findagene_   FPMYFLFQTIGGFFGAAIIFGMYYDALCDRPGSFDVNGPNGTAGIFATYP
    [Truncated_Name:5]findagene_   FPMYFLFQTIGGFFGAAIIFGMYYDALCDRPGSFDVNGPNGTAGIFATYP
                                   ************************************************** 
                                 101        .         .         .         .         150 

                                 151        .         .         .         .         200 
    [Truncated_Name:1]findagene_   GNHLTIVNGFFDQIIGTAALIVCVLAIVDPYNNPIPQGLEAFTVGFVVLV
    [Truncated_Name:2]findagene_   GNHLTIVNGFFDQIIGTAALIVCVLAIVDPYNNPIPQGLEAFTVGFVVLV
    [Truncated_Name:3]findagene_   GNHLTIVNGFFDQIIGTAALIVCVLAIVDPYNNPIPQGLEAFTVGFVVLV
    [Truncated_Name:4]findagene_   GNHLTIVNGFFDQIIGTAALIVCVLAIVDPYNNPIPQGLEAFTVGFVVLV
    [Truncated_Name:5]findagene_   GNHLTIVNGFFDQIIGTAALIVCVLAIVDPYNNPIPQGLEAFTVGFVVLV
                                   ************************************************** 
                                 151        .         .         .         .         200 

                                 201        .         .         .         .         250 
    [Truncated_Name:1]findagene_   IGLSMGFNSGYAVNPARDLGPRLFTAIAGWGGEVFTVRNGWFLVPVCAPF
    [Truncated_Name:2]findagene_   IGLSMGFNSGYAVNPARDLGPRLFTAIAGWGGEVFTVRNGWFLVPVCAPF
    [Truncated_Name:3]findagene_   IGLSMGFNSGYAVNPARDLGPRLFTAIAGWGGEVFTVRNGWFLVPVCAPF
    [Truncated_Name:4]findagene_   IGLSMGFNSGYAVNPARDLGPRLFTAIAGWGGEVFTVRNGWFLVPVCAPF
    [Truncated_Name:5]findagene_   IGLSMGFNSGYAVNPARDLGPRLFTAIAGWGGEVFTVRNGWFLVPVCAPF
                                   ************************************************** 
                                 201        .         .         .         .         250 

                                 251        .         .         .         .  293 
    [Truncated_Name:1]findagene_   LGTIVGVVIYQLMVGFHVEGEARDFKSKLEESVALTDVPKNEK
    [Truncated_Name:2]findagene_   LGTIVGVVIYQLMVGFHVEGEARDFKSKLEESVALTDVPKNEK
    [Truncated_Name:3]findagene_   LGTIVGVVIYQLMVGFHVEGEARDFKSKLEESVALTDVPKNEK
    [Truncated_Name:4]findagene_   LGTIVGVVIYQLMVGFHVEGEARDFKSKLEESVALTDVPKNEK
    [Truncated_Name:5]findagene_   LGTIVGVVIYQLMVGFHVEGEARDFKSKLEESVALTDVPKNEK
                                   ******************************************* 
                                 251        .         .         .         .  293 

    Call:
      pdbaln(files = gene_pdb_files, fit = TRUE, exefile = "msa")

    Class:
      pdbs, fasta

    Alignment dimensions:
      5 sequence rows; 293 position columns (293 non-gap, 0 gap) 

    + attr: xyz, resno, b, chain, id, ali, resid, sse, call

\###RMSD

``` r
gene_rd <- rmsd(gene_pdbs, fit=TRUE)
```

    Warning in rmsd(gene_pdbs, fit = TRUE): No indices provided, using the 293 non NA positions

``` r
range(gene_rd)
```

    [1] 0.000 0.659

``` r
library(pheatmap)

colnames(gene_rd) <- paste0("m",1:5)
rownames(gene_rd) <- paste0("m",1:5)

pheatmap(gene_rd)
```

![](class11_files/figure-commonmark/unnamed-chunk-53-1.png)

### AF scores (pLDDT)

``` r
plotb3(gene_pdbs$b[1,], typ="l", lwd=2)

points(gene_pdbs$b[2,], typ="l", col="red")
points(gene_pdbs$b[3,], typ="l", col="blue")
points(gene_pdbs$b[4,], typ="l", col="darkgreen")
points(gene_pdbs$b[5,], typ="l", col="orange")
```

![](class11_files/figure-commonmark/unnamed-chunk-54-1.png)

``` r
gene_core <- core.find(gene_pdbs)
```

     core size 292 of 293  vol = 8.05 
     core size 291 of 293  vol = 6.74 
     core size 290 of 293  vol = 6.129 
     core size 289 of 293  vol = 5.454 
     core size 288 of 293  vol = 4.935 
     core size 287 of 293  vol = 4.694 
     core size 286 of 293  vol = 4.4 
     core size 285 of 293  vol = 4.117 
     core size 284 of 293  vol = 3.825 
     core size 283 of 293  vol = 3.552 
     core size 282 of 293  vol = 3.342 
     core size 281 of 293  vol = 3.105 
     core size 280 of 293  vol = 2.87 
     core size 279 of 293  vol = 2.679 
     core size 278 of 293  vol = 2.514 
     core size 277 of 293  vol = 2.348 
     core size 276 of 293  vol = 2.169 
     core size 275 of 293  vol = 2.006 
     core size 274 of 293  vol = 1.871 
     core size 273 of 293  vol = 1.745 
     core size 272 of 293  vol = 1.611 
     core size 271 of 293  vol = 1.483 
     core size 270 of 293  vol = 1.388 
     core size 269 of 293  vol = 1.287 
     core size 268 of 293  vol = 1.191 
     core size 267 of 293  vol = 1.096 
     core size 266 of 293  vol = 1.01 
     core size 265 of 293  vol = 0.931 
     core size 264 of 293  vol = 0.848 
     core size 263 of 293  vol = 0.776 
     core size 262 of 293  vol = 0.712 
     core size 261 of 293  vol = 0.651 
     core size 260 of 293  vol = 0.598 
     core size 259 of 293  vol = 0.553 
     core size 258 of 293  vol = 0.509 
     core size 257 of 293  vol = 0.471 
     FINISHED: Min vol ( 0.5 ) reached

``` r
gene_core.inds <- print(gene_core, vol=0.5)
```

    # 258 positions (cumulative volume <= 0.5 Angstrom^3) 
      start end length
    1    15 180    166
    2   182 273     92

``` r
gene_xyz <- pdbfit(gene_pdbs,
                   gene_core.inds,
                   outpath="corefit_findagene")
```

\###RMSF

``` r
gene_rf <- rmsf(gene_xyz)
```

``` r
plotb3(gene_rf, ylab="RMSF")
```

![](class11_files/figure-commonmark/unnamed-chunk-59-1.png)

### AF scores (PAE score plots)

``` r
library(jsonlite)

gene_pae_files <- list.files(
  path="findagene_a7d40",
  pattern=".*model.*\\.json$",
  full.names=TRUE
)

basename(gene_pae_files)
```

    [1] "findagene_a7d40_scores_rank_001_alphafold2_ptm_model_3_seed_000.json"
    [2] "findagene_a7d40_scores_rank_002_alphafold2_ptm_model_5_seed_000.json"
    [3] "findagene_a7d40_scores_rank_003_alphafold2_ptm_model_2_seed_000.json"
    [4] "findagene_a7d40_scores_rank_004_alphafold2_ptm_model_4_seed_000.json"
    [5] "findagene_a7d40_scores_rank_005_alphafold2_ptm_model_1_seed_000.json"

``` r
gene_pae1 <- read_json(gene_pae_files[1],
                       simplifyVector=TRUE)

gene_pae5 <- read_json(gene_pae_files[5],
                       simplifyVector=TRUE)

attributes(gene_pae1)
```

    $names
    [1] "plddt"   "max_pae" "pae"     "ptm"    

``` r
head(gene_pae1$plddt)
```

    [1] 64.94 86.00 91.12 93.06 92.81 93.00

``` r
gene_pae1$max_pae
```

    [1] 30.92188

``` r
gene_pae5$max_pae
```

    [1] 30.53125

PAE1 plot

``` r
plot.dmat(gene_pae1$pae,
          xlab="Residue Position (i)",
          ylab="Residue Position (j)",
          grid.col="black",
          zlim=c(0,30))
```

![](class11_files/figure-commonmark/unnamed-chunk-63-1.png)

PAE2 Plot

``` r
plot.dmat(gene_pae5$pae,
          xlab="Residue Position (i)",
          ylab="Residue Position (j)",
          grid.col="black",
          zlim=c(0,30))
```

![](class11_files/figure-commonmark/unnamed-chunk-64-1.png)

### Residue Conservation

``` r
gene_aln_file <- list.files(
  path="findagene_a7d40",
  pattern="\\.a3m$",
  full.names=TRUE
)

gene_aln_file
```

    [1] "findagene_a7d40/findagene_a7d40.a3m"

``` r
gene_aln <- read.fasta(gene_aln_file[1],
                       to.upper=TRUE)
```

    [1] " ** Duplicated sequence id's: 101 **"

``` r
dim(gene_aln$ali)
```

    [1] 12657   429

``` r
gene_sim <- conserv(gene_aln)
```

``` r
plotb3(gene_sim,
       ylab="Conservation Score")
```

![](class11_files/figure-commonmark/unnamed-chunk-69-1.png)

``` r
#with lower cut off,amino acids shown 
gene_con <- consensus(gene_aln, cutoff=0.7)
gene_con$seq
```

      [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [19] "-" "-" "-" "-" "-" "-" "-" "-" "-" "E" "-" "-" "-" "-" "-" "-" "-" "-"
     [37] "-" "-" "G" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [55] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [73] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [91] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [109] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [127] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [145] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [163] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [181] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [199] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [217] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [235] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [253] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [271] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [289] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [307] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [325] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [343] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [361] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [379] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [397] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [415] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"

``` r
# Had to ask AI for assistance here
#Select conservation scores that correspond to actual amino acids 
# in my Find-A-Gene protein, excluding gap positions in the MSA.
# Unlike the HIV-PR dimer, my protein has only one chain,
# so the conservation scores do not need to be repeated.


gene_scores <- gene_sim[
  which(!(gene_aln$ali[1,] %in% c("-", ".")))
]
```

``` r
gene_m1.pdb <- read.pdb(gene_pdb_files[1])
gene_occ <- vec2resno(gene_scores, gene_m1.pdb$atom$resno)
write.pdb(gene_m1.pdb, o=gene_occ, file="findagene_conserv.pdb")
```
