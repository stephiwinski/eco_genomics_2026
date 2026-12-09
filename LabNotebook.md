---
editor_options: 
  markdown: 
    wrap: 72
---

# Intro to Ecological Genomics 2026

### Author: Stephanie Iwinski

### 9/8/26

### Introduction to Notetaking

#### notess

### 9/17/26

### Data intro

### accesing our data in a z file

#### commands I used on the VACC

`cd /gpfs1/cl/biol3990`

`pwd`

`ll`

`ls`

`cd Transcriptomics/`

`ll`

`cd Cleandata/`

`ll`

`zcat AA_F0_Rep3_2_clean.fq.gz  | head -n 8`

`zcat AA_F0_Rep3_2_clean.fq.gz  | head -n 4`

### word count `zcat AA_F0_Rep3_2_clean.fq.gz  | wc -l`

### wc: 93638040

## 9/15/2026 - Setting up lab notebook and learning markdown

- setting up transcriptomics notebook

- learn how to take notes in markdown

- push notes to github

**Working Directory:**

`/gpfs1/home/s/i/siwinski/projects/eco_genomics_2026/transcriptomics`

**Input files:**

`none`

**Output files:**

`/gpfs1/home/s/i/siwinski/projects/eco_genomics_2026/transcriptomics/transcriptomics_notebook.md`

**Programs and Dependencies:**

- `R version 4.5.1`

- `R-studio`

**Scripts:**

`none`

**Code:**

``` r
print ("Hello World") 
```

**Table:**

| Col1 | Col2 | Col3 |
|------|------|------|
|      |      |      |
|      |      |      |
|      |      |      |

**Notes/Observations:**

- oh cool graph! it makes sense! and some interpretation of your data

------------------------------------------------------------------------

## 9/15/2026 - Setting up lab notebook and learning markdown

- setting up transcriptomics notebook

- learn how to take notes in markdown

- push notes to github

**Working Directory:**

`/gpfs1/home/s/i/siwinski/projects/eco_genomics_2026/transcriptomics`

**Input files:**

`none`

**Output files:**

`/gpfs1/home/s/i/siwinski/projects/eco_genomics_2026/transcriptomics/transcriptomics_notebook.md`

**Programs and Dependencies:**

- `R version 4.5.1`

- `R-studio`

**Scripts:**

`none`

**Code:**

``` r
print ("Hello World") 
```

**Table:**

## 11/17/2026 - Group Project Notes

Copy 16S data and scripts into final_project folder (using terminal):

```{bash}
cp -r /gpfs1/cl/biol3990/PopulationGenomics/16S /gpfs1/home/s/i/siwinski/projects/eco_genomics_2026/final_project
```

Created a new script titled `PCA_zebrafish.R`

```{r}
# DATA DIMENSIONS
cat("OTU table:", nrow(otu), "taxa x", ncol(otu), "samples\n")
# OTU table: 36756 taxa x 473 samples
cat("Taxonomy:", nrow(tax), "taxa\n")
# Taxonomy: 73171 taxa
cat("Metadata:", nrow(metadata), "samples\n")
# Metadata: 477 samples
cat("Tree:", length(phy_tree$tip.label), "tips\n")
# Tree: 36756 tips
# OTU taxa found in taxonomy: 36756 of 36756 
# OTU samples found in metadata: 473 of 473 
# Number of taxa: 36756 
# Number of samples: 473 


# "1] Min. number of reads = 33"

# "2] Max. number of reads = 76697"

# "3] Total number of reads = 17882766"

# "4] Average number of reads = 37807.1162790698"

# "5] Median number of reads = 40897"

# "7] Sparsity = 0.993582558151039"

# "6] Any OTU sum to 1 or less? NO"

# "8] Number of singletons = 0"

# "9] Percent of OTUs that are singletons \n        (i.e. exactly one read detected across all samples)0"

# "10] Number of sample variables are: 11"

# > ntaxa(ps)
# [1] 36756
# > nsamples(ps)
# [1] 473
```

```{r}
# Number of samples: 435 
# Number of features: 36728 
# Minimum reads/sample: 33 
# Median reads/sample: 39395 
# Maximum reads/sample: 76697 
```

Rarification, removing the samples with low amounts of reads.

```         
> print(sample_retention)
  depth samples_retained samples_total proportion_retained percent_retained samples_lost
1  1000              432           435          0.99310345        99.310345            3
2  2500              431           435          0.99080460        99.080460            4
3  5000              429           435          0.98620690        98.620690            6
4 10000              409           435          0.94022989        94.022989           26
5 15000              385           435          0.88505747        88.505747           50
6 20000              353           435          0.81149425        81.149425           82
7 30000              284           435          0.65287356        65.287356          151
8 60000               25           435          0.05747126         5.747126          410
```

## 11/19/2026 - Group Project Notes

Worked through the script `hypoxia.r`

Worked through a lot of the R script provided by Danny. Looked at the
phyla, order, and class of bacteria sampled. Created figures of each of
these, below the order graph is visualized. Was able to do a lot of
statistical analyses including the Dunn test, the Shannon index, and
Kruskal (Faith PD) tests. Below the observed features graph is added, as
well as the graph produced from the Shannon index test. Next steps are
to look into alpha and beta diversity, and to look into these
statistical tests to have a better understanding of the results we
received.

![](final_project/myresults/order_plot.png)

![](final_project/myresults/observed_features.png){width="608"}

![](final_project/myresults/shannon_index.png){width="596"}

## 12/3/2026 - Group Project Notes

Jaccard

Bray

Unifrac

wunifrac

there is very little difference in diversity. There is a very little
change. Very resilient microbiome.

look into tank trajectories

- filtering by treatment than plot each of the tanks in each treatment.

  each treatment and then each tank looking at A - S - R

  - acclimation

  - stress

  - recovery

## 12/7/2026 - Group Project Notes

Worked with Danny to figure out how to make figures that show the
different tanks and trajectories for each treatment. Also fixed the
order of the graphs for the PCoA that is faceted by time for Jaccard.

from google: Choose Jaccard when you care about which species exist in a
community regardless of count (ex. such as checking species turnover or
whether rare taxa appear or disappear)

Jaccard reveals whether distinct taxa are gained or lost, regardless of
how abundant they are.

Decided to go forward with Jaccard for plot and presentation because we
are looking at if taxa are gained or lost. Regardless, the Bray-Curtis
and Jaccard are incredibly similar and tell a very similar story

```{r}
# Save all objects in your current workspace to a file
save.image(file = "final_proj_workspace_12_7.RData")

# Reload the saved environment in a future session
load("final_proj_workspace_12_7.RData")
```

Jaccard PCoA WITH TREATMENT CENTROIDS - FACET BY TIME

![](images/PCoA_subset_time.png){width="519"}

Interesting figure looking at the general trends in each tank in each
treatment

![](images/PCoA_treatment_tank.png)

Some interesting results from the weighted unifrac. Unifrac looks at the
phylogenetic relationship so something here is skewed. There could be
something in the control that is not in the others that has an extremely
diverse taxon. More analysis needs to be done on this - network
analysis. These results are visualized in the following images.

![](images/WUNIFRAC_treatment_and_tank.png)

![](images/WUNIFRAC_time_treatment_main.png)

## 12/8/2026 - Group Project Notes

created a combined figure visualizing the relative abundance of
different bacteria. visualizing Phylum, Class, and Order.

Phylum was only able to be visualized through 40%.

![](images/combined_plot_bar2.png)

Continual work on paper and presentation.

## 12/9/2026 - Group Project Notes

statistical results from PERMANOVA using adonis2 function

**jaccard**

```         
         Df SumOfSqs      R2      F Pr(>F)    
Week       2    5.171 0.02920 6.1643  1e-04 ***
Temp       1    1.279 0.00722 3.0495  1e-04 ***
Ox         1    1.145 0.00647 2.7303  1e-04 ***
Residual 404  169.437 0.95694                  
Total    408  177.061 1.00000 
```

**bray**

```         
         Df SumOfSqs      R2       F Pr(>F)    
Week       2    7.603 0.04784 10.3467  1e-04 ***
Temp       1    1.252 0.00788  3.4086  1e-04 ***
Ox         1    1.571 0.00988  4.2755  1e-04 ***
Residual 404  148.426 0.93405                   
Total    408  158.905 1.00000    
```

**unifrac**

```         
    Df SumOfSqs      R2      F Pr(>F)    
Week       2    4.236 0.02280 4.7785  1e-04 ***
Temp       1    1.331 0.00717 3.0039  1e-04 ***
Ox         1    1.100 0.00592 2.4813  1e-04 ***
Residual 404  179.075 0.96400                  
Total    408  185.761 1.00000       
```

**weighted unifrac**

```         
       Df SumOfSqs      R2      F Pr(>F)    
Week       2 0.001991 0.02752 5.8673  1e-04 ***
Temp       1 0.000892 0.01233 5.2551  1e-04 ***
Ox         1 0.000836 0.01156 4.9297  1e-04 ***
Residual 404 0.068545 0.94752                  
Total    408 0.072341 1.00000       
```

all results are significant, but most of them only account for 4-5% of
variation in the samples. Weighted unifrac had the highest F values for
Temperature and Oxygen. Bray-Curtis had the highest F value for week.
