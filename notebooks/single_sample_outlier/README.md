Created R .qmd notebook to investigate calling splicing outliers in the splicing compendium.  
single\_sample\_outlier.qmd

Used Treehouse druggable genes list (treehouseDruggableGenes\_2019-06-12.txt) to create shortlist of genes to investigate. Has 115 genes that are used to curate an automated leads file when running outlier analysis on pediatric cancer RNA-Seq data.  100 of the 115 genes were found in the splice compendium.  Missing genes included several HSP90 genes and CDK9.  Likely using an alias in the splice compendium.    
Missing gene list:  
MISSING gene (no rows in matrix): HSP90AB5P  
MISSING gene (no rows in matrix): HSP90AA4P  
MISSING gene (no rows in matrix): HSP90B2P  
MISSING gene (no rows in matrix): HSP90AB6P  
MISSING gene (no rows in matrix): HSP90AA5P  
MISSING gene (no rows in matrix): HSP90B3P  
MISSING gene (no rows in matrix): HSP90AA6P  
MISSING gene (no rows in matrix): HSP90AA2  
MISSING gene (no rows in matrix): HSP90AB2P  
MISSING gene (no rows in matrix): CDK9  
MISSING gene (no rows in matrix): HSP90N  
MISSING gene (no rows in matrix): HSP90AB3P  
MISSING gene (no rows in matrix): HSP90AA2P  
MISSING gene (no rows in matrix): HSP90AB4P  
MISSING gene (no rows in matrix): HSP90AA3P

There are a total of 7,133 events across the 100 genes (\~72 events per gene).  
Event stats:  
**Annotated:**  
annotated 2799  
unannotated 4334

**Splice Event:**  
AFE 2970  
ALE  635  
FIVE  705  
MSE  865  
MXE    9  
SE 1242  
THREE  707

**Gene Frequency:**  
    AKT1  324  
     AKT2  503  
     AKT3   79  
      ALK   85  
     ARAF    4  
    AURKA   41  
    AURKB    9  
    AURKC    4  
     BCL2    9  
     BCL6   25  
     BRAF  224  
      BTK   55  
    CCND1    3  
    CCND2   17  
    CCND3   94  
    CCNE1   17  
     CDK2    7  
     CDK4   22  
     CDK6    1  
    CSF1R    6  
   DEPTOR    3  
     EGFR   14  
    ERBB2   20  
    ERBB3   88  
     ETV1  127  
    FGFR1  194  
    FGFR2  126  
    FGFR3   31  
    FGFR4  110  
     FLT1   34  
     FLT3   62  
     FLT4   16  
    GATA2   35  
     GLI1   27  
    HDAC4   85  
    HDAC7   88  
    HMOX1    3  
     HRAS   16  
 HSP90AA1   18  
 HSP90AB1    4  
  HSP90B1   36  
     IGF1    9  
    IGF1R   92  
     IGF2   61  
      IL6    4  
     IL6R   51  
     JAK1  278  
     JAK2  140  
     JAK3   28  
      KDR    3  
      KIT   65  
     KRAS   85  
   MAP2K1   33  
   MAP2K2  102  
   MAP2K4   92  
     MDM2  231  
      MET  127  
    MLST8   18  
    MS4A1   11  
     MTOR   25  
   NOTCH3    5  
     NRAS    1  
    NTRK1  271  
    NTRK2  237  
    NTRK3   60  
    PARP1   63  
    PARP2    7  
    PDCD1   35  
   PDGFRA   11  
   PDGFRB   10  
  PIK3C2A   34  
  PIK3C2B    5  
  PIK3C2G   62  
   PIK3C3   93  
   PIK3CA  116  
   PIK3CB   16  
   PIK3CD  423  
   PIK3CG   51  
   PIK3R1  212  
   PIK3R2    6  
   PIK3R3   50  
   PIK3R4   27  
   PIK3R5   66  
   PIK3R6    4  
    PTCH1  119  
     RAF1  144  
     ROS1   58  
    RPTOR  145  
      SMO    8  
    STAT1  153  
    STAT2   86  
    STAT3   76  
   STAT5A   56  
   STAT5B   37  
      TEK    6  
     TSC1  124  
     TSC2   72  
    VEGFA   45  
    VEGFC   12  
     WEE1    6

Top 5 genes by frequency of events:  
AKT2  503  
PIK3CD  423  
AKT1  324  
JAK1  278  
NTRK1  271

B-ALL cohort of 261 samples. If we want to analyze one of these samples against the cohort, that sample is removed.

Uses a minimum of 20 samples with splice event (Shiba requires 10 reads, otherwise outputs an NA value).

Looks at both up and down outliers.  Down outliers occur more often than up outliers.  This is because most of the splice events occur at PSI of 1.0 in most samples.  Often we see events with zero IQR.  This is because the first quartile and third quartile have the same PSI value (usually 1 or 0).  This means that any value greater than 0 or less than 1 will be tagged as an up or down outlier.

### Examples:

#### SRR1790984

\~20% of the events in the PSI table are not found in any of the samples in the cohort  
\~20% of the events have \<20 samples in the background cohort  
4,330 remaining events  
775 events not found in the analysis sample (\~10%)

Found 200 outlier events.  68 above (1.9%) and 132 below (3.7%).  94.4% of events are not outliers.

Top5 genes with most events:  
RPTOR  
AKT2  
OIK3CD  
JAK2  
JAK1

#### Introducing IQR requirement:

Minimum IQR requirement of 0.1 reduces the number of outliers to 2 (1% of original 200 outliers).  Requirement of 0.01 allows for 16 above (1.0%) and 14 below (0.9%) (15% of the original 200).

Changes top 5 genes with most events:  
PIK3R1  
TSC1  
PIK3C3  
PIK3CG

#### SRR1791062

178 outliers found.  28 above (0.8%) and 150 below (4.2%).  95.0% are not outliers.

Top 5 genes with most outliers:  
PIK3CD  
RPTOR  
AKT2  
HDAC7  
AKT3

### GTEX:

\~34% of events are not found in any of the GTEX samples  
\~12% of events are found in \<20 samples  
3876 remaining events 

#### SRR1790984

630 events not found in the sample (\~9%)

In 3246 events, found 725 outlier events.  225 above (6.9%) and 501 below (15.4%)

Top 5 genes with most outliers:  
AKT2  
PIK3CD  
STAT1  
RAF1  
RPTOR

#### SRR1791062

554 events not found in the sample (\~8%)

In 3322 events, found 568 outlier events.  163 above (4.9%) and 405 below (12.2%)

Top 5 genes with most outliers:  
PIK3CD  
AKT2  
RPTOR  
STAT3  
STAT1

PSI differences appear greater than from B-ALL cohort.  This would likely be expected since it is an adult dataset of normal blood versus pediatric cancer data.  
