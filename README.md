# SACAT

In microbiome data, a zero count can reflect either structural absence
(SA), when the taxon is absent from the sample, or nondetection despite
presence (ND), when the taxon is present but yields no reads at the
available sequencing depth. Treating all zeros alike obscures this distinction.

**Structural-Absence and Conditional-Abundance Testing (SACAT)** uses
sequencing depth and the distribution of positive counts to quantify how
much evidence each observed zero provides for structural absence. SACAT
tests whether the probability of SA differs between groups. For relative
abundance (RA) conditional on presence, it tests whether a taxon's change
between groups differs from the typical change among other taxa.
Both tests allow for covariate adjustment, and an omnibus
test combines their evidence for a group association.

## Installation

Use BiocManager to install SACAT in R 4.6.0 or later.

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("SACAT")
```

## Input and analysis

Start with a table of raw read counts, with one row per taxon and one
column per sample. The sample metadata identify the two groups you want
to compare. If you filter out taxa, use each sample's original total read
count as its sequencing depth.

For example, we compare two oral sites using data from the Human Microbiome
Project. Each of 61 donors contributed one sample to the analysis, giving
31 samples from the inner cheek and 30 from the tongue. We analyze the
41 genera detected in at least 20% of these samples.
[Human Microbiome Project Consortium (2012)][hmp-paper]

The code below fits SACAT with the cheek as the reference and plots the
results for three genera.

```r
library(SACAT)
data("hmp_oral", package = "SACAT")

fit <- sacat_se(
    hmp_oral, ~ site, group = "site", reference = "Buccal Mucosa",
    library_size = "reads", store_plot_data = TRUE, verbose = TRUE
)
fit

genera <- c("Eikenella", "Actinobacillus", "Megasphaera")
plot(fit, features = genera, group_labels = c("Cheek", "Tongue"))
```

![Component tests, detection and abundance at two oral sites for three HMP genera][hmp-plot]

Nine of the 41 genera were significantly associated with oral site
(Benjamini–Hochberg-adjusted omnibus *p* < 0.05). The figure shows three
of them. For *Eikenella*, the SA test supported a higher probability of
absence on the tongue than on the cheek. The RA test detected site
differences for *Actinobacillus* and *Megasphaera*. When present,
*Actinobacillus* had lower fitted relative abundance on the tongue than
on the cheek. *Megasphaera* showed the opposite pattern.

[hmp-paper]: https://doi.org/10.1038/nature11234
[hmp-plot]: man/figures/hmp-oral-profile.png

## Documentation and support

Run `vignette("SACAT", package = "SACAT")` in R to see the fitted results,
diagnostics, and profile plot.
For function arguments and examples,
open the package help in R.

```r
help("sacat", package = "SACAT")
help("sacat_se", package = "SACAT")
help("plot.sacat", package = "SACAT")
```

Report reproducible issues at
[the SACAT issue tracker](https://github.com/Statwright/SACAT/issues).
