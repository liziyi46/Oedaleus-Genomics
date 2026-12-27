# Population genomics of *Oedaleus decorus*

This repository contains the scripts used for population genomic analyses of *Oedaleus decorus decorus* and *Oedaleus decorus asiaticus* across Eurasia, with a particular focus on China and Mongolia.

## Analyses

| Directory | Description |
| --- | --- |
| [`mapping`](mapping/) | Identification of shared genomic regions and SNP filtering |
| [`population_structure`](population_structure/) | Principal component analysis, ancestry estimation and neighbour-joining trees |
| [`geographic_assignment`](geographic_assignment/) | Geographic provenance inference using [KLFDAPC](geographic_assignment/klfdapc/) and [GeoGenIE](geographic_assignment/geogenie/) |
| [`gene_flow`](gene_flow/) | Spatial genetic connectivity and migration inference using FEEMSmix, FRAME and TreeMix |
| [`genetic_diversity`](genetic_diversity/) | Genetic diversity, population differentiation and genomic inbreeding |
| [`demographic_history`](demographic_history/) | Historical effective population size reconstruction using Stairway Plot 2 |
| [`genetic_load`](genetic_load/) | Functional annotation, loss-of-function and missense variant burden, and pathway enrichment |
| [`selection_scan`](selection_scan/) | Genome-wide selection scans based on *F*<sub>ST</sub> and nucleotide diversity ratios |
| [`climate_adaptation`](climate_adaptation/) | Genotype–environment associations and genomic offset projections |
