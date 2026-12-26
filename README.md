# Population genomics of *Oedaleus decorus*

## ADMIXTURE

The two analyses use separate LD-pruned, biallelic SNP panels (MAF ≥ 0.01). Each panel has its own range of K, cross-validation (CV) settings and rule for choosing a representative run.

| Panel | Individuals | SNPs | K | Folds | Runs per K | Representative within K |
| --- | ---: | ---: | --- | ---: | ---: | --- |
| Eurasia | 173 | 3,477 | 1–5 | 10 | 100 | Lowest CV error |
| China and Mongolia | 86 | 48,838 | 1–8 | 5 | 100 | Highest final log-likelihood |

For each panel we compare K values by mean CV error over the 100 runs. An exact tie is resolved in favour of the smaller K. For each K the representative Q and P matrices come from the same run. In a tie the lower replicate number is used.

### Running the analyses

Use Bash, ADMIXTURE, awk and Python 3.8 or later. Supply one PLINK binary fileset per panel. The prefix is the path without the .bed, .bim or .fam extension. Genotypes are external inputs. Keep each analysis in a separate, empty working directory.

For example, with the scripts in `population_structure/admixture/` and the two sets of files in `data/`, run the following commands from pre-existing output directories under the repository root.

```bash
(cd eurasia && bash ../population_structure/admixture/run.sh eurasia ../data/eurasia)
(cd cnmn && bash ../population_structure/admixture/run.sh cnmn ../data/cnmn)
```

For Eurasia, chromosome names in the BIM file are replaced by integers in order of first occurrence. The mapping is saved in `chromosomes.tsv`. The China–Mongolia input uses the prepared BIM file with numeric chromosome codes. Both analyses retain the original sample and variant order.

Replicates are numbered 1–100. The seeds are `2026071900 + 1000 * K + replicate` for Eurasia and `100000 * K + replicate` for China and Mongolia.

### Results

- `CV_replicates.tsv` lists CV errors and, for China and Mongolia, final log-likelihoods.
- `CV_summary.tsv` gives the mean, sample standard deviation and standard error for each K. The columns `low` and `high` give the mean ± 1.96 standard errors across runs on the same data. The columns `best_rep` and `best_cv` describe the selected replicate. For China and Mongolia, `best_ll` is the selection criterion and `best_cv` can differ from the minimum CV error.
- `best_K.txt` contains the K with the lowest mean CV error.
- `K{k}.best.Q` contains individual ancestry proportions in FAM order. `K{k}.best.P` contains allele frequencies in BIM order. The manuscript uses K = 3 for Eurasia and K = 2 for China and Mongolia.

The scripts estimate ancestry and summarize runs. Plotting and geographic ordering of individuals are separate steps.
