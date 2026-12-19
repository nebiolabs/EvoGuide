# GroupSim research datasets

Third-party benchmark datasets, used by the notebooks in `notebooks/` to
reproduce published results. They are not used by the EvoGuide tools
themselves. Column indices in every dataset start at 0.

| Folder | What it is | Source |
| --- | --- | --- |
| `capra_bioinf08_data/` | Alignments of homologous specificity groups (CLUSTAL format), with ligand and catalytic-site distance files and putative SDP sets. See its `README`. | Capra JA and Singh M. Characterization and prediction of residues determining protein functional specificity. *Bioinformatics* 24(13):1473–1480, 2008. The authors ask that the paper be cited if any part of this dataset is used. |
| `SmallDataset/` | "Sdataset-20": 20 protein families, as alignments (`*.ali`) with known specificity-determining sites (`*.sites`). See its `readme`. | Chakraborty A and Chakrabarti S. A survey on prediction of specificity-determining sites in proteins. *Briefings in Bioinformatics* 16(1):71–88, 2015. |
| `LargeNECDataset/` | "Ldataset-NEC": larger families, as alignments (`*.msa`), specificity-determining sites (`*.sites`), subfamily information (`*.sub.info`) and GO descriptions (`*.go`). See its `readme`. | Same as `SmallDataset/`. |

These datasets come with no license statement of their own. They are
redistributed here, unchanged, for research reproducibility. Please cite the
source paper when you use them.
