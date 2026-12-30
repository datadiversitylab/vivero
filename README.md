# Vivero

Vivero is the Spanish word for a tree nursery. This repository finds groups of animals and plants that do not have a dated tree and grows one for them from public data.

The trees are in the [website](https://datadiversitylab.github.io/vivero/) and in the `groups` folder. Each group has:

- `tree.tre`, a summary tree with median ages. The numbers in the nodes are the percent of the tree set that has each node.
- `trees.tre.gz`, a set of 100 trees that differ in relationships and ages. We recommend this set for analyses.
- `ages.csv`, the age and 95% interval of each node.
- `species.csv`, the species of the group and the genes of each one. Species without genes are not in the tree.
- `data`, the sequences, accession numbers, alignments, settings and versions.

When no dated study includes a group, the ages come from its relatives. Some groups do not have ages yet, and their trees only have relationships. The website has a label for each case.

## Run it

You need R, [phruta](https://github.com/ropensci/phruta) on its latest version, and [IQ-TREE 3](https://iqtree.github.io/). It works in Linux and Mac.

In RStudio, open the project (cloned repo), go to Background Jobs > Start Background Job and choose `run.R`. In the terminal:

```
Rscript run.R
```

The first run downloads the sources and reads them, which is slow. If a run stops, start it again and it continues with the groups that are missing.

There are two parts, and `build` at the top of `run.R` chooses between them:

- With `build <- FALSE`, it checks which groups without a dated tree have enough sequences in GenBank. This can take a day. The answer is in `register/decisions.csv`, where the status is `enough data` or `waiting`.
- With `build <- TRUE`, it also builds and dates the trees of the groups with enough data.

To run only some groups, change `only` at the top of `run.R`.

To test the pipeline works, change `testing` to `TRUE`. Everything is written in the `test` folder. The trees are built again in each test, but the sequences are downloaded only once.

Note that you also need a free NCBI key. Without this API key, GenBank will likely refuse many of the requests. First, create the key in the settings of your [NCBI account](https://www.ncbi.nlm.nih.gov/account/). Then, run `file.edit("~/.Renviron")` in R, add this line with your key, and restart R:

```
ENTREZ_KEY=your_key
```

## Change it

- `rules.csv` has the criteria to include a group. To add genera, change `family` to `family;genus`.
- `genes.csv` has the genes, the names used to find them in GenBank and the longest sequence to accept.
- `sources.csv` has the version of each source. These versions are fixed and need to be changed them by hand.

Everything else is created by the code: `sources`, `work`, `register`, `groups` and `docs`.

## Release a version

1. Look at `register/decisions.csv` and at the new trees in `docs`.
2. Groups with the status `review` are not released. Their files are in the `work` folder until the next run.
3. Commit and push.
4. Create a release in GitHub. The tag must be the version in `register/runs.csv`, such as `2027.1`, because the links in the website use it.

To repeat a released tree from its saved sequences, use `rebuild.R`.

## Cite it

Román-Palacios, C. Vivero: dated trees for groups that do not have one. https://github.com/datadiversitylab/vivero

Please also cite the dated studies listed in the page of each group.

The code is available under the MIT license and the trees under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
