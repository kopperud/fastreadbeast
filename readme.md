## fastreadbeast

This is a vibe-coded translation of two functions in the R-package `treeio`, so that I can parse/read annotated nexus strings quicker. It is about 100x faster than `treeio::read.beast.newick`

## Installation

Installing the package from source requires the rust compiler toolchain

```R
remotes::install_github("kopperud/fastreadbeast")
```

## Usage

```R
library(fastreadbeast)

newick_string <- "((Human[&p=1.0]:0.5,Chimpanzee[&p=1.0]:0.5)[&p=0.6]:0.5,Gorilla[&p=1.0]:1.0)[&p=1.0];"

tree <- read_beast_newick(newick_string)
```

This results in a `treedata` object like so

```
'treedata' S4 object'.

...@ phylo:

Phylogenetic tree with 3 tips and 2 internal nodes.

Tip labels:
  Human, Chimpanzee, Gorilla

Rooted; includes branch length(s).

with the following features available:
  'p'.

# The associated data tibble abstraction: 5 × 4
# The 'node', 'label' and 'isTip' are from the phylo tree.
   node label      isTip     p
  <int> <chr>      <lgl> <dbl>
1     1 Human      TRUE    1  
2     2 Chimpanzee TRUE    1  
3     3 Gorilla    TRUE    1  
4     4 NA         FALSE   1  
5     5 NA         FALSE   0.6
```
