## fastreadbeast

This is a vibe-coded translation of two functions in the R-package `treeio`, so that I can parse/read annotated nexus strings quicker. It is about 100x faster than `treeio::read.beast.newick`

## Installation

```R
remotes::install_github("kopperud/fastreadbeast")
```

## Usage

```R
library(fastreadbeast)

newick_string <- "((Human[&p=1.0]:0.5,Chimpanzee[&p=1.0]:0.5)[&p=0.6]:0.5,Gorilla[&p=1.0]:1.0)[&p=1.0];"

tree <- read_beast_newick(newick_string)
```

