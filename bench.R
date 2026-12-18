library(ape); library(fastreadbeast)
f <- "/Users/bjorntko/projects/caldr_debug/palms_faurby_mcc.tre"

t_fast <- system.time(a <- read_beast(f, treedata = FALSE))
t_slow <- system.time(b <- treeio::read.beast(f))
cat("fastreadbeast:", t_fast[["elapsed"]], "s   treeio::read.beast:", t_slow[["elapsed"]], "s\n")

# 1. topology / lengths / labels
pb <- b@phylo
cat("ntip:", Ntip(a), Ntip(pb), "\n")
cat("same tip labels:", identical(a$tip.label, pb$tip.label), "\n")
cat("same topology (RF):", dist.topo(a, pb), "\n")
cat("same edge matrix:", identical(unname(a$edge), unname(pb$edge)), "\n")
cat("max |edge.length diff|:", max(abs(a$edge.length - pb$edge.length)), "\n")

# 2. annotations
ann_b <- as.data.frame(b@data)
ann_a <- a$annotations
cat("annotation columns (fast):", paste(setdiff(names(ann_a), "node"), collapse=", "), "\n")
cat("annotation columns (treeio):", paste(setdiff(names(ann_b), "node"), collapse=", "), "\n")
m <- merge(ann_a, ann_b, by = "node", suffixes = c(".a", ".b"))
for (k in intersect(names(ann_a), names(ann_b))) {
  if (k == "node") next
  x <- m[[paste0(k, ".a")]]; y <- m[[paste0(k, ".b")]]
  if (is.numeric(x) && is.numeric(y)) cat(sprintf("%-28s max diff %.3g  (NA fast/treeio: %d/%d)\n", k, max(abs(x - y), na.rm=TRUE), sum(is.na(x)), sum(is.na(y))))
  else cat(sprintf("%-28s class fast=%s treeio=%s\n", k, class(x)[1], class(y)[1]))
}
