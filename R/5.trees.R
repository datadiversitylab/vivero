# Build and date the trees of one group. Everything is read from its folder, so
# the same code repeats an old version

read.settings <- function(folder) {
  x <- read.csv(file.path(folder, "data", "settings.csv"), colClasses = "character")
  setNames(as.list(x$value), x$setting)
}

# Versions such as 2026.10 are not numbers
read.group <- function(file) read.csv(file, colClasses = c(version = "character"))

# The published trees cannot always be used, for example if they contradict ours
date.group <- function(trees, settings, clock.sd) {
  if (length(trees) == 0) return(NULL)
  tryCatch(
    tree.dating.sample(settings$outgroup, trees = trees,
                       replicates = as.numeric(settings$trees), clock.sd = clock.sd,
                       min.nodes = as.numeric(settings$min_nodes), iqtree_exec = iqtree,
                       seed = as.numeric(settings$seed)),
    error = function(e) {
      if (grepl("None of the published trees", conditionMessage(e))) NULL else stop(e)
    })
}

# Remove sequences that are too short after the alignment
# The mask can remove too much of a variable gene. When it leaves fewer species,
# the columns that at least half of them have are used
drop.short <- function(alignment, shortest) {
  long <- function(x) x[rowSums(as.character(x) != "-") >= shortest, ]
  x <- as.matrix(alignment$Aln.Original)
  x <- long(x[, colMeans(as.character(x) != "-") >= 0.5])
  if (!is.null(alignment$Aln.Masked)) {
    masked <- long(as.matrix(alignment$Aln.Masked))
    if (nrow(masked) >= nrow(x)) x <- masked
  }
  if (nrow(x) < 4) return(NULL)
  alignment$Aln.Masked <- x
  alignment
}

# Bootstrap trees without ages, for groups without published dated trees
sample.bootstrap <- function(settings) {
  trees <- read.tree("3.Phylogeny/concat.ufboot")
  set.seed(as.numeric(settings$seed))
  chosen <- sample(length(trees), as.numeric(settings$trees))
  lapply(chosen, function(i) root(trees[[i]], settings$outgroup, resolve.root = TRUE))
}

build.group <- function(folder, threads) {
  home <- setwd(folder)
  on.exit(setwd(home))
  settings <- read.settings(".")
  tips <- read.csv("data/taxonomy.csv")
  matched <- readRDS("published.rds")
  # Nothing remains from a previous test
  unlink(c("ages.csv", "data/alignments", "data/phylogeny", "data/calibrations.csv",
           "data/published_trees.csv"), recursive = TRUE)

  files <- list.files("data/sequences", full.names = TRUE)
  sequences <- lapply(files, function(file) list(Renamed = read.FASTA(file)))
  names(sequences) <- sub("\\.fasta$", "", basename(files))
  alignments <- sq.aln(sqs.object = list(Sequences = sequences))
  alignments <- lapply(alignments, drop.short, as.numeric(settings$min_length))
  alignments <- Filter(Negate(is.null), alignments)
  tree.iqtree(aln.object = alignments, iqtree_exec = iqtree,
              Bootstrap = as.numeric(settings$bootstrap), outgroup = settings$outgroup,
              seed = as.numeric(settings$seed), threads = threads)

  best <- read.tree("3.Phylogeny/concat.treefile")
  best$node.label <- NULL
  best <- root(best, settings$outgroup, resolve.root = TRUE)
  own <- intersect(best$tip.label, tips$label[tips$role == "group"])

  # Species with each gene, and the species that are missing
  species <- read.csv("species.csv")
  with.gene <- sapply(alignments, function(x) {
    gsub(" ", "_", species$name) %in% rownames(if (is.null(x$Aln.Masked)) x$Aln.Original else
      x$Aln.Masked)
  })
  species$genes <- apply(with.gene, 1, function(x) paste(names(alignments)[x], collapse = ";"))
  write.csv(species, "species.csv", row.names = FALSE)
  n.genes <- rowSums(with.gene)

  high <- date.group(matched$trees, settings, as.numeric(settings$clock_sd_high))
  dated <- date.group(matched$trees, settings, as.numeric(settings$clock_sd))
  full <- if (is.null(dated)) best else dated$tree
  trees <- if (is.null(dated)) sample.bootstrap(settings) else dated$trees

  # Only the group is released, without its relatives
  tree <- keep.tip(full, own)
  trees <- lapply(seq_along(trees), function(i) keep.tip(trees[[i]], own))
  class(trees) <- "multiPhylo"
  support <- prop.clades(tree, trees, rooted = TRUE)
  support[is.na(support)] <- 0
  tree$node.label <- round(100 * support / length(trees))
  write.tree(tree, "tree.tre")
  # The numbers of the nodes are those of the file
  tree <- read.tree("tree.tre")
  tree$node.label <- as.numeric(tree$node.label)
  con <- gzfile("trees.tre.gz", "w")
  writeLines(write.tree(trees), con)
  close(con)

  summary <- data.frame(
    rank = settings$rank, group = settings$group, version = settings$version,
    kingdom = tips$kingdom[1], class = tips$class[1], order = tips$order[1],
    family = tips$family[tips$role == "group"][1],
    species = nrow(species), sampled = length(own), one_gene = sum(n.genes == 1),
    genes = paste(names(alignments), collapse = ";"), studies = 0, ages_from = "none",
    stem = NA, crown = NA,
    supported = round(100 * mean(tree$node.label[-1] >= 95)),
    monophyletic = is.monophyletic(best, own), threads = threads)

  if (!is.null(dated)) {
    # Find the nodes of the released tree in the tree with the relatives
    nodes <- Ntip(tree) + seq_len(tree$Nnode)
    same <- sapply(nodes, function(node) {
      getMRCA(full, extract.clade(tree, node)$tip.label)
    })
    stem <- parent(full, same[1])
    rows <- match(c(stem, same), dated$ages$node)
    ages <- data.frame(node = c("stem", nodes), dated$ages[rows, c("age", "lower", "upper")],
                       support = c(NA, tree$node.label),
                       age_high = if (is.null(high)) NA else high$ages$age[rows])
    names(ages)[names(ages) == "age_high"] <- paste0("age_", settings$clock_sd_high)
    write.csv(ages, "ages.csv", row.names = FALSE)

    used <- matched$info[sort(unique(dated$calibrations$source.tree)), ]
    write.csv(used, "data/published_trees.csv", row.names = FALSE)
    write.csv(dated$calibrations, "data/calibrations.csv", row.names = FALSE)
    summary$studies <- nrow(used)
    summary$ages_from <- if (any(used$has_group)) "group" else "relatives"
    summary$stem <- round(ages$age[1], 1)
    summary$crown <- round(ages$age[2], 1)
  }
  write.csv(summary, "group.csv", row.names = FALSE)

  dir.create("data/alignments", showWarnings = FALSE)
  dir.create("data/phylogeny", showWarnings = FALSE)
  file.copy(list.files("3.Phylogeny/genes", full.names = TRUE), "data/alignments")
  results <- file.path("3.Phylogeny", c("concat.treefile", "concat.iqtree",
                                        "concat.best_scheme.nex", "loci.treefile",
                                        "concord.cf.tree", "concord.cf.stat"))
  file.copy(results[file.exists(results)], "data/phylogeny")
  write.csv(used.versions(), "data/versions.csv", row.names = FALSE)
  summary
}

# Versions of the programs and packages installed in this computer
used.versions <- function() {
  packages <- sort(loadedNamespaces())
  data.frame(name = c("R", "IQ-TREE", packages),
             version = c(as.character(getRversion()),
                         system2(iqtree, "--version", stdout = TRUE)[1],
                         sapply(packages, function(x) as.character(packageVersion(x)))))
}

# A node with high support can separate the group from the others, or join some of its
# species with them. Without one, the monophyly of the group is uncertain
check.monophyly <- function(folder) {
  tree <- read.tree(file.path(folder, "data", "phylogeny", "concat.treefile"))
  tips <- read.csv(file.path(folder, "data", "taxonomy.csv"))
  own <- tree$tip.label %in% tips$label[tips$role == "group"]
  nodes <- Ntip(tree) + which(as.numeric(tree$node.label) >= 95)
  result <- vapply(nodes, function(node) {
    below <- seq_along(own) %in% tips.below(tree, node)
    if (all(own == below) || all(own != below)) return("Monophyletic")
    if (any(own & below) && any(own & !below) && any(!own & below) && any(!own & !below))
      return("Not monophyletic")
    "Uncertain"
  }, "")
  c(setdiff(result, "Uncertain"), "Uncertain")[1]
}

# All the released groups, with their phylum, genera and monophyly
read.released <- function() {
  files <- list.files("groups", "^group.csv$", recursive = TRUE, full.names = TRUE)
  do.call(rbind, lapply(files, function(file) {
    folder <- dirname(file)
    x <- read.group(file)
    tips <- read.csv(file.path(folder, "data", "taxonomy.csv"))
    tree <- read.tree(file.path(folder, "tree.tre"))
    x$phylum <- tips$phylum[tips$role == "group"][1]
    x$genera <- paste(sort(unique(sub("_.*", "", tree$tip.label))), collapse = " ")
    x$monophyly <- check.monophyly(folder)
    x
  }))
}

# Copy the results that people use, and the data to repeat them
release.group <- function(folder) {
  settings <- read.settings(folder)
  target <- file.path("groups", settings$rank, settings$group)
  unlink(target, recursive = TRUE)
  dir.create(target, recursive = TRUE)
  files <- file.path(folder, c("tree.tre", "trees.tre.gz", "ages.csv",
                               "species.csv", "group.csv", "data"))
  file.copy(files[file.exists(files)], target, recursive = TRUE)
}
