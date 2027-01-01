# Check that everything works before a run, with simulated genes of known ages

test.vivero <- function() {
  message("Testing GenBank")
  found <- retry(function() {
    acc.table.retrieve(species = "Phoca largha", genes = "cytb", speciesLevel = FALSE)
  })
  if (NROW(found) == 0) stop("phruta did not find sequences in GenBank")

  message("Testing the trees")
  true <- read.tree(text = paste0(
    "(((((Fa_a:8,Fa_b:8):7,(Fb_a:5,Fb_b:5):10):10,(Fc_a:12,Fc_b:12):13):20,",
    "((Ra_a:18,Rb_a:18):17,(Rc_a:25,Rd_a:25):10):10):25,O_a:70);"))
  make.gene <- function(sites) {
    bases <- c("a", "c", "g", "t")
    x <- list()
    x[[Ntip(true) + 1]] <- sample(bases, sites, replace = TRUE)
    for (i in seq_len(nrow(true$edge))) {
      y <- x[[true$edge[i, 1]]]
      change <- runif(sites) > exp(-4 / 3 * 0.002 * true$edge.length[i])
      y[change] <- sample(bases, sum(change), replace = TRUE)
      x[[true$edge[i, 2]]] <- y
    }
    x <- x[seq_len(Ntip(true))]
    names(x) <- true$tip.label
    as.DNAbin(x)
  }

  folder <- tempfile("vivero")
  dir.create(file.path(folder, "data", "sequences"), recursive = TRUE)
  on.exit(unlink(folder, recursive = TRUE))
  set.seed(1)
  for (gene in c("one", "two"))
    write.FASTA(make.gene(1500), file.path(folder, "data", "sequences", paste0(gene, ".fasta")))
  tips <- data.frame(label = true$tip.label,
                     role = rep(c("group", "relative", "outgroup"), c(6, 4, 1)),
                     genus = sub("_.*", "", true$tip.label), kingdom = "Animalia",
                     class = "Test", order = "Test", family = "Test")
  write.csv(tips, file.path(folder, "data", "taxonomy.csv"), row.names = FALSE)
  write.csv(data.frame(name = gsub("_", " ", tips$label[tips$role == "group"])),
            file.path(folder, "species.csv"), row.names = FALSE)
  settings <- c(rank = "family", group = "Test", version = "0", outgroup = "O_a",
                genes = "one;two", bootstrap = 1000, trees = 20, min_nodes = 2,
                clock_sd = 0.2, clock_sd_high = 0.4, seed = 1, min_length = 200)
  write.csv(data.frame(setting = names(settings), value = settings),
            file.path(folder, "data", "settings.csv"), row.names = FALSE)

  # Two published trees with one species per genus
  published <- keep.tip(true, c("Fa_a", "Ra_a", "Rb_a", "Rc_a", "Rd_a", "O_a"))
  published$tip.label[published$tip.label == "Fa_a"] <- "Fa"
  older <- published
  older$edge.length <- older$edge.length * 1.1
  trees <- list(published, older)
  class(trees) <- "multiPhylo"
  info <- data.frame(source = "Test", reference = c("One", "Two"), tips = 6,
                     root = c(70, 77), kingdom = "Animalia", has_group = TRUE)
  saveRDS(list(trees = trees, info = info), file.path(folder, "published.rds"))

  result <- build.group(folder, 1)
  ages <- read.csv(file.path(folder, "ages.csv"))
  if (!result$monophyletic || result$studies != 2)
    stop("The test tree is different from the expected one")
  if (ages$lower[2] > 25 || ages$upper[2] < 25)
    stop("The test ages are different from the expected ones")

  message("Testing the ages from relatives")
  trees <- lapply(trees, drop.tip, "Fa")
  class(trees) <- "multiPhylo"
  info$has_group <- FALSE
  saveRDS(list(trees = trees, info = info), file.path(folder, "published.rds"))
  result <- build.group(folder, 1)
  ages <- read.csv(file.path(folder, "ages.csv"))
  if (result$ages_from != "relatives" || ages$lower[2] > 25 || ages$upper[2] < 25)
    stop("The test ages from relatives are different from the expected ones")
  message("Everything works")
}
