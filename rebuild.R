# Repeat a released tree from its saved sequences and compare both

iqtree <- "iqtree3"
rank <- "family"
group <- "Brachycentridae"

library(ape)
library(phruta)
invisible(Sys.setlocale("LC_COLLATE", "C"))
options(timeout = 7200)
for (file in list.files("R", full.names = TRUE)) source(file)
read.text <- function(file) read.csv(file, colClasses = "character")
rules <- read.text("rules.csv")
sources <- read.text("sources.csv")

original <- file.path("groups", rank, group)
folder <- file.path("work", "rebuild", group)
unlink(folder, recursive = TRUE)
dir.create(file.path(folder, "data"), recursive = TRUE)
file.copy(file.path(original, "species.csv"), folder)
file.copy(file.path(original, "data", c("sequences", "taxonomy.csv", "settings.csv")),
          file.path(folder, "data"), recursive = TRUE)

taxonomy <- saved("taxonomy", read.taxonomy)
published <- saved("dated-trees", function() read.published(taxonomy))
tips <- read.csv(file.path(folder, "data", "taxonomy.csv"))
view <- make.view(rank, tips$kingdom[1], taxonomy, published)
saveRDS(match.published(view, tips, rank, group), file.path(folder, "published.rds"))
build.group(folder, read.group(file.path(original, "group.csv"))$threads)

old <- read.tree(file.path(original, "tree.tre"))
new <- read.tree(file.path(folder, "tree.tre"))
message("Same relationships: ", all.equal(old, new, use.edge.length = FALSE))
message("Same ages: ", isTRUE(all.equal(old, new, tolerance = 0.001)))
