# Vivero: phylogenies for groups without a dated tree
#
# In RStudio, use Background Jobs > Start Background Job and choose this file.
# In the terminal, use Rscript run.R
# If a run stops, start it again in the next 30 days and it continues with the
# groups that are missing

iqtree <- "iqtree3"
only <- NULL        # Names of groups, such as "Brachycentridae". NULL runs all of them
build <- TRUE      # FALSE only checks which groups have enough sequences in GenBank
testing <- FALSE    # TRUE writes everything in the test folder and nothing in Vivero
doi <- ""           # DOI for all the versions, from Zenodo

# A test that stopped can leave R inside the test folder
while (basename(getwd()) == "test") setwd("..")

library(ape)
library(phruta)
# The order of the names does not depend on the computer
invisible(Sys.setlocale("LC_COLLATE", "C"))
options(timeout = 7200, reutils.email = "cromanpa@arizona.edu")
if (Sys.getenv("ENTREZ_KEY") != "") options(reutils.api.key = Sys.getenv("ENTREZ_KEY"))
for (file in list.files("R", full.names = TRUE)) source(file)
if (!"combine" %in% names(formals(acc.table.retrieve)))
  stop("Please install phruta 0.6.1 or later")

# A test uses copies of the rules and shares the sources
if (testing) {
  dir.create("test", showWarnings = FALSE)
  dir.create("sources", showWarnings = FALSE)
  file.copy(c("site", "rules.csv", "genes.csv", "sources.csv"), "test",
            recursive = TRUE, overwrite = TRUE)
  if (!file.exists("test/sources")) file.symlink(normalizePath("sources"), "test/sources")
  setwd("test")
  # The trees are built again, but the sequences are not downloaded again
  file.remove(list.files("work", "^group.csv$", recursive = TRUE, full.names = TRUE))
}

read.text <- function(file) read.csv(file, colClasses = "character")
rules <- read.text("rules.csv")
genes <- read.text("genes.csv")
sources <- read.text("sources.csv")

# A recent run that did not finish keeps its version
dir.create("register", showWarnings = FALSE)
runs <- if (file.exists("register/runs.csv")) read.text("register/runs.csv")
started <- file.mtime("work/version.txt")
if (!is.na(started) && difftime(Sys.time(), started, units = "days") < 30) {
  release <- readLines("work/version.txt")
} else {
  unlink("work", recursive = TRUE)
  dir.create("work")
  year <- format(Sys.Date(), "%Y")
  release <- paste0(year, ".", sum(startsWith(as.character(runs$version), year)) + 1)
  writeLines(release, "work/version.txt")
}
note <- function(...) message(format(Sys.time(), "%H:%M "), ...)
note("Vivero ", release)
if (!file.exists("work/tested.txt")) {
  test.vivero()
  file.create("work/tested.txt")
}

# Find the groups
taxonomy <- saved("taxonomy", read.taxonomy)
published <- saved("dated-trees", function() read.published(taxonomy))
coverage <- rbind(saved("atlas", read.atlas), published$coverage)
ranks <- strsplit(rules$value[rules$rule == "rank"], ";")[[1]]
groups <- do.call(rbind, lapply(ranks, find.groups, taxonomy, coverage))
new <- c("sequenced", "sequenced_percent", "genera_percent", "genes", "nuclear_genes",
         "studies", "monophyly")
groups[new] <- NA
groups$version <- ""

# Groups chosen by name are built even if they do not pass the first rules, but
# only the groups that pass all the rules are released
chosen <- if (is.null(only)) groups$status == "selected" else groups$group %in% only
passed <- groups$status == "selected"

# Check GenBank, one group at a time because of its limits
kingdoms <- lapply(c(Animalia = "Animalia", Plantae = "Plantae"), one.kingdom, taxonomy = taxonomy)
failures <- 0
# The searches are saved, and they are used again when only the rules change
search.file <- paste0("genbank-", substr(tools::md5sum("genes.csv"), 1, 8), ".rds")
evaluated <- list()
for (i in which(chosen)) {
  folder <- file.path("work", groups$rank[i], groups$group[i])
  file <- file.path(folder, search.file)
  if (!file.exists(file)) {
    note("Checking ", groups$group[i], " (", match(i, which(chosen)), " of ", sum(chosen), ")")
    found <- tryCatch(search.group(groups[i, ], kingdoms[[groups$kingdom[i]]]),
                      error = function(e) conditionMessage(e))
    if (!is.list(found)) {
      groups$status[i] <- "error"
      groups$reason[i] <- found
      failures <- failures + 1
      if (failures == 3) stop("GenBank is not answering. Please start the run again later")
      next
    }
    failures <- 0
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    saveRDS(found, file)
  }
  found <- evaluate.group(groups[i, ], readRDS(file)$accessions,
                          kingdoms[[groups$kingdom[i]]])
  groups[i, ] <- found$row[names(groups)]
  if (build && found$row$status == "enough data") evaluated[[paste(i)]] <- found
}

# Download the sequences of the groups that pass the rules
views <- list()
for (i in which(chosen & build & groups$status == "enough data")) {
  file <- file.path("work", groups$rank[i], groups$group[i], "prepared.rds")
  if (!file.exists(file)) {
    note("Preparing ", groups$group[i])
    key <- paste(groups$rank[i], groups$kingdom[i])
    if (is.null(views[[key]]))
      views[[key]] <- make.view(groups$rank[i], groups$kingdom[i], taxonomy, published)
    row <- tryCatch(prepare.group(evaluated[[paste(i)]], kingdoms[[groups$kingdom[i]]], views[[key]]),
                    error = function(e) {
      message(conditionMessage(e))
      transform(groups[i, ], status = "error", reason = conditionMessage(e))
    })
    if (row$status != "error") saveRDS(row, file)
  } else {
    row <- readRDS(file)
  }
  groups[i, ] <- row[names(groups)]
}

# Build the trees with all the cores minus two
cores <- max(1, parallel::detectCores() - 2)
ready <- which(chosen & groups$status == "ready")
jobs <- max(1, min(length(ready), cores))
threads <- max(1, min(4, floor(cores / jobs)))
# The single-core version of IQ-TREE stops when it gets more than one thread
if (any(grepl("single-core", system2(iqtree, "--version", stdout = TRUE)))) threads <- 1
note("Building ", length(ready), " groups")
built <- parallel::mclapply(ready, function(i) {
  folder <- file.path("work", groups$rank[i], groups$group[i])
  if (file.exists(file.path(folder, "group.csv")))
    return(read.group(file.path(folder, "group.csv")))
  tryCatch(build.group(folder, threads), error = function(e) conditionMessage(e))
}, mc.cores = jobs, mc.preschedule = FALSE)

for (j in seq_along(ready)) {
  i <- ready[j]
  if (!is.data.frame(built[[j]])) {
    groups$status[i] <- "error"
    groups$reason[i] <- as.character(built[[j]])[1]
    next
  }
  groups$studies[i] <- built[[j]]$studies
  # Some genes and species are lost in the alignments
  used <- strsplit(built[[j]]$genes, ";")[[1]]
  groups$genes[i] <- length(used)
  groups$nuclear_genes[i] <- sum(genes$genome[genes$gene %in% used] == "nuclear")
  groups$sequenced[i] <- built[[j]]$sampled
  groups$sequenced_percent[i] <- percent(built[[j]]$sampled, built[[j]]$species)
  if (!passed[i]) next
  if (failed.rule(groups[i, ]) != "") {
    groups$status[i] <- "waiting"
    groups$reason[i] <- failed.rule(groups[i, ])
    next
  }
  release.group(file.path("work", groups$rank[i], groups$group[i]))
  groups$status[i] <- "released"
}

tested <- chosen & !passed & groups$status != "error"
groups$status[tested] <- "not selected"

# Released groups stay in Vivero, also when they are not part of this run
released <- read.released()
for (i in seq_len(NROW(released))) {
  same <- groups$rank == released$rank[i] & groups$group == released$group[i]
  groups$version[same] <- released$version[i]
  groups$studies[same] <- released$studies[i]
  groups$monophyly[same] <- released$monophyly[i]
}

# Keep the previous decisions of the groups that were not part of this run
decisions <- groups
if (!is.null(only) && file.exists("register/decisions.csv")) {
  previous <- read.group("register/decisions.csv")
  previous[setdiff(names(groups), names(previous))] <- NA
  decisions <- rbind(groups[chosen, ], previous[!previous$group %in% only, ])
}
decisions <- decisions[order(decisions$rank, decisions$group), ]
write.csv(decisions, "register/decisions.csv", row.names = FALSE, na = "")

versions <- used.versions()
runs <- rbind(runs[runs$version != release, ], data.frame(
  version = release, date = format(Sys.Date()),
  groups = if (is.null(only)) "all" else paste(only, collapse = ";"),
  released = sum(groups$version == release),
  errors = sum(groups$status[chosen] == "error"),
  sources = paste(sources$source, sources$version, collapse = "; "),
  R = versions$version[versions$name == "R"],
  phruta = versions$version[versions$name == "phruta"],
  iqtree = versions$version[versions$name == "IQ-TREE"]))
write.csv(runs, "register/runs.csv", row.names = FALSE)

make.site(read.group("register/decisions.csv"), released)

# With errors or without trees, the next run continues with this version. Tests
# always continue
if (any(groups$status[chosen] == "error")) {
  message("These groups had errors: ",
          paste(groups$group[chosen & groups$status == "error"], collapse = ", "))
} else if (build && !testing) {
  file.remove("work/version.txt")
}
print(table(groups$status[chosen]))
note("Vivero ", release, " is ready")
if (testing) setwd("..")
