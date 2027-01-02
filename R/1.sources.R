# Download the sources once and prepare them for the other steps

get.source <- function(name) {
  x <- sources[sources$source == name, ]
  file <- file.path("sources", x$file)
  if (!file.exists(file)) {
    message("Downloading ", name)
    dir.create("sources", showWarnings = FALSE)
    part <- paste0(file, ".part")
    download.file(x$url, part, mode = "wb", quiet = TRUE)
    file.rename(part, file)
  }
  if (x$md5 != "" && tools::md5sum(file) != x$md5)
    stop("The file of ", name, " is different from the expected one")
  file
}

# Reading the sources is slow, so the results are saved until sources.csv changes
saved <- function(name, make) {
  id <- substr(tools::md5sum("sources.csv"), 1, 8)
  file <- file.path("sources", paste0(name, "-", id, ".rds"))
  if (!file.exists(file)) {
    message("Reading ", name)
    x <- make()
    saveRDS(x, file)
  }
  readRDS(file)
}

# Accepted animals and plants in the Catalogue of Life, and their synonyms
read.taxonomy <- function() {
  file <- get.source("Catalogue of Life")
  columns <- c(id = "taxonID", accepted = "acceptedNameUsageID",
               status = "taxonomicStatus", rank = "taxonRank",
               genus = "genericName", epithet = "specificEpithet",
               infra = "infraspecificEpithet", kingdom = "kingdom",
               phylum = "phylum", class = "class", order = "order",
               superfamily = "superfamily", family = "family")
  con <- unz(file, "Taxon.tsv")
  header <- sub(".*:", "", strsplit(readLines(con, n = 1), "\t")[[1]])
  close(con)
  absent <- setdiff(columns, header)
  if (length(absent) > 0)
    stop("Columns not found in the Catalogue of Life: ", paste(absent, collapse = ", "))

  x <- read.delim(unz(file, "Taxon.tsv"), header = FALSE, skip = 1, quote = "",
                  comment.char = "", na.strings = character(),
                  colClasses = ifelse(header %in% columns, "character", "NULL"))
  names(x) <- names(columns)[match(header[header %in% columns], columns)]
  x <- x[x$rank == "species" & x$epithet != "" & x$infra == "", ]
  x$name <- paste(x$genus, x$epithet)

  # A sequence cannot be assigned to a name that is accepted in two kingdoms or in two
  # families, such as Ficus variegata
  species <- x[grepl("accepted", x$status), ]
  repeated <- unique(species[c("name", "kingdom", "family")])
  repeated <- repeated[repeated$name %in% repeated$name[duplicated(repeated$name)], ]
  species <- species[species$kingdom %in% c("Animalia", "Plantae"), ]
  species <- species[!duplicated(species[c("kingdom", "family", "name")]), ]
  species <- species[c("id", "name", "genus", "family", "superfamily", "order",
                       "class", "phylum", "kingdom")]

  # Extinct species do not count for the percent of species with sequences
  profile <- read.delim(unz(file, "SpeciesProfile.tsv"), quote = "", comment.char = "",
                        colClasses = "character")
  names(profile) <- sub(".*[.]", "", names(profile))
  if (!all(c("taxonID", "isExtinct") %in% names(profile)))
    stop("Extinct species not found in the Catalogue of Life")
  extinct <- profile$taxonID[tolower(profile$isExtinct) == "true"]
  species <- species[!species$id %in% extinct, ]

  # Synonyms with more than one accepted name are not used
  synonyms <- x[grepl("synonym", x$status) & x$accepted %in% species$id, ]
  synonyms <- unique(data.frame(name = synonyms$name, id = synonyms$accepted))
  synonyms <- synonyms[!synonyms$name %in% synonyms$name[duplicated(synonyms$name)], ]
  synonyms$kingdom <- species$kingdom[match(synonyms$id, species$id)]
  list(species = species, synonyms = synonyms, repeated = repeated)
}

# The same name can be used for an animal and a plant
one.kingdom <- function(taxonomy, kingdom) {
  lapply(taxonomy, function(x) x[x$kingdom == kingdom, ])
}

# Accepted species for each name, with missing values when there is none or when the
# name is repeated. The taxonomy must have only one kingdom
accept.names <- function(x, taxonomy) {
  species <- taxonomy$species
  synonyms <- taxonomy$synonyms
  accepted <- match(x, species$name)
  synonym <- match(synonyms$id[match(x, synonyms$name)], species$id)
  rows <- ifelse(is.na(accepted), synonym, accepted)
  rows[x %in% taxonomy$repeated$name] <- NA
  found <- species[rows, ]
  row.names(found) <- NULL
  found
}

atlas.folder <- function() {
  file <- get.source("Phylogenetic Species Atlas")
  folder <- sub("\\.zip$", "", file)
  if (!dir.exists(folder)) unzip(file, exdir = folder)
  list.dirs(folder, recursive = FALSE)[1]
}

read.atlas.file <- function(file) {
  read.csv(file.path(atlas.folder(), file), colClasses = "character")
}

# Species with sequences in each tree of the atlas and in Open Tree
read.atlas <- function() {
  resolved <- function(x) {
    x[grepl("^(accepted|provisional|synonym)", x$match_type), ]
  }
  basis <- read.atlas.file("registers/coverage_basis.csv")
  molecular <- read.atlas.file("registers/molecular_tips.csv")
  main <- resolved(read.atlas.file("standardized/col_resolution.csv.gz"))
  main <- main[!main$partition %in% molecular$partition |
                 paste(main$partition, main$standardized_id) %in%
                 paste(molecular$partition, molecular$standardized_id), ]

  trees <- read.atlas.file("standardized/metadata.csv")
  other <- resolved(read.atlas.file("standardized/col_resolution_noncanonical.csv"))
  open.tree <- resolved(read.atlas.file("registers/external/opentree16.1_phylo_species_col.csv"))

  x <- rbind(
    data.frame(tree = main$partition, id = main$col_id,
               dated = basis$time_scale[match(main$partition, basis$partition)] == "absolute"),
    data.frame(tree = other$filename, id = other$col_id,
               dated = trees$dated[match(other$filename, trees$filename)] == "TRUE"),
    data.frame(tree = "Open Tree", id = open.tree$col_id, dated = FALSE))
  x$dated[is.na(x$dated)] <- FALSE
  unique(x)
}

# The first Genus_species in each tip label, or only the first word when there is
# no species name
clean.labels <- function(x) {
  x <- gsub("'", "", x)
  x <- sub(".*[Oo]riginal[_ ]label[_ ]-[_ ]", "", x)
  x <- sub("^_+", "", gsub(" ", "_", x))
  pattern <- "^.*?([A-Z][a-z-]+_[a-z][a-z-]{2,}).*$"
  name <- sub(pattern, "\\1", x, perl = TRUE)
  named <- grepl(pattern, x, perl = TRUE) & !grepl("_(aff|nov|spp|ssp)$", name)
  ifelse(named, name, sub("_.*", "", x))
}

# Published dated trees, in millions of years
read.published <- function(taxonomy) {
  trees <- list()
  info <- data.frame()
  add <- function(x, source, reference) {
    x <- structure(unclass(x)[c("edge", "edge.length", "Nnode", "tip.label")], class = "phylo")
    if (is.null(x$edge.length)) return()
    # Trees with most branches of zero length do not have useful ages
    if (mean(x$edge.length == 0) > 0.5) return()
    # Dated trees are rooted, even with more than two groups at the root
    x$root.edge <- 0
    height <- node.depth.edgelength(x)[seq_len(Ntip(x))]
    # Trees in other units or with tips at different ages are not used
    if (anyNA(height) || max(height) < 2 || min(height) < 0.99 * max(height)) return()
    x$tip.label <- clean.labels(x$tip.label)
    trees[[length(trees) + 1]] <<- x
    info <<- rbind(info, data.frame(source = source, reference = reference,
                                    tips = Ntip(x), root = round(max(height), 1)))
  }

  atlas <- read.atlas.file("standardized/metadata.csv")
  atlas <- atlas[atlas$dated == "TRUE", ]
  labels <- read.atlas.file("standardized/dictionary.csv")
  licences <- read.atlas.file("registers/tree_licences.csv")
  files <- strsplit(licences$filenames, "; *")
  links <- rep(licences$source_key, lengths(files))
  names(links) <- basename(unlist(files))
  for (i in seq_len(nrow(atlas))) {
    file <- file.path(atlas.folder(), "standardized", "trees", atlas$filename[i])
    if (!file.exists(file)) next
    x <- read.tree(file)
    x$tip.label <- labels$standardized_name[match(x$tip.label, labels$id)]
    x$tip.label[is.na(x$tip.label)] <- "Unknown"
    add(x, "Phylogenetic Species Atlas",
        paste0(atlas$study[i], ". ", links[atlas$filename[i]]))
  }

  chronograms <- new.env()
  load(get.source("DateLife"), chronograms)
  chronograms <- chronograms$opentree_chronograms$trees
  for (i in seq_along(chronograms))
    add(chronograms[[i]], "DateLife", trimws(names(chronograms)[i]))

  for (i in grep("^Dated tree", sources$source)) {
    large <- new.env()
    load(get.source(sources$source[i]), large)
    add(large[[ls(large)[1]]], sources$source[i], sources$reference[i])
  }

  # The kingdom separates genera with the same name in animals and plants
  genera <- unique(taxonomy$species[c("genus", "kingdom")])
  genera <- genera[!genera$genus %in% genera$genus[duplicated(genera$genus)], ]
  info$kingdom <- sapply(trees, function(x) {
    found <- table(genera$kingdom[match(sub("_.*", "", x$tip.label), genera$genus)])
    if (length(found) == 0) "" else names(which.max(found))
  })

  # Species of the trees that the atlas does not count. The names of all the
  # trees are matched together because each search is slow
  coverage <- lapply(c("Animalia", "Plantae"), function(kingdom) {
    extra <- which(info$source != "Phylogenetic Species Atlas" & info$kingdom == kingdom)
    labels <- lapply(trees[extra], function(x) grep("_", x$tip.label, value = TRUE))
    x <- data.frame(tree = rep(paste("Published", extra), lengths(labels)),
                    label = unlist(labels))
    names <- unique(x$label)
    id <- accept.names(sub("_", " ", names), one.kingdom(taxonomy, kingdom))$id
    x$id <- id[match(x$label, names)]
    unique(data.frame(x[!is.na(x$id), c("tree", "id")], dated = TRUE))
  })
  list(trees = trees, info = info, coverage = do.call(rbind, coverage))
}
