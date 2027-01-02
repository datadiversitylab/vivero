# Find the sequences of a group in GenBank and prepare its data

# GenBank fails from time to time
retry <- function(action, times = 4) {
  for (i in seq_len(times)) {
    result <- tryCatch(action(), error = function(e) e)
    if (!inherits(result, "error")) return(result)
    message("Trying again: ", conditionMessage(result))
    Sys.sleep(30 * i)
  }
  stop(result)
}

# One search per gene, with all of its names and up to 40 organisms. The result has
# the accepted name of each sequence
find.accessions <- function(organisms, genes, taxonomy, limit) {
  titles <- strsplit(genes$names, ";")
  names(titles) <- genes$gene
  parts <- split(organisms, ceiling(seq_along(organisms) / 40))
  found <- lapply(seq_along(titles), function(i) {
    do.call(rbind, lapply(parts, function(part) {
      # An incomplete list is searched again, and accepted only in the last attempt
      attempt <- 0
      x <- retry(function() {
        attempt <<- attempt + 1
        withCallingHandlers(
          acc.table.retrieve(clades = part, genes = titles[i], speciesLevel = FALSE,
                             combine = TRUE, maxSeqs = limit),
          warning = function(w) {
            if (attempt < 4 && grepl("sequences were retrieved", conditionMessage(w)))
              stop(conditionMessage(w), call. = FALSE)
          })
      })
      if (NROW(x) == 0) NULL else x
    }))
  })
  found <- do.call(rbind, found)
  if (is.null(found)) return(NULL)
  found <- found[!duplicated(found[c("gene", "Acc")]), ]
  cbind(found[c("Species", "Acc", "AccVersion", "gene", "Length")],
        accept.names(found$Species, taxonomy))
}

# Most common length of each gene, usually the part that most studies sequence
usual.lengths <- function(x) {
  if (nrow(x) == 0) return(numeric())
  tapply(x$Length, x$gene, function(y) as.numeric(names(which.max(table(y)))))
}

# The reason is empty for the candidates. There are two for each species and gene,
# the longest and the one with the closest length to the usual one
check.accessions <- function(x, genes, rank, groups, usual = NULL) {
  longest <- as.numeric(genes$max_length[match(x$gene, genes$gene)])
  repeated <- x$Acc %in% x$Acc[duplicated(x$Acc)]

  x$reason <- ""
  x$reason[x$Length > longest] <- "Too long"
  x$reason[x$Length < rule("min_length")] <- "Too short"
  # Records of the internal transcribed spacers also mention 18S and 28S
  x$reason[repeated & x$gene != "ITS"] <- "More than one gene"
  x$reason[!x[[rank]] %in% groups] <- "Not in the group"
  x$reason[is.na(x$name)] <- "Name not in the Catalogue of Life"

  valid <- x$reason == ""
  if (is.null(usual)) usual <- usual.lengths(x[valid, ])
  first <- function(x) !duplicated(x[c("gene", "name", "reason")])
  x <- x[order(x$reason != "", x$gene, x$name, -x$Length, x$Acc), ]
  longest <- first(x)
  distance <- abs(x$Length - usual[x$gene])
  closest <- order(x$gene, x$name, distance, x$Acc)
  closest <- seq_len(nrow(x)) %in% closest[first(x[closest, ])]
  x$reason[x$reason == "" & !longest & !closest] <- "Another sequence was chosen"
  row.names(x) <- NULL
  x
}

# Keep one candidate for each species and gene, the one with more sites in the part
# of the gene that most species have
choose.candidates <- function(accessions, downloaded) {
  for (gene in names(downloaded)) {
    sequences <- downloaded[[gene]]
    names(sequences) <- sub(" .*", "", names(sequences))
    rows <- which(accessions$reason == "" & accessions$gene == gene)
    accessions$reason[rows[!accessions$Acc[rows] %in% names(sequences)]] <- "Not downloaded"
    rows <- which(accessions$reason == "" & accessions$gene == gene)
    if (!anyDuplicated(accessions$name[rows])) next
    aligned <- sq.aln(sqs.object = list(Sequences = list(gene = list(Renamed = sequences))))
    sites <- as.character(as.matrix(aligned$gene$Aln.Original)) != "-"
    common <- colMeans(sites) >= 0.5
    n <- rowSums(sites[, common, drop = FALSE])[accessions$Acc[rows]]
    rows <- rows[order(-n, -accessions$Length[rows])]
    worse <- rows[duplicated(accessions$name[rows])]
    accessions$reason[worse] <- "Another sequence was chosen"
  }
  accessions
}

# Gene names in GenBank that are common in the group but are not in genes.csv
find.other.genes <- function(group) {
  simple <- function(x) gsub("[^a-z0-9]", "", tolower(x))
  known <- simple(unlist(strsplit(c(genes$names, genes$products), ";")))
  x <- tryCatch(gene.sampling.retrieve(group, speciesSampling = FALSE),
                error = function(e) NULL)
  if (NROW(x) == 0) return(NULL)
  x$known <- simple(x$Gene) %in% known
  x
}

# Coverage of a group, and the rule that it does not pass
measure.group <- function(x, used, listed, targets) {
  used <- used[used$reason == "", ]
  targets <- targets[targets$gene %in% used$gene, ]
  x$sequenced <- length(unique(used$name))
  x$sequenced_percent <- percent(x$sequenced, nrow(listed))
  x$genera_percent <- percent(length(unique(used$genus)), length(unique(listed$genus)))
  x$genes <- nrow(targets)
  x$nuclear_genes <- sum(targets$genome == "nuclear")
  x
}

failed.rule <- function(x) {
  if (x$genes < rule("min_genes")) return("Too few genes")
  if (x$nuclear_genes < rule("min_nuclear")) return("No nuclear genes")
  if (x$sequenced_percent < rule("min_sequenced") && x$sequenced < rule("enough_sequenced"))
    return("Few species with sequences")
  if (x$sequenced < rule("min_tips")) return("Too few species for a tree")
  if (x$genera_percent < rule("min_genera")) return("Few genera with sequences")
  ""
}

# List the sequences of one group in GenBank, without downloading them. GenBank can
# have the genera in another family, so they are also in the search
search.group <- function(x, taxonomy) {
  genera <- unique(taxonomy$species$genus[taxonomy$species[[x$rank]] == x$group])
  targets <- genes[grepl(x$kingdom, genes$kingdom), ]
  list(accessions = find.accessions(unique(c(x$group, genera)), targets, taxonomy, 100000))
}

# Check if the sequences of one group are enough for a tree
evaluate.group <- function(x, accessions, taxonomy) {
  listed <- taxonomy$species[taxonomy$species[[x$rank]] == x$group, ]
  targets <- genes[grepl(x$kingdom, genes$kingdom), ]
  x$status <- "waiting"
  if (is.null(accessions)) {
    x$reason <- "No sequences of our genes"
    return(list(row = x))
  }
  accessions$name[!accessions$id %in% taxonomy$species$id] <- NA
  accessions <- check.accessions(accessions, targets, x$rank, x$group)
  used <- accessions$reason == ""
  sequenced <- unique(accessions[used, c("gene", "name", "genus")])
  n.species <- table(sequenced$gene)
  n.genera <- table(unique(sequenced[c("gene", "genus")])$gene)
  in.species <- percent(n.species, length(unique(sequenced$name))) >= rule("min_gene_coverage")
  # With fewer than four genera, one or two of them could be half of the total
  in.genera <- n.genera >= 4 &
    percent(n.genera, length(unique(sequenced$genus))) >= rule("min_gene_genera")
  common <- names(n.species)[n.species >= 4 & (in.species | in.genera)]
  accessions$reason[used & !accessions$gene %in% common] <- "Gene with few species"
  targets <- targets[targets$gene %in% common, ]
  x <- measure.group(x, accessions, listed, targets)
  x$reason <- failed.rule(x)
  if (x$reason == "") x$status <- "enough data"
  list(row = x, accessions = accessions, targets = targets)
}

# Collect everything needed to build the tree of one group. Returns its row
prepare.group <- function(found, taxonomy, view) {
  x <- found$row
  accessions <- found$accessions
  targets <- found$targets
  folder <- file.path("work", x$rank, x$group)
  data <- file.path(folder, "data")
  unlink(data, recursive = TRUE)
  dir.create(file.path(data, "sequences"), recursive = TRUE)
  wait <- function(reason) {
    x$status <- "waiting"
    x$reason <- reason
    x
  }

  listed <- taxonomy$species[taxonomy$species[[x$rank]] == x$group, ]
  other <- find.other.genes(x$group)
  if (!is.null(other))
    write.csv(other, file.path(data, "genes_in_genbank.csv"), row.names = FALSE)

  usual <- usual.lengths(accessions[accessions$reason == "", ])
  relatives <- find.relatives(x, taxonomy, view, targets, usual)
  if (length(unique(relatives$name)) < 2) return(wait("No relatives with sequences"))
  accessions$role <- "group"
  accessions <- rbind(accessions, relatives)
  used <- accessions[accessions$reason == "", ]

  # The tree is the same when nothing changed since the last version
  inputs <- c(sort(paste(used$gene, used$name, used$AccVersion, used$role)),
              paste(rules$rule, rules$value)[rules$rule != "rank"],
              paste(sources$source, sources$version))
  writeLines(inputs, file.path(data, "inputs.txt"))
  old <- file.path("groups", x$rank, x$group, "data", "inputs.txt")
  if (file.exists(old) && identical(readLines(old), inputs)) {
    x$status <- "released"
    x$reason <- "No changes"
    return(x)
  }

  downloaded <- retry(function() sq.retrieve.indirect(used[c("Species", "Acc", "gene")]))
  accessions <- choose.candidates(accessions, downloaded)
  used <- accessions[accessions$reason == "", ]
  downloaded <- lapply(downloaded, function(y) y[sub(" .*", "", names(y)) %in% used$Acc])
  x <- measure.group(x, accessions[accessions$role == "group", ], listed, targets)
  if (failed.rule(x) != "") return(wait(failed.rule(x)))

  found <- used[!duplicated(used$Species), ]
  curated <- sq.curate(filterTaxonomicCriteria = ".", sqs.object = downloaded, minSeqs = 4,
                       taxonomy = data.frame(name = found$Species, species = found$name,
                                             found[c("kingdom", "phylum", "class", "order",
                                                     "family", "genus")]))
  sequences <- Filter(Negate(is.null), curated$Sequences)
  for (gene in names(sequences))
    write.FASTA(sequences[[gene]]$Renamed,
                file.path(data, "sequences", paste0(gene, ".fasta")))

  # Record the sequences that did not arrive
  label <- gsub(" ", "_", accessions$name)
  arrived <- unlist(lapply(names(sequences), function(gene) {
    paste(gene, names(sequences[[gene]]$Renamed))
  }))
  lost <- accessions$reason == "" & !paste(accessions$gene, label) %in% arrived
  accessions$reason[lost] <- "Not downloaded"
  write.csv(accessions, file.path(data, "accessions.csv"), row.names = FALSE)

  tips <- accessions[accessions$reason == "", ]
  tips <- tips[!duplicated(tips$name), ]
  tips <- data.frame(label = gsub(" ", "_", tips$name),
                     tips[c("role", "id", "genus", "family", "superfamily", "order",
                            "class", "phylum", "kingdom")])
  write.csv(tips, file.path(data, "taxonomy.csv"), row.names = FALSE)
  write.csv(listed[order(listed$name), c("name", "genus", "family")],
            file.path(folder, "species.csv"), row.names = FALSE)
  if (!"outgroup" %in% tips$role) return(wait("No sequences for the outgroup"))

  settings <- c(rank = x$rank, group = x$group, version = release,
                outgroup = tips$label[tips$role == "outgroup"],
                genes = paste(names(sequences), collapse = ";"),
                bootstrap = rule("bootstrap"), trees = rule("trees"),
                min_nodes = rule("min_nodes"), clock_sd = rule("clock_sd"),
                clock_sd_high = rule("clock_sd_high"), seed = rule("seed"),
                min_length = rule("min_length"), genbank_date = format(Sys.Date()))
  write.csv(data.frame(setting = names(settings), value = settings),
            file.path(data, "settings.csv"), row.names = FALSE)
  saveRDS(match.published(view, tips, x$rank, x$group), file.path(folder, "published.rds"))
  x$status <- "ready"
  x$reason <- ""
  x
}
