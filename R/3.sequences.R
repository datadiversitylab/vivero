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

find.accessions <- function(organisms, genes) {
  found <- lapply(seq_len(nrow(genes)), function(i) {
    titles <- strsplit(genes$names[i], ";")[[1]]
    x <- retry(function() {
      acc.table.retrieve(clades = organisms, genes = titles, speciesLevel = FALSE)
    })
    if (NROW(x) == 0) return(NULL)
    x$gene <- genes$gene[i]
    x[!duplicated(x$Acc), ]
  })
  do.call(rbind, found)
}

# The reason is empty for the sequences that are used, one per species and gene
check.accessions <- function(x, genes, taxonomy, kingdom, rank, groups) {
  x <- cbind(x[c("Species", "Acc", "AccVersion", "gene", "Length")],
             accept.names(x$Species, taxonomy, kingdom))
  longest <- as.numeric(genes$max_length[match(x$gene, genes$gene)])
  repeated <- x$Acc %in% x$Acc[duplicated(x$Acc)]

  x$reason <- ""
  x$reason[x$Length > longest] <- "Too long"
  x$reason[x$Length < rule("min_length")] <- "Too short"
  # Records of the internal transcribed spacers also mention 18S and 28S
  x$reason[repeated & x$gene != "ITS"] <- "More than one gene"
  x$reason[!x[[rank]] %in% groups] <- "Not in the group"
  x$reason[is.na(x$name)] <- "Name not in the Catalogue of Life"

  x <- x[order(x$reason != "", x$gene, x$name, -x$Length, x$Acc), ]
  shorter <- x$reason == "" & duplicated(x[c("gene", "name", "reason")])
  x$reason[shorter] <- "Longer sequence available"
  row.names(x) <- NULL
  x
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

# Collect everything needed to build the tree of one group. Returns its row
prepare.group <- function(x, taxonomy, view) {
  folder <- file.path("work", x$rank, x$group)
  data <- file.path(folder, "data")
  unlink(folder, recursive = TRUE)
  dir.create(file.path(data, "sequences"), recursive = TRUE)
  wait <- function(reason) {
    x$status <- "waiting"
    x$reason <- reason
    x
  }

  listed <- taxonomy$species[taxonomy$species$kingdom == x$kingdom, ]
  listed <- listed[listed[[x$rank]] == x$group, ]
  targets <- genes[grepl(x$kingdom, genes$kingdom), ]
  other <- find.other.genes(x$group)
  if (!is.null(other))
    write.csv(other, file.path(data, "genes_in_genbank.csv"), row.names = FALSE)

  accessions <- find.accessions(x$group, targets)
  if (is.null(accessions)) return(wait("No sequences in GenBank"))
  accessions <- check.accessions(accessions, targets, taxonomy, x$kingdom, x$rank, x$group)
  used <- accessions$reason == ""
  per.gene <- table(accessions$gene[used])
  total <- length(unique(accessions$name[used]))
  common <- names(per.gene)[per.gene >= 4 &
                              percent(per.gene, total) >= rule("min_gene_coverage")]
  accessions$reason[used & !accessions$gene %in% common] <- "Gene with few species"
  used <- accessions[accessions$reason == "", ]
  targets <- targets[targets$gene %in% common, ]

  x$sequenced_percent <- percent(length(unique(used$name)), nrow(listed))
  x$genera_percent <- percent(length(unique(used$genus)), length(unique(listed$genus)))
  x$genes <- nrow(targets)
  x$nuclear_genes <- sum(targets$genome == "nuclear")
  write.csv(accessions, file.path(data, "accessions.csv"), row.names = FALSE)
  if (x$genes < rule("min_genes")) return(wait("Too few genes"))
  if (x$nuclear_genes < rule("min_nuclear")) return(wait("No nuclear genes"))
  if (x$sequenced_percent < rule("min_sequenced")) return(wait("Few species with sequences"))
  if (x$genera_percent < rule("min_genera")) return(wait("Few genera with sequences"))

  relatives <- find.relatives(x, taxonomy, view, targets)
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
  missing <- listed[!listed$name %in% gsub("_", " ", tips$label), c("name", "genus", "family")]
  write.csv(missing, file.path(folder, "missing_species.csv"), row.names = FALSE)
  if (!"outgroup" %in% tips$role) return(wait("No sequences for the outgroup"))

  settings <- c(rank = x$rank, group = x$group, version = release,
                outgroup = tips$label[tips$role == "outgroup"],
                genes = paste(names(sequences), collapse = ";"),
                bootstrap = rule("bootstrap"), trees = rule("trees"),
                min_nodes = rule("min_nodes"), clock_sd = rule("clock_sd"),
                clock_sd_high = rule("clock_sd_high"), seed = rule("seed"),
                species = nrow(listed), genbank_date = format(Sys.Date()))
  write.csv(data.frame(setting = names(settings), value = settings),
            file.path(data, "settings.csv"), row.names = FALSE)
  saveRDS(match.published(view, tips, x$rank, x$group), file.path(folder, "published.rds"))
  x$status <- "ready"
  x$reason <- ""
  x
}
