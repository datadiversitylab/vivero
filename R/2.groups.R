# Find the groups that do not have a dated tree

rule <- function(name) {
  as.numeric(rules$value[rules$rule == name])
}

percent <- function(x, total) round(100 * x / total, 1)

# One row per group, with the reason when it is not selected
find.groups <- function(rank, taxonomy, coverage) {
  species <- taxonomy$species[taxonomy$species[[rank]] != "", ]
  places <- unique(data.frame(group = species[[rank]], family = species$family,
                              kingdom = species$kingdom))
  first <- species[!duplicated(species[[rank]]), ]
  size <- table(species[[rank]])
  groups <- data.frame(rank = rank, group = names(size), species = as.vector(size))
  columns <- c("kingdom", "phylum", "class", "order")
  groups[columns] <- first[match(groups$group, first[[rank]]), columns]
  # The same name in two places is not a single group
  repeated <- places$group[duplicated(places$group)]
  groups <- groups[!groups$group %in% repeated & groups$species >= rule("min_species"), ]

  x <- data.frame(group = species[[rank]][match(coverage$id, species$id)], coverage)
  x <- x[x$group %in% groups$group, ]
  in.trees <- table(unique(x[c("group", "id")])$group)
  dated <- x[x$dated, ]
  dated <- apply(table(dated$group, dated$tree), 1, max)

  n.trees <- as.vector(in.trees[groups$group])
  n.dated <- dated[groups$group]
  groups$dated_percent <- percent(ifelse(is.na(n.dated), 0, n.dated), groups$species)
  groups$trees_percent <- percent(ifelse(is.na(n.trees), 0, n.trees), groups$species)

  groups$status <- "selected"
  groups$reason <- ""
  has.tree <- groups$dated_percent >= rule("max_dated")
  groups$status[has.tree] <- "not selected"
  groups$reason[has.tree] <- "Already in a published dated tree"
  too.large <- !has.tree & groups$species > rule("max_species")
  groups$status[too.large] <- "not selected"
  groups$reason[too.large] <- "Too many species"
  row.names(groups) <- NULL
  groups
}
