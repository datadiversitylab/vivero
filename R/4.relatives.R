# Choose the relatives of a group and find the published trees that include them

# Published trees of one kingdom, with the family or genus of each tip
make.view <- function(rank, kingdom, taxonomy, published) {
  species <- taxonomy$species[taxonomy$species$kingdom == kingdom, ]
  places <- unique(species[c("genus", "family", "superfamily", "order", "class", "phylum")])
  places <- places[places$genus != "" & places$family != "", ]
  places <- places[!places$genus %in% places$genus[duplicated(places$genus)], ]
  keep <- which(published$info$kingdom == kingdom)
  genera <- lapply(published$trees[keep], function(x) sub("_.*", "", x$tip.label))
  units <- lapply(genera, function(x) places[[rank]][match(x, places$genus)])
  list(rank = rank, places = places, trees = published$trees[keep],
       info = published$info[keep, ], genera = genera, units = units,
       unit.count = table(unlist(lapply(units, unique))),
       genus.count = table(unlist(lapply(genera, unique))),
       genus.size = table(species$genus))
}

counts <- function(x, wanted) {
  n <- as.vector(x[wanted])
  ifelse(is.na(n), 0, n)
}

tips.below <- function(tree, node) {
  while (any(node > Ntip(tree))) {
    inner <- node[node > Ntip(tree)]
    node <- c(node[node <= Ntip(tree)], tree$edge[tree$edge[, 1] %in% inner, 2])
  }
  node
}

parent <- function(tree, node) tree$edge[match(node, tree$edge[, 2]), 1]

# Up to four steps from the group to the root. Each one has the families (or
# genera) that join the group in the dated tree with most of its genera. The
# classification completes the steps that are missing. Relatives are from the same
# class, and the phylum is only used when there are not enough of them
find.steps <- function(group, view) {
  steps <- list()
  seen <- group
  best <- NULL
  own <- view$places[view$places[[view$rank]] == group, ]
  level <- if (any(own$class != "")) "class" else "phylum"
  close <- view$places[[view$rank]][view$places[[level]] %in% own[[level]]]
  for (i in seq_along(view$trees)) {
    own <- which(view$units[[i]] == group)
    if (length(own) == 0) next
    tree <- view$trees[[i]]
    node <- if (length(own) == 1) own else getMRCA(tree, own)
    inside <- tips.below(tree, node)
    units <- view$units[[i]][inside]
    # The group cannot be scattered among others
    if (mean(units[!is.na(units)] == group) < 0.5) next
    score <- c(length(unique(view$genera[[i]][own])), Ntip(tree))
    if (is.null(best) || score[1] > best$score[1] ||
        (score[1] == best$score[1] && score[2] > best$score[2]))
      best <- list(score = score, tree = tree, units = view$units[[i]],
                   node = node, inside = inside)
  }

  if (!is.null(best)) {
    node <- best$node
    inside <- best$inside
    while (length(steps) < 4) {
      node <- parent(best$tree, node)
      if (is.na(node)) break
      now <- tips.below(best$tree, node)
      new <- setdiff(intersect(best$units[setdiff(now, inside)], close), c(seen, NA, ""))
      inside <- now
      if (length(new) > 0) steps[[length(steps) + 1]] <- new
      seen <- c(seen, new)
    }
  }

  own <- view$places[view$places[[view$rank]] == group, ]
  for (level in c("family", "superfamily", "order", "class", "phylum")) {
    if (level == "phylum" && length(steps) > 1) break
    place <- setdiff(own[[level]], "")
    new <- setdiff(view$places[[view$rank]][view$places[[level]] %in% place], c(seen, ""))
    if (length(steps) == 4 || length(new) == 0) next
    steps[[length(steps) + 1]] <- new
    seen <- c(seen, new)
  }

  # Common names in published trees come first
  lapply(steps, function(new) {
    size <- table(view$places[[view$rank]])
    new[order(-counts(view$unit.count, new), -counts(size, new), new)]
  })
}

# Two families per step, with three species from each one in the first step, and one
# outgroup from the last step
find.relatives <- function(x, taxonomy, view, targets, usual) {
  steps <- find.steps(x$group, view)
  chosen <- NULL
  for (i in seq_along(steps)) {
    wanted <- if (i == length(steps) && i > 1) 1 else 2
    n <- 0
    for (unit in head(steps[[i]], 8)) {
      genera <- view$places$genus[view$places[[view$rank]] == unit]
      genera <- genera[order(-counts(view$genus.count, genera),
                             -counts(view$genus.size, genera), genera)]
      found <- find.accessions(head(genera, 3), targets, taxonomy, 2000)
      if (is.null(found)) next
      found <- check.accessions(found, targets, view$rank, unit, usual)
      good <- found[found$reason == "", ]
      if (nrow(good) == 0) next
      # The species with more genes, and then with more sites
      n.genes <- tapply(good$gene, good$name, function(y) length(unique(y)))
      sites <- tapply(good$Length, good$name, sum)
      if (max(n.genes) < rule("min_genes")) next
      best <- names(n.genes)[order(-n.genes, -sites)]
      best <- best[n.genes[best] >= rule("min_genes")]
      best <- best[order(duplicated(good$genus[match(best, good$name)]))]
      good <- good[good$name %in% head(best, if (i == 1) 3 else 1), ]
      good$role <- "relative"
      good$step <- i
      chosen <- rbind(chosen, good)
      n <- n + 1
      if (n == wanted) break
    }
  }
  if (is.null(chosen)) return(NULL)
  last <- chosen$name[chosen$step == max(chosen$step)][1]
  chosen$role[chosen$name == last] <- "outgroup"
  chosen$step <- NULL
  chosen
}

# Small versions of the published trees with the same tips as ours. A family has
# one tip per genus, a genus has one tip per species, and each relative has the tip
# of its genus. When no genus of its family is there, the first relative has the tip
# of the family. Trees with only the relatives are also used
match.published <- function(view, tips, rank, group) {
  own <- tips[tips$role == "group", ]
  own <- if (rank == "family") unique(own$genus) else own$label
  relatives <- tips[tips$role != "group", ]
  trees <- list()
  used <- keys <- NULL
  for (i in seq_along(view$trees)) {
    tree <- view$trees[[i]]
    genera <- view$genera[[i]]
    units <- view$units[[i]]
    old <- if (rank == "family") genera else tree$tip.label
    new <- rep(NA_character_, Ntip(tree))
    inside <- units %in% group & old %in% own
    new[inside] <- old[inside]
    for (unit in unique(relatives[[rank]])) {
      same <- relatives[relatives[[rank]] == unit, ]
      found <- match(genera, same$genus)
      if (all(is.na(found))) found[units %in% unit] <- 1
      new[!is.na(found)] <- same$label[found[!is.na(found)]]
    }
    if (length(unique(new[!is.na(new)])) < 3) next
    tree$tip.label <- ifelse(is.na(new), "", new)
    tree <- keep.tip(tree, which(!is.na(new)))
    tree$root.edge <- 0

    # Keep one tip for each name, or none if the name is in several places
    keep <- unlist(lapply(unique(tree$tip.label), function(label) {
      same <- which(tree$tip.label == label)
      if (is.monophyletic(tree, same)) same[1] else NULL
    }))
    if (length(keep) < 3) next
    tree <- keep.tip(tree, keep)
    tree$root.edge <- NULL

    # Some trees are in more than one source or reuse the ages of another one
    key <- paste(c(sort(tree$tip.label), round(sort(branching.times(tree)), 1)),
                 collapse = " ")
    if (key %in% keys) next
    keys <- c(keys, key)
    trees[[length(trees) + 1]] <- tree
    used <- rbind(used, cbind(view$info[i, ], has_group = any(tree$tip.label %in% own)))
  }

  if (length(trees) == 0) return(list(trees = trees, info = used))
  # One tree per study, the one with more of our tips
  keep <- order(-sapply(trees, Ntip))
  keep <- sort(keep[!duplicated(used$reference[keep])])
  trees <- trees[keep]
  class(trees) <- "multiPhylo"
  list(trees = trees, info = used[keep, ])
}
