# Write the website in docs from the files of each group

fill <- function(template, values) {
  text <- paste(readLines(file.path("site", template)), collapse = "\n")
  for (name in names(values))
    text <- gsub(paste0("{{", name, "}}"), values[[name]], text, fixed = TRUE)
  text
}

safe <- function(x) {
  x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
  gsub(">", "&gt;", gsub("<", "&lt;", x, fixed = TRUE), fixed = TRUE)
}

# Empty cells of the register are read as NA when the whole column is empty
blank <- function(x) ifelse(is.na(x), "", as.character(x))

big <- function(x) format(x, big.mark = ",", trim = TRUE)

make.table <- function(x, attributes = "") {
  number <- ifelse(sapply(x, is.numeric), " class=\"number\"", "")
  head <- paste0("<th", number, ">", names(x), "</th>", collapse = "")
  cells <- lapply(seq_along(x), function(i) {
    paste0("<td", number[i], ">", ifelse(is.na(x[[i]]), "", as.character(x[[i]])), "</td>")
  })
  rows <- do.call(paste0, cells)
  paste0("<div class=\"table\"><table>\n<tr>", head, "</tr>\n",
         paste0("<tr", attributes, ">", rows, "</tr>", collapse = "\n"), "\n</table></div>")
}

write.page <- function(file, title, content, root = "") {
  text <- fill("layout.html", list(title = title, root = root, release = release,
                                   content = content))
  writeLines(text, file.path("docs", file))
}

make.citation <- function(group = NULL) {
  paste0("Rom&aacute;n-Palacios, C. (", substr(release, 1, 4), "). Vivero: phylogenies for ",
         "groups without a dated tree. Version ", release, ". ",
         if (!is.null(group)) paste0("Tree of ", group, ". "),
         if (doi != "") paste0("https://doi.org/", doi) else
           "https://github.com/datadiversitylab/vivero")
}

age.label <- function(studies, ages.from) {
  number <- ifelse(studies == 1, "one study", paste(studies, "studies"))
  ifelse(ages.from == "none", "No ages yet",
         ifelse(ages.from == "relatives", paste0("Ages from relatives only (", number, ")"),
                paste("Ages from", number)))
}

# Summary tree with the interval of each age and the nodes with high support
plot.group <- function(folder, file) {
  tree <- ladderize(read.tree(file.path(folder, "tree.tre")))
  dated <- file.exists(file.path(folder, "ages.csv"))
  png(file, width = 9, height = max(4, 0.17 * Ntip(tree) + 1), units = "in", res = 150)
  on.exit(dev.off())
  par(mar = c(3, 0.5, 0.5, 0.5))
  plot(tree, cex = 0.7, edge.color = "#5d6b63",
       label.offset = 0.01 * max(node.depth.edgelength(tree)))
  position <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  nodes <- Ntip(tree) + seq_len(tree$Nnode)
  x <- position$xx[nodes]
  y <- position$yy[nodes]
  if (dated) {
    axisPhylo(col.axis = "#5d6b63", col = "#5d6b63", cex.axis = 0.8)
    ages <- read.csv(file.path(folder, "ages.csv"))[-1, ]
    today <- max(position$xx[seq_len(Ntip(tree))])
    segments(pmax(today - ages$upper, position$x.lim[1]), y, today - ages$lower, y,
             col = "#2f6b4a55", lwd = 5)
  } else {
    add.scale.bar(cex = 0.8)
  }
  high <- as.numeric(tree$node.label) >= 95
  high[1] <- FALSE
  points(x[high], y[high], pch = 19, cex = 0.7, col = "#2f6b4a")
}

# Link to the list of families with a search or a filter
link <- function(text, ..., root = "") {
  values <- c(...)
  query <- paste0(names(values), "=", vapply(values, URLencode, "", reserved = TRUE),
                  collapse = "&amp;")
  paste0("<a href=\"", root, "families.html?", query, "\">", text, "</a>")
}

make.group.page <- function(x, all, trees) {
  folder <- file.path("groups", x$rank, x$group)
  dir.create(file.path("docs", x$rank), showWarnings = FALSE)
  plot.group(folder, file.path("docs", x$rank, paste0(x$group, ".png")))
  place <- paste("https://github.com/datadiversitylab/vivero", c("raw", "tree"), release,
                 folder, sep = "/")
  dated <- x$ages_from != "none"
  mixed <- switch(x$monophyly, Monophyletic = "",
    Uncertain = paste0("<p>Our data cannot tell if ", x$group, " is monophyletic.</p>"),
    paste0("<p>Species of other groups are inside ", x$group, " in our tree, with at least ",
           "95% support. We only show the species of ", x$group, ".</p>"))
  labels <- c(age.label(x$studies, x$ages_from),
              if (x$monophyly == "Uncertain") "Monophyly is uncertain" else x$monophyly)
  doubt <- c(FALSE, x$monophyly != "Monophyletic")
  within <- c(if (blank(x$phylum) != "") link(x$phylum, phylum = x$phylum, root = "../"),
              if (blank(x$class) != "") link(x$class, search = x$class, root = "../"),
              if (blank(x$order) != "") link(x$order, search = x$order, root = "../"))
  species <- read.csv(file.path(folder, "species.csv"))
  missing <- species[species$genes %in% c(NA, ""), ]
  absent <- if (nrow(missing) == 0) "All the species are in the tree." else
    paste0("<details><summary>", nrow(missing), " species are missing because they do not have ",
           "sequences that pass our rules</summary><p><em>",
           paste(missing$name, collapse = ", "), "</em></p></details>")
  
  # Trees of the genera of a family, or of the family of a genus
  others <- all[all$group != x$group & (all$group == x$family | all$family == x$group), ]
  related <- if (nrow(others) == 0) "" else
    paste0("<p>See also: ", paste0("<a href=\"../", others$rank, "/", others$group, ".html\">",
                                   others$group, "</a>", collapse = ", "), ".</p>")
  studies <- if (!dated) "" else {
    used <- read.csv(file.path(folder, "data", "published_trees.csv"))
    paste0("<h2>Studies with the ages</h2>\n",
           if (x$ages_from == "relatives")
             paste0("<p>These studies do not include ", x$group, ". They have the ages of its ",
                    "relatives, and the ages inside the group depend more on our sequences.</p>\n"),
           "<ul>",
           paste0("<li>", safe(unique(used$reference)), "</li>", collapse = "\n"), "</ul>")
  }
  
  content <- fill("group.html", list(
    group = x$group, mixed = mixed,
    place = paste0("A ", x$rank, " in ", paste(within, collapse = ", "),
                   ". Built in version ", x$version, "."),
    labels = paste0("<span class=\"label", ifelse(doubt, " doubt", ""), "\">", labels,
                    "</span>", collapse = " "),
    sampled = x$sampled, species = x$species, one.gene = x$one_gene,
    genera = length(strsplit(x$genera, " ")[[1]]),
    n.genes = length(strsplit(x$genes, ";")[[1]]), supported = x$supported,
    crown = if (dated) paste0("<div><dt>Age of the group</dt><dd>", x$crown,
                              " Ma</dd></div>") else "",
    caption = if (dated)
      paste("Summary tree, in millions of years. The bars are the 95% intervals of the ages and",
            "the points are the nodes with at least 95% support.") else
              "Best tree without ages. The points are the nodes with at least 95% support.",
    trees = trees, differ = if (dated) "relationships and ages" else "relationships",
    ages = if (dated) paste0("The <a href=\"", place[1], "/ages.csv\">table of ages</a> has the ",
                             "interval of each node. ") else "",
    address = place[1], folder = place[2], genes = gsub(";", ", ", x$genes), missing = absent,
    related = related, studies = studies, citation = make.citation(x$group)))
  write.page(file.path(x$rank, paste0(x$group, ".html")), paste(x$group, "- Vivero"), content,
             root = "../")
}

# The reason of each group without a tree, with the values of the rules
make.details <- function(x) {
  details <- blank(x$reason)
  tell <- function(reason, text) {
    i <- blank(x$reason) == reason
    details[i] <<- text[i]
  }
  tell("Too few genes",
       paste0(ifelse(x$genes %in% 1, "Only one gene has", "None of our genes has"),
              " enough species, and it needs ", rule("min_genes")))
  tell("No nuclear genes", paste("It has", x$genes, "genes, and none of them is nuclear"))
  tell("Few species with sequences",
       paste0(x$sequenced_percent, "% of its species have sequences, and it needs ",
              rule("min_sequenced"), "% or ", rule("enough_sequenced"), " species"))
  tell("Too few species for a tree",
       paste0("It has ", x$sequenced, " species with sequences, and it needs ",
              rule("min_tips")))
  tell("Few genera with sequences",
       paste0(x$genera_percent, "% of its genera have sequences, and it needs ",
              rule("min_genera"), "%"))
  tell("No relatives with sequences",
       rep("Its relatives do not have enough sequences", nrow(x)))
  tell("Already in a published dated tree",
       paste0("A published dated tree has ", x$dated_percent, "% of its species"))
  tell("Too many species",
       paste0("It has ", big(x$species), " species, and our limit is ",
              big(rule("max_species"))))
  details[x$status == "enough data"] <- "It has enough sequences, and the tree is next"
  details[x$status == "error"] <- "The pipeline stopped"
  details
}

# One row per group, first the ones with a tree
make.list <- function(x, groups) {
  found <- match(paste(x$rank, x$group), paste(groups$rank, groups$group))
  tree <- groups[found, ]
  has.tree <- !is.na(found)
  status <- rep("Not yet", nrow(x))
  status[x$reason %in% "Already in a published dated tree"] <- "Published tree"
  status[x$reason %in% "Too many species"] <- "Too large"
  status[has.tree] <- "Tree"
  ages <- ifelse(has.tree, ifelse(tree$ages_from == "none", "No", "Yes"), "")
  details <- ifelse(has.tree,
                    paste0(tree$sampled, " of ", tree$species, " species, ",
                           lengths(strsplit(blank(tree$genes), ";")), " genes, ",
                           tolower(age.label(tree$studies, tree$ages_from)),
                           ifelse(tree$monophyly == "Monophyletic", "",
                                  ifelse(tree$monophyly == "Uncertain",
                                         ", monophyly is uncertain", ", not monophyletic"))),
                    make.details(x))
  words <- paste(x$group, blank(x$kingdom), blank(x$phylum), blank(x$class),
                 blank(x$order), blank(tree$genera))
  rows <- data.frame(
    Family = ifelse(has.tree, paste0("<a href=\"", x$rank, "/", x$group, ".html\">",
                                     x$group, "</a>"), x$group),
    Phylum = blank(x$phylum), Class = blank(x$class), Status = status, Details = details)
  attributes <- paste0(" data-search=\"", words, "\" data-status=\"", status,
                       "\" data-phylum=\"", blank(x$phylum), "\" data-ages=\"", ages,
                       "\" data-monophyly=\"", blank(tree$monophyly), "\"")
  first <- order(!has.tree, x$group)
  list(table = make.table(rows[first, ], attributes[first]), status = status)
}

# Number of trees in the largest phyla
make.bars <- function(phylum) {
  n <- sort(table(phylum), decreasing = TRUE)
  top <- head(n, 8)
  others <- sum(n) - sum(top)
  bar <- function(name, n) {
    paste0("<li><span>", name, "</span><span><i style=\"width:", round(100 * n / max(top)),
           "%\"></i></span><span>", n, "</span></li>")
  }
  names <- vapply(names(top), function(x) link(x, status = "Tree", phylum = x), "")
  paste(c("<ul class=\"bars\">", bar(names, as.vector(top)),
          if (others > 0) bar("Others", others), "</ul>"), collapse = "\n")
}

make.site <- function(decisions, groups) {
  unlink("docs", recursive = TRUE)
  dir.create("docs")
  file.create("docs/.nojekyll")
  file.copy(file.path("site", c("style.css", "families.js", "logo.png")), "docs")
  trees <- rule("trees")
  for (i in seq_len(NROW(groups))) make.group.page(groups[i, ], groups, trees)

  families <- make.list(decisions, groups)
  phyla <- sort(setdiff(blank(decisions$phylum), ""))
  write.page("families.html", "Families - Vivero", fill("families.html", list(
    table = families$table,
    phyla = paste0("<option>", phyla, "</option>", collapse = "\n"))))

  n <- function(status) sum(families$status == status)
  number <- function(x, text, ...) link(paste(big(x), text), status = "Tree", ...)
  examined <- data.frame(
    Families = c(n("Tree"), n("Not yet"), n("Published tree"), n("Too large")),
    Status = c(link("With a tree", status = "Tree"), link("Not yet", status = "Not yet"),
               link("Published tree", status = "Published tree"),
               link("Too large", status = "Too large")),
    Meaning = c("We built a tree for them.",
                "They do not have enough sequences. We check them again in every version.",
                "Another study already has a dated tree for them.",
                paste("They have more than", big(rule("max_species")), "species.")))
  write.page("index.html", "Vivero", fill("home.html", list(
    trees = trees, citation = make.citation(), n.trees = big(NROW(groups)),
    n.species = big(sum(groups$sampled)),
    n.genera = big(length(unique(unlist(strsplit(as.character(groups$genera), " "))))),
    n.phyla = length(unique(groups$phylum)),
    with.ages = number(sum(groups$ages_from != "none"), "have ages", ages = "Yes"),
    without.ages = number(sum(groups$ages_from == "none"), "only have relationships",
                          ages = "No"),
    monophyletic = number(sum(groups$monophyly == "Monophyletic"), "families are monophyletic",
                          monophyly = "Monophyletic"),
    mixed = number(sum(groups$monophyly == "Not monophyletic"), "are not",
                   monophyly = "Not monophyletic"),
    uncertain = number(sum(groups$monophyly == "Uncertain"), "are uncertain",
                       monophyly = "Uncertain"),
    bars = if (NROW(groups) > 0) make.bars(groups$phylum) else "",
    examined = make.table(examined))))

  reasons <- sort(table(decisions$reason[families$status != "Tree"]), decreasing = TRUE)
  write.page("methods.html", "Methods - Vivero", fill("methods.html", list(
    trees = trees,
    reasons = make.table(data.frame(Reason = names(reasons), Families = as.vector(reasons))),
    rules = make.table(data.frame(Rule = safe(rules$rule), Value = safe(rules$value),
                                  Why = safe(rules$reason), Reference = safe(rules$reference))),
    sources = make.table(data.frame(Source = safe(sources$source), Version = safe(sources$version),
                                    Reference = safe(sources$reference))))))
}
