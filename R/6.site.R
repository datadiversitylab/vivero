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

make.table <- function(x) {
  number <- ifelse(sapply(x, is.numeric), " class=\"number\"", "")
  head <- paste0("<th", number, ">", names(x), "</th>", collapse = "")
  cells <- lapply(seq_along(x), function(i) {
    paste0("<td", number[i], ">", ifelse(is.na(x[[i]]), "", as.character(x[[i]])), "</td>")
  })
  rows <- do.call(paste0, cells)
  paste0("<div class=\"table\"><table>\n<tr>", head, "</tr>\n",
         paste0("<tr>", rows, "</tr>", collapse = "\n"), "\n</table></div>")
}

write.page <- function(file, title, content, root = "") {
  text <- fill("layout.html", list(title = title, root = root, release = release,
                                   content = content))
  writeLines(text, file.path("docs", file))
}

make.citation <- function(group = NULL) {
  paste0("Rom&aacute;n-Palacios, C. (", substr(release, 1, 4), "). Vivero: dated trees for ",
         "groups that do not have one. Version ", release, ". ",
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

make.group.page <- function(x, all, trees) {
  folder <- file.path("groups", x$rank, x$group)
  dir.create(file.path("docs", x$rank), showWarnings = FALSE)
  plot.group(folder, file.path("docs", x$rank, paste0(x$group, ".png")))
  place <- paste("https://github.com/datadiversitylab/vivero", c("raw", "tree"), release,
                 folder, sep = "/")
  dated <- x$ages_from != "none"
  mixed <- if (x$monophyletic) "" else
    paste0("<p><span class=\"label\">Not monophyletic</span> Species of other groups are inside ",
           x$group, " in our tree. We only show the species of ", x$group, ".</p>")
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
    group = x$group, place = paste0("A ", x$rank, " in ", x$order, " (", x$class,
                                    "). Built in version ", x$version, "."),
    label = age.label(x$studies, x$ages_from), mixed = mixed, sampled = x$sampled,
    species = x$species, one.gene = x$one_gene,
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

make.site <- function(decisions) {
  unlink("docs", recursive = TRUE)
  dir.create("docs")
  file.create("docs/.nojekyll")
  file.copy("site/style.css", "docs")
  files <- list.files("groups", "^group.csv$", recursive = TRUE, full.names = TRUE)
  groups <- do.call(rbind, lapply(files, read.group))
  trees <- rule("trees")
  
  table <- "<p>The first trees are growing.</p>"
  if (!is.null(groups)) {
    groups <- groups[order(groups$class, groups$order, groups$group), ]
    for (i in seq_len(nrow(groups))) make.group.page(groups[i, ], groups, trees)
    table <- make.table(data.frame(
      Group = paste0("<a href=\"", groups$rank, "/", groups$group, ".html\">", groups$group, "</a>"),
      Class = groups$class, Order = groups$order,
      Species = paste(groups$sampled, "of", groups$species),
      Genes = lengths(strsplit(groups$genes, ";")),
      Ages = age.label(groups$studies, groups$ages_from), Version = as.character(groups$version)))
  }
  write.page("index.html", "Vivero", fill("home.html", list(
    trees = trees, table = table, citation = make.citation())))
  
  few <- sum(decisions$status == "waiting")
  waiting <- decisions[decisions$status %in% c("enough data", "error"), ]
  waiting$reason[waiting$status == "enough data"] <- "It has enough sequences, and the tree is next"
  waiting$reason[waiting$status == "error"] <- "The pipeline stopped"
  table <- "<p>There are no groups waiting.</p>"
  if (nrow(waiting) > 0)
    table <- make.table(data.frame(Group = waiting$group, Species = waiting$species,
                                   Reason = safe(waiting$reason)))
  write.page("waiting.html", "Not yet - Vivero", fill("waiting.html", list(
    table = table, few = few)))
  
  write.page("methods.html", "Methods - Vivero", fill("methods.html", list(
    trees = trees,
    rules = make.table(data.frame(Rule = safe(rules$rule), Value = safe(rules$value),
                                  Why = safe(rules$reason), Reference = safe(rules$reference))),
    sources = make.table(data.frame(Source = safe(sources$source), Version = safe(sources$version),
                                    Reference = safe(sources$reference))))))
}