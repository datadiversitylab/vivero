# Write the website again from the last run, for example after a change in site

doi <- ""           # DOI for all the versions, from Zenodo

library(ape)
library(phruta)
invisible(Sys.setlocale("LC_COLLATE", "C"))
for (file in list.files("R", full.names = TRUE)) source(file)
read.text <- function(file) read.csv(file, colClasses = "character")
rules <- read.text("rules.csv")
sources <- read.text("sources.csv")
release <- tail(read.text("register/runs.csv")$version, 1)

make.site(read.group("register/decisions.csv"), read.released())
message("The website is in docs")
