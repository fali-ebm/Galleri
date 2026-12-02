# Word (.docx) version of the DDW 2027 burden abstract: title, body, a native Word table
# and the figure. Uses pandoc (via rmarkdown) so it needs no extra R packages.
# Run after tools/ddw_figures.R:   Rscript tools/ddw_word.R
Sys.setlocale("LC_CTYPE", "C.UTF-8")
suppressPackageStartupMessages(library(data.table))
out <- "outputs/ddw"; tmp <- tempfile("ddw"); dir.create(tmp)

title <- paste("The Net Burden of Annual Multi-Cancer Early Detection Screening for Esophageal Cancer:",
               "A SEER- and CISNET-Calibrated Model of Benefits, Harms, Patient Time and Endoscopy Capacity")
body <- readLines("docs/ddw2027/abstract1_burden.txt", warn = FALSE)
body <- body[nzchar(body)]
n_body <- nchar(paste(body, collapse = " "), type = "chars")

# Body: bold section labels
para <- vapply(body, function(l) sub("^([A-Za-z ]+):", "**\\1:**", l), "")

# Table: native pipe table; section rows bold, indents kept with non-breaking spaces
t1 <- fread(file.path(out, "abstract1_table.csv"), colClasses = "character", na.strings = NULL, strip.white = FALSE)
nb <- " "
lab <- vapply(t1$Measure, function(s) {
  ind <- nchar(s) - nchar(sub("^ +", "", s)); s <- sub("^ +", "", s)
  paste0(strrep(nb, ind * 2), s)
}, "")
sec <- t1[[2]] == ""
lab[sec] <- paste0("**", lab[sec], "**")
val <- gsub("\\$", "\\\\$", t1[[2]]); lab <- gsub("\\$", "\\\\$", lab)
tab <- c("| Measure | Per 100,000 men |", "|:-------------------------------------------|----------------------:|",
         paste0("| ", lab, " | ", val, " |"))

md <- c(
  paste0("# ", title), "",
  sprintf("*DDW 2027 abstract. Title %d of 255 characters; body %s of 2,900 characters including spaces.*",
          nchar(title), formatC(n_body, big.mark = ",")), "",
  as.vector(rbind(para, "")),
  "**Table.** Benefits, harms, burden and health-care spending of annual Galleri testing (ages 50-85) vs no screening", "",
  tab, "",
  paste("*Lifetime, per 100,000 US non-Hispanic White men aged 50; undiscounted; costs in 2025 US\\$ (health-sector).",
        "Stage I-II = endoscopically resectable or stage II. Cancer deaths averted include cancers at other sites found",
        "during workup. Patient time is reported in hours and not valued in dollars. US: 123 million adults aged 50+.*"), "",
  "**Figure.** (A) Benefits and harms per 100,000 men over a lifetime. (B) Extra health-care spending per outcome gained.", "",
  sprintf("![](%s){width=6.5in}", normalizePath(file.path(out, "abstract1_figure.png"))), "")
mdf <- file.path(tmp, "a1.md"); writeLines(md, mdf, useBytes = TRUE)

# Reference document: pandoc's default with Arial throughout
ref <- file.path(tmp, "ref.docx")
system2(rmarkdown::pandoc_exec(), c("-o", ref, "--print-default-data-file", "reference.docx"))
rd <- file.path(tmp, "ref"); unzip(ref, exdir = rd)
sx <- file.path(rd, "word", "styles.xml"); s <- readLines(sx, warn = FALSE, encoding = "UTF-8")
s <- gsub('w:asciiTheme="[a-zA-Z]+"', 'w:ascii="Arial"', s)
s <- gsub('w:hAnsiTheme="[a-zA-Z]+"', 'w:hAnsi="Arial"', s)
s <- gsub('w:eastAsiaTheme="[a-zA-Z]+"', 'w:eastAsia="Arial"', s)
s <- gsub('w:cstheme="[a-zA-Z]+"', 'w:cs="Arial"', s)
writeLines(s, sx, useBytes = TRUE)
ref2 <- file.path(tmp, "ref2.docx")
old <- setwd(rd); zip(ref2, list.files(".", recursive = TRUE, all.files = TRUE), flags = "-qX", zip = Sys.which("zip")); setwd(old)

dest <- file.path(normalizePath(out), "DDW2027_Abstract1_Galleri_burden.docx")
rmarkdown::pandoc_convert(mdf, to = "docx", output = dest,
                          options = c("--reference-doc", ref2, "--from", "markdown+pipe_tables"))
cat("Wrote", dest, "\n")
