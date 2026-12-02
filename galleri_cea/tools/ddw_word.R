# Word (.docx) versions of the DDW 2027 abstracts: title, body, a native Word table and the
# figure. Uses pandoc (via rmarkdown) so it needs no extra R packages.
# Run after tools/ddw_figures.R:   Rscript tools/ddw_word.R
Sys.setlocale("LC_CTYPE", "C.UTF-8")
suppressPackageStartupMessages(library(data.table))
out <- "outputs/ddw"; tmp <- tempfile("ddw"); dir.create(tmp)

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

esc <- function(x) gsub("\\$", "\\\\$", x)
md_table <- function(csv) {
  t <- fread(csv, colClasses = "character", na.strings = NULL, strip.white = FALSE)
  nb <- " "
  lab <- vapply(t[[1]], function(s) {
    ind <- nchar(s) - nchar(sub("^ +", "", s)); paste0(strrep(nb, ind * 2), sub("^ +", "", s))
  }, "")
  sec <- apply(as.matrix(t[, -1, with = FALSE]), 1, function(r) all(r == ""))
  lab <- esc(lab); lab[sec] <- paste0("**", lab[sec], "**")
  cells <- cbind(lab, as.matrix(t[, lapply(.SD, esc), .SDcols = -1]))
  c(paste0("| ", paste(esc(names(t)), collapse = " | "), " |"),
    {                                                   # column widths follow the longest entry
      w <- vapply(seq_len(ncol(cells)), function(k) max(nchar(c(names(t)[k], cells[, k]))), 0)
      w[1] <- min(w[1], 46); w <- pmax(8, round(60 * w / sum(w)))
      paste0("|:", strrep("-", w[1]), "|", paste(paste0(strrep("-", w[-1]), ":"), collapse = "|"), "|")
    },
    apply(cells, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

make_doc <- function(title, text_file, table_csv, table_title, table_note, figure_png, figure_title, dest) {
  body <- readLines(text_file, warn = FALSE); body <- body[nzchar(body)]
  n_body <- nchar(paste(body, collapse = " "), type = "chars")
  para <- vapply(body, function(l) sub("^([A-Za-z ]+):", "**\\1:**", esc(l)), "")
  md <- c(
    paste0("# ", title), "",
    sprintf("*DDW 2027 abstract. Title %d of 255 characters; body %s of 2,900 characters including spaces.*",
            nchar(title), formatC(n_body, big.mark = ",")), "",
    as.vector(rbind(para, "")),
    paste0("**Table.** ", esc(table_title)), "", md_table(table_csv), "",
    paste0("*", esc(table_note), "*"), "",
    paste0("**Figure.** ", esc(figure_title)), "",
    sprintf("![](%s){width=6.5in}", normalizePath(figure_png)), "")
  mdf <- file.path(tmp, paste0(dest, ".md")); writeLines(md, mdf, useBytes = TRUE)
  dest <- file.path(normalizePath(out), dest)
  rmarkdown::pandoc_convert(mdf, to = "docx", output = dest,
                            options = c("--reference-doc", ref2, "--from", "markdown+pipe_tables"))
  cat("Wrote", dest, "\n")
}

make_doc(
  title = paste("The Net Burden of Annual Multi-Cancer Early Detection Screening for Esophageal Cancer:",
                "A SEER- and CISNET-Calibrated Model of Benefits, Harms, Patient Time and Endoscopy Capacity"),
  text_file = "docs/ddw2027/abstract1_burden.txt",
  table_csv = file.path(out, "abstract1_table.csv"),
  table_title = "Benefits, harms, burden and health-care spending of annual Galleri testing (ages 50-85) vs no screening",
  table_note = paste("Lifetime, per 100,000 US non-Hispanic White men aged 50; undiscounted; costs in 2025 US$ (health-sector).",
                     "Stage I-II = endoscopically resectable or stage II. Cancer deaths averted include cancers at other sites found",
                     "during workup. Patient time is reported in hours and not valued in dollars. US: 123 million adults aged 50+."),
  figure_png = file.path(out, "abstract1_figure.png"),
  figure_title = "(A) Benefits and harms per 100,000 men over a lifetime. (B) Extra health-care spending per outcome gained.",
  dest = "DDW2027_Abstract1_Galleri_burden.docx")

make_doc(
  title = paste("Cost-Effectiveness of Annual Galleri Multi-Cancer Early Detection Testing Versus No Screening",
                "for Esophageal Cancer: Stage Shift as the Primary Endpoint"),
  text_file = "docs/ddw2027/abstract2_vs_no_screening.txt",
  table_csv = file.path(out, "abstract2_table.csv"),
  table_title = "Annual Galleri testing (ages 50-85) vs no screening: stage shift and cost-effectiveness",
  table_note = paste("Lifetime, 100,000 US non-Hispanic White men aged 50; health-sector perspective, 2025 US$, costs and QALYs",
                     "discounted 3%. Stage I-II = endoscopically resectable or stage II. UI = uncertainty interval from 1,000",
                     "probabilistic simulations. ICER = incremental cost-effectiveness ratio; QALY = quality-adjusted life-year."),
  figure_png = file.path(out, "abstract2_figure.png"),
  figure_title = paste("(A) Stage at esophageal cancer diagnosis per 100,000 men. (B) Cost-effectiveness plane from",
                       "1,000 probabilistic simulations; diamond = base case, dashed line = $150,000 per QALY."),
  dest = "DDW2027_Abstract2_Galleri_vs_no_screening.docx")
