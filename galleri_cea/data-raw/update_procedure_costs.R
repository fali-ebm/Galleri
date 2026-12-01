# Procedure costs sourced 1 Dec 2026 (user request: laparoscopy, EUS and perforation from
# procedure codes and the National Inpatient Sample). Writes value = price_value in the
# price year; run data-raw/inflate_costs.R afterwards to express them in cost_year dollars
# (price years after cost_year are used as is). Idempotent.
Sys.setlocale("LC_CTYPE", "C.UTF-8")
P <- read.csv("inputs/parameters.csv", colClasses = "character", check.names = FALSE)
set <- function(k, price, year, se, low, high, status, source, refs, label = NULL) {
  i <- P$parameter == k; stopifnot(any(i))
  P$value[i] <<- as.character(price); P$price_value[i] <<- as.character(price); P$price_year[i] <<- as.character(year)
  P$se[i] <<- as.character(se); P$low[i] <<- as.character(low); P$high[i] <<- as.character(high)
  P$status[i] <<- status; P$source[i] <<- source; P$refs[i] <<- refs; P$dist[i] <<- "gamma"
  if (!is.null(label)) P$label[i] <<- label
}
# Esophageal perforation: NIS 2016-2022, perforation hospitalizations (ICD-10-CM esophageal
# perforation), weighted mean hospital cost over management groups:
nis <- data.frame(group = c("endoscopic", "surgical", "conservative"), n = c(145, 190, 1710), cost = c(32612, 62437, 24503))
perf <- round(sum(nis$n * nis$cost) / sum(nis$n))
set("c_perf", perf, 2019, round(perf * 0.25), 24503, 62437, "SOURCED",
    sprintf("National Inpatient Sample 2016-2022, esophageal perforation admissions (n = 2,045 weighted): mean hospital cost endoscopic $32,612 (n 145), surgical $62,437 (190), conservative $24,503 (1,710); weighted mean $%s. Price year 2019 (midpoint; not stated). Range: conservative to surgical management. Bui 2023 (NIS 2000-2017, 36,531 admissions): median stay 6 days, 15 with a procedure", format(perf, big.mark = ",")),
    "63, 64")
# Diagnostic laparoscopy, CPT 49320: OPPS APC 5361 (Level 1 Laparoscopy) 2026 national rate
# $6,176 + physician fee $316.31 (2026). Range: ASC rate $3,031 + physician; 1.5x.
lap <- 6176 + 316
set("c_lap", lap, 2026, round(lap * 0.25), 3031 + 316, round(lap * 1.5), "SOURCED",
    "Medicare 2026 CPT 49320 (diagnostic laparoscopy): hospital outpatient APC 5361 $6,176 + physician fee $316.31. Range: ASC rate ($3,031 + physician) to 1.5x. Price year 2026 used as is",
    "65")
# EUS, CPT 43237: OPPS APC 5302 2026 $1,960.47 + physician (facility) $173.79 (2026 proposed)
eus <- round(1960.47 + 173.79)
set("c_eus", eus, 2026, round(eus * 0.25), round(eus * 0.75), round(eus * 1.5), "SOURCED",
    "Medicare 2026 CPT 43237 (EGD with EUS): hospital outpatient APC 5302 $1,960.47 + physician (facility) $173.79. Price year 2026 used as is",
    "65, 66")
# EUS sampling increment: CPT 43238 vs 43237 physician (facility) 2025 ($222.54 - $186.96; same
# APC) + cytopathology 88173 ($166.26) + on-site adequacy 88172 ($54.67), 2025 Medicare
samp <- round((222.54 - 186.96) + 166.26 + 54.67)
set("c_eus_samp", samp, 2025, round(samp * 0.25), round(samp * 0.5), round(samp * 1.5), "SOURCED",
    "Medicare 2025: CPT 43238 vs 43237 physician fee (facility) +$35.58 (same hospital APC) + cytopathology of the aspirate CPT 88173 $166.26 + adequacy assessment CPT 88172 $54.67",
    "66, 67")
P[P == ""] <- NA; data.table::fwrite(P, "inputs/parameters.csv", na = "")
R <- read.csv("inputs/references.csv", colClasses = "character")
add <- data.frame(ref = c("63", "64", "65", "66", "67"),
  citation = c("Real-world management and in-hospital outcomes of foreign body-associated esophageal perforations in the United States: a national retrospective cohort study (National Inpatient Sample 2016-2022). Clin Endosc. 2025.",
               "Bui J, Hendrickson M, Agala CB, Strassle PD, Haithcock B, Long J. Trends in the management and outcomes of esophageal perforations among racial-ethnic groups. J Thorac Dis. 2023;15(12):6579-6588.",
               "Intuitive Surgical. 2026 hospital outpatient and ASC reimbursement and coding guide (CMS CY2026 OPPS final rule, APC 5361 rate), and CMS physician fee schedule 2026 for CPT 49320.",
               "Cook Medical. Endoscopy reimbursement guide 2026 (CMS CY2026 OPPS APC 5302; physician fee schedule) and CY2025/2026 MPFS facility rates for CPT 43237/43238.",
               "College of American Pathologists. Medicare physician fee schedule impact tables, final 2025 payment rates (CPT 88172, 88173)."),
  url = c("https://doi.org/10.5946/ce.2025.411", "https://doi.org/10.21037/jtd-23-1004",
          "https://www.intuitive.com/en-us/-/media/ISI/Intuitive/Pdf/intuitive-da-vinci-reimbursement-and-coding-guide-facilities",
          "https://www.cookmedical.com/wp-content/uploads/2025/12/Endoscopy-Reimbursement-Guide-2026.pdf",
          "https://documents.cap.org/documents/Impact_Table-2026_Proposed_Rule.pdf"),
  pmid = c(NA, "38249932", NA, NA, NA))
R <- rbind(R[!R$ref %in% add$ref, ], add); R[R == ""] <- NA
data.table::fwrite(R, "inputs/references.csv", na = "")
