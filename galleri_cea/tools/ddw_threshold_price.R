# Threshold Galleri price for an ICER of $150,000/QALY vs no screening (DDW 2027 abstract 2).
# Incremental cost is linear in the test price (cost = a + price x discounted tests per person), so
# two cohort runs (price $0 and $949) give the slope; QALYs do not depend on price.
#   Rscript tools/ddw_threshold_price.R  ->  outputs/ddw/threshold_price.csv
invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8")); suppressPackageStartupMessages(library(data.table))
proj <- ceakit::load_project("."); E <- proj$env; p <- ceakit::param_list(proj$params); S <- proj$settings; D <- proj$data
WTP <- 150000
run <- function(price, q) {
  q$c_galleri <- price
  A <- E$run_population(q, D, S, c("Usual care", "Galleri"), E$cohort_rows(D))$total   # per person, discounted
  c(dc = A["cost_total", "Galleri"] - A["cost_total", "Usual care"], dq = A["qaly_total", "Galleri"] - A["qaly_total", "Usual care"])
}
ms <- fread("outputs/microsim/summary.csv")[comparison == "Galleri vs usual care"]
one <- function(label, q, dq_override = NULL) {
  a <- run(0, q); b <- run(p$c_galleri, q); slope <- (b[["dc"]] - a[["dc"]]) / p$c_galleri
  dq <- dq_override %||% a[["dq"]]
  data.table(analysis = label, dqaly_per_person = dq, cost_free_test = a[["dc"]], tests_per_person_disc = slope,
             icer_at_list_price = b[["dc"]] / dq, icer_free_test = a[["dc"]] / dq,
             threshold_price = if (dq > 0) (WTP * dq - a[["dc"]]) / slope else NA_real_)
}
`%||%` <- function(a, b) if (is.null(a)) b else a
q_eq <- p; q_eq$screen_early_share <- -1                     # scenario: equal sensitivity at every stage
R <- rbind(one("Base case, cohort QALYs", p), one("Base case, microsimulation QALYs", p, ms$qaly),
           one("Equal sensitivity at every stage (most favorable scenario)", q_eq))
fwrite(R, "outputs/ddw/threshold_price.csv"); print(R)
