# DDW 2027 abstract tables and figures (one table + one figure per abstract).
# Reads model outputs only; run after make_all.R (or after the Galleri analysis
# and tools/run_harmonized.R). Writes PNGs to outputs/ddw/.
#   Rscript tools/ddw_figures.R
Sys.setlocale("LC_CTYPE", "C.UTF-8")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(gridExtra); library(grid); library(scales)
})

out <- "outputs/ddw"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
BLUE <- "#0072B2"; VERM <- "#D55E00"; GREY <- "#9AA0A6"; INK <- "#1F2328"   # Okabe-Ito, CVD-safe

res <- fread("outputs/galleri/results_long.csv")
v <- function(k, a = "Galleri") res[key == k & arm == a, value]
ci <- function(k) res[key == k & arm == "Galleri", c(lower_95, upper_95)]
bur <- fread("outputs/harmonized/burden.csv")[population == population[1]]
b <- function(m) bur[trimws(measure) == m & section != "Capacity (US, per year)", value]
ms <- fread("outputs/microsim/summary.csv")[comparison == "Galleri vs usual care"]
psa_e <- fread("outputs/galleri/psa_effect.csv"); psa_c <- fread("outputs/galleri/psa_cost.csv")

f0 <- function(x) formatC(x, format = "f", digits = 0, big.mark = ",")
f1 <- function(x) formatC(x, format = "f", digits = 1, big.mark = ",")
usd <- function(x) paste0("$", f0(x))
bn <- function(x) paste0("$", formatC(x / 1e9, format = "f", digits = 2), " billion")
mn <- function(x) paste0(ifelse(x < 0, "-", ""), "$", formatC(abs(x) / 1e6, format = "f", digits = 1), " million")
musd <- function(x) paste0("$", formatC(x / 1e6, format = "f", digits = 1), " million")

tab_theme <- ttheme_minimal(
  base_size = 10, padding = unit(c(5, 3.2), "mm"),
  core = list(fg_params = list(hjust = rep(c(0, 1, 1, 1), each = 1), x = c(0.02, 0.95, 0.95, 0.95), col = INK),
              bg_params = list(fill = c("white", "#F4F6F8"))),
  colhead = list(fg_params = list(fontface = "bold", col = INK, hjust = c(0, 1, 1, 1), x = c(0.02, 0.95, 0.95, 0.95)),
                 bg_params = list(fill = "#E3E8EE")))

save_table <- function(df, file, title, note, width = 7.2) {
  th <- tab_theme
  nc <- ncol(df)
  nr <- nrow(df)   # fg_params recycle down columns: give one value per cell, column by column
  th$core$fg_params$hjust <- rep(c(0, rep(1, nc - 1)), each = nr); th$core$fg_params$x <- rep(c(0.02, rep(0.95, nc - 1)), each = nr)
  th$colhead$fg_params$hjust <- c(0, rep(1, nc - 1)); th$colhead$fg_params$x <- c(0.02, rep(0.95, nc - 1))
  g <- tableGrob(df, rows = NULL, theme = th)
  bold <- which(!grepl("^ ", df[[1]]) & df[[2]] == "")
  for (i in bold) {
    idx <- which(g$layout$t == i + 1 & g$layout$l == 1 & g$layout$name == "core-fg")
    g$grobs[[idx]]$gp <- gpar(fontface = "bold", fontsize = 10, col = INK)
  }
  t1 <- textGrob(title, x = 0.01, hjust = 0, gp = gpar(fontface = "bold", fontsize = 11.5, col = INK))
  t2 <- textGrob(note, x = 0.01, hjust = 0, gp = gpar(fontsize = 8, col = "#57606A"))
  h <- unit(1, "null")
  png(file, width = width, height = 0.27 * (nrow(df) + 1) + 0.95, units = "in", res = 300)
  grid.arrange(t1, g, t2, ncol = 1, heights = unit.c(unit(0.4, "in"), sum(g$heights), unit(0.45, "in")))
  dev.off()
}

# ---------------- Abstract 1: net burden ----------------
t1 <- data.frame(
  Measure = c("Benefits",
              "  Extra stage I-II esophageal diagnoses",
              "    adenocarcinoma / squamous cell",
              "  Extra stage I-II gastric diagnoses",
              "  Stage III-IV esophageal diagnoses averted",
              "  Cancer deaths averted",
              "  Life-years gained",
              "Harms and burden",
              "  False-positive workups (repeats counted)",
              "    repeat positives in the same people",
              "  Invasive procedures in people without cancer",
              "  EGDs, all indications",
              "  Overdiagnosed cancers",
              "  Deaths from procedure complications",
              "  Patient time, screening and workup (hours)",
              "Net (undiscounted)",
              "  QALYs gained",
              "  DALYs averted",
              "Health-care spending (undiscounted, 2025 US$)",
              "  Total extra spending",
              "    Galleri tests",
              "    Workup, surveillance and complications",
              "    Cancer care (net of care avoided)",
              "Per extra stage I-II diagnosis",
              "  People screened / false-positive workups / EGDs",
              "  Extra spending, any upper GI / esophageal",
              "  Extra spending per cancer death averted",
              "United States, steady state per year",
              "  Galleri tests / EGDs (share of US volume)",
              "  Extra stage I-II upper GI diagnoses",
              "  Extra health-care spending"),
  `Per 100,000 men` = c("",
              f0(b("- esophageal (primary focus)")),
              paste(f0(b("- adenocarcinoma")), "/", f0(b("- squamous cell"))),
              f0(b("- gastric (concomitant)")),
              f0(b("- esophageal")),
              f0(v("ca_deaths_averted")),
              f0(b("Life-years gained (undiscounted)")),
              "",
              f0(b("False-positive workups (people without cancer; repeats counted)")),
              f0(b("- repeat false positives (same person)")),
              f0(b("Invasive procedures in people without cancer")),
              f0(b("EGDs (all)")),
              f0(b("Overdiagnosed cancers")),
              formatC(b("Deaths from procedure complications"), format = "f", digits = 2),
              paste0(f1(b("Patient time, all screening and workup (hours)") / 1e6), " million"),
              "",
              f0(b("Net QALYs (undiscounted)")),
              f0(b("Net DALYs averted (undiscounted)")),
              "",
              bn(b("Total extra health-care spending")),
              bn(b("- Galleri tests")),
              mn(b("- diagnostic workup, surveillance and complications")),
              mn(b("- cancer care (net of care avoided)")),
              "",
              paste(f0(b("People screened per extra stage I-II diagnosis")), "/",
                    f1(b("False-positive workups per extra stage I-II diagnosis")), "/",
                    f0(b("EGDs per extra stage I-II diagnosis"))),
              paste(mn(b("Extra spending per extra stage I-II diagnosis")), "/",
                    mn(b("Extra spending per extra stage I-II esophageal diagnosis"))),
              mn(b("Extra spending per cancer death averted")),
              "",
              paste0(f0(bur[section == "Capacity (US, per year)" & measure == "Galleri tests", value] / 1e6), " million / ",
                     f0(bur[section == "Capacity (US, per year)" & measure == "EGDs", value]), " (",
                     f1(100 * bur[trimws(measure) == "- share of current US upper endoscopy volume (7.46M)", value]), "%)"),
              f0(bur[section == "Capacity (US, per year)" & measure == "Extra stage I-II upper GI diagnoses", value]),
              paste0("$", f1(bur[section == "Capacity (US, per year)" & measure == "Extra health-care spending", value] / 1e9), " billion")),
  check.names = FALSE)
fwrite(t1, file.path(out, "abstract1_table.csv"))
save_table(t1, file.path(out, "abstract1_table.png"),
  "Table. Benefits, harms and burden of annual Galleri testing (ages 50-85) vs no screening",
  paste("Lifetime, per 100,000 US non-Hispanic White men aged 50; undiscounted. Stage I-II = endoscopically resectable or stage II.",
        "\nCancer deaths averted include cancers at other sites found during workup. US: 123 million adults aged 50+."), width = 7.4)

f1d <- data.table(
  what = c("Extra stage I-II esophageal", "Extra stage I-II gastric", "Stage III-IV esophageal averted",
           "Cancer deaths averted",
           "False-positive workups", "Invasive procedures, no cancer", "Overdiagnosed cancers"),
  n = c(b("- esophageal (primary focus)"), b("- gastric (concomitant)"), b("- esophageal"), v("ca_deaths_averted"),
        b("False-positive workups (people without cancer; repeats counted)"),
        b("Invasive procedures in people without cancer"), b("Overdiagnosed cancers")),
  side = c(rep("Benefits", 4), rep("Harms", 3)))
f1d[, what := factor(what, levels = rev(what))]
f1d[, side := factor(side, levels = c("Benefits", "Harms"))]
th1 <- theme_minimal(base_size = 13) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", colour = INK, size = 14),
        plot.subtitle = element_text(size = 11, colour = "#57606A"), axis.text.y = element_text(colour = INK, size = 11.5), axis.title.x = element_text(size = 11.5, colour = INK),
        strip.text.y = element_text(angle = 0, face = "bold", colour = INK, hjust = 0), plot.title.position = "plot",
        legend.position = "none", plot.margin = margin(8, 26, 8, 8))
pa1 <- ggplot(f1d, aes(n, what, fill = side)) +
  geom_col(width = 0.66) +
  geom_text(aes(label = f0(n)), hjust = -0.25, size = 4.2, colour = INK) +
  facet_grid(side ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = c(Benefits = BLUE, Harms = VERM)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2)), labels = comma) +
  labs(x = "Per 100,000 men, lifetime", y = NULL, title = "A. Benefits and harms",
       subtitle = sprintf("%s people screened per extra stage I-II diagnosis", f0(b("People screened per extra stage I-II diagnosis")))) +
  th1 + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, face = "bold", colour = INK))
f1c <- data.table(
  what = c("Per life-year gained", "Per extra stage I-II\nupper GI diagnosis", "Per extra stage I-II\nesophageal diagnosis",
           "Per cancer death averted"),
  usd = c(b("Extra spending per life-year gained (undiscounted)"), b("Extra spending per extra stage I-II diagnosis"),
          b("Extra spending per extra stage I-II esophageal diagnosis"), b("Extra spending per cancer death averted")))
f1c[, what := factor(what, levels = rev(what))]
test_share <- b("- Galleri tests") / b("Total extra health-care spending")
pb1 <- ggplot(f1c, aes(usd / 1e6, what)) +
  geom_col(width = 0.6, fill = "#4B5563") +
  geom_text(aes(label = paste0("$", f1(usd / 1e6), "M")), hjust = -0.15, size = 4.2, colour = INK) +
  scale_x_continuous(limits = c(0, 120), breaks = seq(0, 120, 30), expand = c(0, 0), labels = function(x) paste0("$", x, "M")) +
  coord_cartesian(clip = "off") +
  labs(x = "Extra spending, 2025 US$", y = NULL, title = "B. Spending per outcome gained",
       subtitle = sprintf("Undiscounted; %.0f%% of spending is the test itself", 100 * test_share)) +
  th1
png(file.path(out, "abstract1_figure.png"), width = 10, height = 4.6, units = "in", res = 300)
grid.arrange(ggplotGrob(pa1), ggplotGrob(pb1), ncol = 2, widths = c(1.05, 0.95))
dev.off()

# ---------------- Abstract 2: vs no screening ----------------
tp <- fread(file.path(out, "threshold_price.csv"))   # from tools/ddw_threshold_price.R
tp_text <- sprintf("None, even at $0 ($%s best scenario)",
                   f0(tp[grepl("^Equal", analysis), threshold_price]))
dq_pp <- v("inc_effect") / 1e5; dc_pp <- v("inc_cost")   # cohort QALYs are per 100,000; costs per person
t2 <- data.frame(
  Outcome = c("Esophageal cancer stage (per 100,000)",
              "  Stage I-II diagnoses",
              "  Stage III-IV diagnoses",
              "  Share diagnosed at stage I-II",
              "Other outcomes (per 100,000)",
              "  Stage I-II gastric diagnoses",
              "  Cancer deaths",
              "Economic outcomes (discounted 3%)",
              "  Costs per person (2025 US$)",
              "  QALYs per 100,000, cohort model",
              "  QALYs per 100,000, microsimulation (1,000,000 people)",
              "  Cost per extra stage I-II esophageal diagnosis",
              "  ICER, microsimulation",
              "  Simulations with QALY gain / cost-effective at $150,000",
              "  Test price for $150,000/QALY (list $949)"),
  `No screening` = c("", f0(v("stage12_eso", "Usual care")), f0(v("stage34_eso", "Usual care")),
              paste0(f1(100 * v("stage12_share_eso", "Usual care")), "%"),
              "", f0(v("stage12_gastric", "Usual care")), f0(v("ca_deaths", "Usual care")),
              "", usd(v("cost_total", "Usual care")), "reference", "reference", "", "", "", ""),
  `Annual Galleri` = c("", f0(v("stage12_eso")), f0(v("stage34_eso")),
              paste0(f1(100 * v("stage12_share_eso")), "%"),
              "", f0(v("stage12_gastric")), f0(v("ca_deaths")),
              "", usd(v("cost_total")), "", "", "", "", "", ""),
  Difference = c("",
              sprintf("+%s (95%% UI %s-%s)", f0(v("stage12_gained_eso")), f0(ci("stage12_gained_eso")[1]), f0(ci("stage12_gained_eso")[2])),
              sprintf("-%s", f0(v("stage34_averted_eso"))),
              sprintf("+%s points", f1(100 * (v("stage12_share_eso") - v("stage12_share_eso", "Usual care")))),
              "", sprintf("+%s", f0(v("stage12_gastric") - v("stage12_gastric", "Usual care"))),
              sprintf("-%s", f0(v("ca_deaths_averted"))),
              "", sprintf("+%s", usd(dc_pp)),
              sprintf("%+.1f (dominated)", dq_pp * 1e5),
              sprintf("%+.0f", ms$qaly * 1e5),
              musd(v("cost_per_stage12_gained_eso")),
              paste0("$", f0(ms$icer / 1e6), " million per QALY"),
              sprintf("%.0f%% / 0%%", 100 * mean(psa_e$Galleri > psa_e[["Usual care"]])),
              tp_text),
  check.names = FALSE)
fwrite(t2, file.path(out, "abstract2_table.csv"))
save_table(t2, file.path(out, "abstract2_table.png"),
  "Table. Annual Galleri testing (ages 50-85) vs no screening: stage shift and cost-effectiveness",
  paste("Lifetime, 100,000 US non-Hispanic White men aged 50. Stage I-II = endoscopically resectable or stage II. UI = uncertainty interval",
        "\nfrom 1,000 probabilistic simulations. ICER = incremental cost-effectiveness ratio; QALY = quality-adjusted life-year."), width = 9.4)

stg <- rbind(
  data.table(arm = "No screening", stage = c("Stage I-II", "Stage III-IV"),
             n = c(v("stage12_eso", "Usual care"), v("stage34_eso", "Usual care"))),
  data.table(arm = "Annual Galleri", stage = c("Stage I-II", "Stage III-IV"),
             n = c(v("stage12_eso"), v("stage34_eso"))))
stg[, arm := factor(arm, levels = c("No screening", "Annual Galleri"))]
stg[, stage := factor(stage, levels = c("Stage III-IV", "Stage I-II"))]
stg[, share := n / sum(n), by = arm]
pa <- ggplot(stg, aes(arm, n, fill = stage)) +
  geom_col(width = 0.58, colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%s (%s%%)", f0(n), f0(100 * share))), position = position_stack(vjust = 0.5),
            size = 4.1, colour = "white", fontface = "bold") +
  scale_fill_manual(values = c(`Stage I-II` = BLUE, `Stage III-IV` = GREY), name = NULL,
                    breaks = c("Stage I-II", "Stage III-IV")) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.04))) +
  labs(x = NULL, y = "Esophageal cancers per 100,000", title = "A. Stage at esophageal cancer diagnosis") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top", legend.justification = "left", panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", colour = INK, size = 14),
        plot.title.position = "plot")

ce <- data.table(dq = psa_e$Galleri - psa_e[["Usual care"]], dc = psa_c$Galleri - psa_c[["Usual care"]])
pb <- ggplot(ce, aes(dq * 1e5, dc / 1e3)) +
  geom_vline(xintercept = 0, colour = "#8C959F", linewidth = 0.4) +
  geom_point(colour = VERM, alpha = 0.35, size = 1.5, stroke = 0) +
  geom_abline(slope = 150000 / 1e5 / 1e3, intercept = 0, linetype = "22", colour = INK, linewidth = 0.5) +
  annotate("text", x = max(ce$dq) * 1e5, y = 1.3, hjust = 1, size = 3.6, colour = INK,
           label = "$150,000/QALY threshold") +
  annotate("point", x = dq_pp * 1e5, y = dc_pp / 1e3, shape = 23, size = 4, fill = "white", colour = INK) +
  scale_y_continuous(labels = function(x) paste0("$", x, "k"), limits = c(0, NA)) +
  scale_x_continuous(labels = comma) +
  labs(x = "Incremental QALYs per 100,000 men", y = "Incremental cost per person",
       title = "B. Cost-effectiveness plane (1,000 simulations)",
       subtitle = sprintf("QALY gain in %.0f%% of simulations; none below $150,000/QALY",
                          100 * mean(ce$dq > 0))) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", colour = INK, size = 14),
        plot.subtitle = element_text(size = 11, colour = "#57606A"), plot.title.position = "plot")
png(file.path(out, "abstract2_figure.png"), width = 10, height = 4.8, units = "in", res = 300)
grid.arrange(ggplotGrob(pa), ggplotGrob(pb), ncol = 2, widths = c(0.85, 1.15))
dev.off()
cat("Wrote", list.files(out, full.names = TRUE), sep = "\n")
