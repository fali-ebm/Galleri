# Model structure figure for the DDW 2027 abstracts: (A) strategies and natural history,
# (B) workup after a Galleri esophagus/stomach signal, with base-case probabilities read
# from inputs/parameters.csv.   Rscript tools/ddw_model_figure.R  ->  outputs/ddw/model_figure.png
Sys.setlocale("LC_CTYPE", "C.UTF-8")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(gridExtra); library(grid) })
proj <- ceakit::load_project("."); p <- ceakit::param_list(proj$params)
out <- "outputs/ddw"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
res <- fread("outputs/galleri/results_long.csv")
gs <- jsonlite::fromJSON("outputs/harmonized/harmonized.json")$meta$galleri_stage_sens

INK <- "#1F2328"; MUTE <- "#57606A"; BLUE <- "#0072B2"; VERM <- "#D55E00"
FILL <- c(start = "#E3E8EE", step = "#FFFFFF", found = "#D6E6F4", none = "#F3F4F6", wait = "#FBE3D6")
LINE <- c(start = "#4B5563", step = "#4B5563", found = BLUE, none = "#9AA0A6", wait = VERM)
pc <- function(x) paste0(trimws(formatC(100 * x, format = "fg", digits = 2)), "%")

draw <- function(N, E, title, xlim, ylim, w = 1.3, h = 0.78, ts = 3.05) {
  N <- as.data.table(N); E <- as.data.table(E)
  N[, w := ifelse(is.na(ww), w, ww)]
  E <- merge(E, N[, .(from = id, x0 = x, y0 = y, w0 = w)], by = "from")
  E <- merge(E, N[, .(to = id, x1 = x, y1 = y, w1 = w)], by = "to")
  E[, `:=`(xs = x0 + w0 / 2, xe = x1 - w1 / 2)]
  E[dir == "v", `:=`(xs = x0, xe = x1)]
  E[dir == "v", `:=`(ys = y0 + sign(y1 - y0) * h / 2, ye = y1 - sign(y1 - y0) * h / 2)]
  E[dir != "v", `:=`(ys = y0, ye = y1)]
  ggplot() +
    geom_segment(data = E, aes(x = xs, y = ys, xend = xe, yend = ye), colour = "#8C959F", linewidth = 0.45,
                 arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
    geom_label(data = E[!is.na(lab) & lab != ""], aes(x = (xs + xe) / 2 + nudge, y = (ys + ye) / 2, label = lab),
               size = ts * 0.88, colour = "#A0410D", fill = "white", linewidth = 0, label.padding = unit(0.6, "mm"),
               fontface = "bold") +
    geom_tile(data = N, aes(x, y, width = w, height = h, fill = kind, colour = kind), linewidth = 0.55) +
    geom_text(data = N, aes(x, y, label = lab), size = ts, colour = INK, lineheight = 0.92) +
    scale_fill_manual(values = FILL, guide = "none") + scale_colour_manual(values = LINE, guide = "none") +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE, clip = "off") +
    labs(title = title) + theme_void() +
    theme(plot.title = element_text(face = "bold", colour = INK, size = 13, margin = margin(0, 0, 6, 0)),
          plot.margin = margin(8, 10, 4, 10))
}

# ---- A. Strategies and natural history -------------------------------------------
sE <- gs$sE[["eso"]]; sL <- gs$sL[["eso"]]   # esophagus stage-specific sensitivity per test
A_N <- data.table(
  id = c("coh", "uc", "gal", "h", "p12", "p34", "c12", "c34", "s12", "s34", "dth"),
  x = c(1.0, 3.6, 3.6, 6.1, 8.6, 11.3, 8.6, 11.3, 8.6, 11.3, 9.95),
  y = c(2.0, 3.0, 1.0, 2.0, 2.0, 2.0, 3.6, 3.6, 0.4, 0.4, 5.0),
  lab = c("100,000 US men\nage 50, lifetime", "No screening\n(usual care)", "Annual Galleri\nages 50-85",
          "No upper GI\ncancer", "Preclinical\nstage I-II", "Preclinical\nstage III-IV",
          "Clinical diagnosis\nstage I-II", "Clinical diagnosis\nstage III-IV",
          "Screen-detected\nstage I-II", "Screen-detected\nstage III-IV", "Cancer death (stage-specific survival)"),
  kind = c("start", "start", "start", "step", "step", "step", "none", "none", "found", "found", "wait"),
  ww = c(1.55, 1.45, 1.45, 1.4, 1.4, 1.4, 1.75, 1.75, 1.75, 1.75, 4.45))
A_E <- data.table(
  from = c("coh", "coh", "uc", "gal", "h", "p12", "p12", "p34", "p12", "p34", "c12", "c34"),
  to   = c("uc", "gal", "h", "h", "p12", "p34", "c12", "c34", "s12", "s34", "dth", "dth"),
  lab  = c("", "", "", "", "onset", "progression", "symptoms", "symptoms",
           paste0("sens ", pc(sE)), paste0("sens ", pc(sL)), "", ""),
  dir  = c("h", "h", "h", "h", "h", "h", "v", "v", "v", "v", "v", "v"), nudge = 0)
pA <- draw(A_N, A_E, "A. Strategies and natural history (every upper GI cancer)", c(0, 15.1), c(-0.15, 5.5)) +
  labs(caption = paste0("Two-stage preclinical natural history calibrated to SEER incidence and stage; esophageal adenocarcinoma follows CISNET MISCAN-ESO. ",
                        "Other-cause death from every state.\nGalleri sensitivity shown per test for esophageal cancer; signal origin correct in ",
                        pc(p$cso_acc), ". Screen-detected cancers keep their stage.")) +
  theme(plot.caption = element_text(hjust = 0, size = 8.5, colour = MUTE, lineheight = 1.05, margin = margin(6, 0, 0, 0)),
        plot.caption.position = "plot")

# ---- B. Workup after a Galleri esophagus/stomach signal ---------------------------
B_N <- data.table(
  id  = c("pos", "egd", "egdca", "rest", "ent", "pet", "entp", "entn", "inc", "petn", "pb", "eus",
          "mal", "ben", "samp", "nos", "sp", "sn", "tb", "lap", "ww"),
  x   = c(1.05, 2.8, 4.75, 4.75, 6.6, 6.6, 8.3, 8.3, 8.3, 8.3, 8.3, 10.1, 11.9, 11.9, 13.7, 13.7, 15.5, 15.5, 17.3, 19.1, 19.1),
  y   = c(5.2, 5.2, 7.2, 5.2, 7.0, 3.3, 8.0, 6.95, 5.1, 4.05, 2.1, 2.1, 3.1, 0.6, 3.75, 2.45, 4.55, 3.4, 1.6, 2.5, 0.9),
  lab = c("Galleri +ve\nesophagus/stomach", "Upper\nendoscopy", "Cancer\nfound", "EGD -ve, or skipped\nin 2-yr hold",
          "ENT exam", "PET-CT", "ENT +ve", "ENT -ve", sprintf("Incidental\n(%s cancer)", pc(p$p_incid_cancer)),
          "PET -ve", "Pancreato-\nbiliary +ve", "EUS", "Malignant-\nappearing", "Benign-\nappearing", "FNA/FNB",
          "No sample", "Sample +ve", "Sample -ve", "Tumor board", "Laparoscopy", "Watchful\nwaiting"),
  kind = c("start", "step", "found", "step", "step", "step", "found", "none", "found", "none", "step", "step",
           "step", "step", "step", "step", "found", "step", "step", "step", "wait"),
  ww = c(2.0, 1.2, 1.1, 2.05, 1.25, 1.25, 1.2, 1.2, 1.45, 1.2, 1.4, 1.1, 1.35, 1.35, 1.2, 1.2, 1.25, 1.25, 1.35, 1.35, 1.25))
B_E <- data.table(
  from = c("pos", "egd", "egd", "rest", "rest", "ent", "ent", "pet", "pet", "pet", "pb", "eus", "eus",
           "mal", "mal", "samp", "samp", "sn", "nos", "ben", "tb", "tb"),
  to   = c("egd", "egdca", "rest", "ent", "pet", "entp", "entn", "inc", "petn", "pb", "eus", "mal", "ben",
           "samp", "nos", "sp", "sn", "tb", "tb", "tb", "lap", "ww"),
  lab  = c("", "cancer\npresent", "", pc(p$p_ent_route), pc(1 - p$p_ent_route), pc(p$p_ent_pos), pc(1 - p$p_ent_pos),
           pc(p$p_pet_incid), pc(1 - p$p_pet_pb - p$p_pet_incid), pc(p$p_pet_pb), "", pc(p$p_pb_malig), pc(1 - p$p_pb_malig),
           pc(p$p_eus_samp), pc(1 - p$p_eus_samp), pc(p$eus_tissue_sens), pc(1 - p$eus_tissue_sens), "", "", "",
           pc(p$p_tb_lap), pc(1 - p$p_tb_lap)),
  dir = "h", nudge = 0)
B_E[lab == "cancer\npresent", nudge := -0.25]
pB <- draw(B_N, B_E, "B. Workup after a Galleri esophagus/stomach signal (base case, first finding)",
           c(0, 19.9), c(0, 8.6), ts = 2.95) +
  annotate("text", x = 0.1, y = 0.9, hjust = 0, vjust = 0.5, size = 2.75, colour = MUTE, lineheight = 0.95,
           label = paste("Blue = cancer found; orange = followed without diagnosis.",
                         sprintf("A negative workup misses a cancer present %s of the time.", pc(p$p_miss)),
                         "Repeat signals: Bayesian rule decides whether to repeat EGD;",
                         "repeat pancreatobiliary findings: fewer EUS and laparoscopies.", sep = "\n"))

png(file.path(out, "model_figure.png"), width = 11, height = 9.4, units = "in", res = 300)
grid.arrange(ggplotGrob(pA), ggplotGrob(pB), ncol = 1, heights = c(0.42, 0.58))
invisible(dev.off())
cat("Wrote", file.path(out, "model_figure.png"), "\n")
