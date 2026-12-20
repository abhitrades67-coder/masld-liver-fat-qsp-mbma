## Graphical abstract.
##
##   Rscript R/11_graphical_abstract.R [--tag _primary]
##
## Left: the two paths by which receptor agonism reaches liver fat, with the posterior
## medians that describe them. Right: the share of each drug's predicted liver-fat effect
## that runs through body weight. Every number is read from the result files.

source(file.path(dirname(sub("--file=", "",
  grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "setup.R"))
suppressWarnings(suppressMessages({ library(ggplot2); library(patchwork) }))

argv <- commandArgs(TRUE)
getarg <- function(n, d = NULL) {
  i <- match(paste0("--", n), argv)
  if (is.na(i) || i == length(argv) || startsWith(argv[i + 1], "--")) return(d)
  argv[i + 1]
}
tag <- getarg("tag", "_primary")
FIG <- Sys.getenv("QSP_FIG", unset = file.path(QSP_ROOT, "figures_R"))
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

ps  <- read.csv(file.path(RESULTS_DIR, sprintf("posterior_summary%s.csv", tag)),
                stringsAsFactors = FALSE, check.names = FALSE)
mbd <- read.csv(file.path(RESULTS_DIR, sprintf("mediation_by_drug%s.csv", tag)),
                stringsAsFactors = FALSE)
med <- function(p) ps[["q50"]][match(p, ps$param)]

INK <- "#191919"; INK2 <- "#555555"
C_WT <- "#9dc8f7"; C_DIR <- "#00b894"; C_BOX <- "#eef4fc"; C_EDGE <- "#257de0"

## ------------------------------------------------------------------ left: the two paths
bx <- data.frame(
  x = c(1.9, 5.4, 8.6), y = c(3.2, 8.0, 3.2), w = c(3.2, 3.4, 2.4), h = c(2.6, 2.0, 2.6),
  label = c("Agonism at\nGLP-1R, GIPR, GCGR",
            sprintf("Body-weight loss\ntime constant %.0f weeks", med("tau_W")),
            sprintf("Liver fat\ntime constant\n%.1f weeks", med("tau_L"))),
  stringsAsFactors = FALSE)
arr <- arrow(length = unit(7, "pt"), type = "closed")
left <- ggplot() +
  geom_tile(data = bx, aes(x, y, width = w, height = h), fill = C_BOX, colour = C_EDGE,
            linewidth = 0.6) +
  geom_text(data = bx, aes(x, y, label = label), size = 3.5, colour = INK,
            lineheight = 0.98) +
  ## weight path: receptors -> weight -> liver fat
  annotate("segment", x = 2.4, y = 4.6, xend = 4.3, yend = 6.9, arrow = arr,
           colour = "#5a9bdc", linewidth = 0.9) +
  annotate("segment", x = 6.6, y = 6.9, xend = 8.2, yend = 4.6, arrow = arr,
           colour = "#5a9bdc", linewidth = 0.9) +
  ## direct path: receptors -> liver fat
  annotate("segment", x = 3.6, y = 3.2, xend = 7.3, yend = 3.2, arrow = arr,
           colour = C_DIR, linewidth = 0.9) +
  annotate("text", x = 0.2, y = 6.2, hjust = 0, size = 3.1, colour = INK2,
           lineheight = 0.98,
           label = sprintf("weight path\ncoefficient a: GIPR %.2f,\nGLP-1R %.2f, GCGR %.2f",
                           med("a_GIPR"), med("a_GLP1R"), med("a_GCGR"))) +
  annotate("text", x = 7.9, y = 6.4, hjust = 0, size = 3.1, colour = INK2,
           lineheight = 0.98,
           label = sprintf("elasticity\nq = %.1f", med("q"))) +
  annotate("text", x = 5.45, y = 2.2, hjust = 0.5, vjust = 1, size = 3.1, colour = INK2,
           lineheight = 0.98,
           label = sprintf("direct hepatic path\ncoefficient b: GCGR %.2f,\nGIPR %.2f, GLP-1R %.2f",
                           med("b_GCGR"), med("b_GIPR"), med("b_GLP1R"))) +
  scale_x_continuous(limits = c(0, 10), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 9.4), expand = c(0, 0)) +
  labs(title = "Two paths from receptor to liver fat") +
  theme_void(base_size = 11, base_family = "sans") +
  theme(plot.title = element_text(size = 11.5, colour = INK, hjust = 0,
                                  margin = margin(b = 4)),
        plot.margin = margin(6, 10, 6, 6))

## ------------------------------------------------------------------ right: per-drug split
m <- mbd[order(mbd$frac_mediated), ]
m$drug <- factor(m$drug, levels = m$drug)
d <- rbind(
  data.frame(drug = m$drug, part = "through body weight", v = m$frac_mediated * 100),
  data.frame(drug = m$drug, part = "direct hepatic", v = m$frac_direct * 100))
d$part <- factor(d$part, levels = c("direct hepatic", "through body weight"))
lab <- data.frame(drug = m$drug, x = m$frac_mediated * 100 / 2,
                  t = sprintf("%.0f%%", m$frac_mediated * 100))
right <- ggplot(d, aes(v, drug, fill = part)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.6) +
  geom_text(data = lab, aes(x, drug, label = t), inherit.aes = FALSE, size = 3.1,
            colour = INK) +
  scale_fill_manual(values = c("through body weight" = C_WT, "direct hepatic" = C_DIR),
                    breaks = c("through body weight", "direct hepatic")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.01)), breaks = seq(0, 100, 25)) +
  labs(x = "Share of the predicted liver-fat effect (%)", y = NULL,
       title = "How much of each drug's effect runs through weight") +
  theme_minimal(base_size = 11, base_family = "sans") +
  theme(plot.title = element_text(size = 11.5, colour = INK, hjust = 0,
                                  margin = margin(b = 4)),
        axis.text = element_text(size = 10, colour = INK),
        axis.title = element_text(size = 10, colour = INK2),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "#e7e7e7", linewidth = 0.3),
        legend.position = "top", legend.title = element_blank(),
        legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        legend.text = element_text(size = 10, colour = INK),
        plot.margin = margin(6, 12, 6, 6))

p <- (left | right) + plot_layout(widths = c(1, 1.15))

## 13.28 x 5.31 in at 300 dpi is 3984 x 1593 px: wider than the 1328 px the journal asks
## for and in the same landscape proportion.
ggsave(file.path(FIG, "Graphical_abstract.pdf"), p, width = 13.28, height = 5.31,
       units = "in", device = cairo_pdf)
ggsave(file.path(FIG, "Graphical_abstract.png"), p, width = 13.28, height = 5.31,
       units = "in", dpi = 300)
cat(sprintf("Graphical_abstract written to %s\n", FIG))
