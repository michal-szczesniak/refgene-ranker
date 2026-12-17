# =============================================================================
# Figure 1B — position of candidate reference genes within the
# transcriptome-wide stability ranking
#
# Rank by coefficient of variation (CV)
# vs. rank by pairwise stability
#
# Input:
#   reference_gene_candidates_short.csv
#
# Output:
#   Figure1B_rank_landscape.pdf
# =============================================================================


## ---- packages ---------------------------------------------------------------

pkgs <- c("ggplot2", "ggrepel")

missing <- pkgs[!pkgs %in% rownames(installed.packages())]

if (length(missing) > 0) {
  install.packages(missing)
}

library(ggplot2)
library(ggrepel)


## ---- paths ------------------------------------------------------------------

in_file <- "reference_gene_candidates_short.csv"

out_pdf <- "Figure1B_rank_landscape.pdf"


## ---- gene sets --------------------------------------------------------------

selected <- c(
  "amiB",
  "bepA",
  "bioH",
  "csdA",
  "dapA",
  "djlA",
  "hemY",
  "murB",
  "smpB",
  "trmA",
  "ychA",
  "yrbG",
  "rcsC",
  "pxpA",
  "folC"
)

conventional <- c(
  "rpoD",
  "cysG",
  "ihfB",
  "gyrA"
)


## ---- colours ----------------------------------------------------------------

COL_SEL  <- "#2E7D32"   # selected RT-qPCR candidates
COL_CONV <- "#D32F2F"   # conventional reference genes
COL_BG   <- "#BFC5CE"   # transcriptome-wide background


## ---- data -------------------------------------------------------------------

dat <- read.csv(
  in_file,
  sep = ",",
  dec = ".",
  stringsAsFactors = FALSE
)


## ---- check input columns -----------------------------------------------------

required_columns <- c(
  "gene_name",
  "CV_rank",
  "M_rank"
)

stopifnot(
  all(required_columns %in% names(dat))
)


## ---- labels -----------------------------------------------------------------

n_all <- nrow(dat)

LAB_SEL  <- paste0(
  "Selected for RT-qPCR (n = ",
  length(selected),
  ")"
)

LAB_CONV <- "Conventional reference genes"

LAB_BG   <- paste0(
  "All retained genes (n = ",
  format(n_all, big.mark = ","),
  ")"
)


## ---- classify genes ----------------------------------------------------------

dat$class <- LAB_BG

dat$class[
  dat$gene_name %in% selected
] <- LAB_SEL

dat$class[
  dat$gene_name %in% conventional
] <- LAB_CONV

dat$class <- factor(
  dat$class,
  levels = c(
    LAB_SEL,
    LAB_CONV,
    LAB_BG
  )
)


## ---- subsets ----------------------------------------------------------------

bg <- subset(
  dat,
  class == LAB_BG
)

sel <- subset(
  dat,
  class == LAB_SEL
)

conv <- subset(
  dat,
  class == LAB_CONV
)


## ---- sanity checks -----------------------------------------------------------

cat(
  "Number of retained genes: ",
  nrow(dat),
  "\n",
  sep = ""
)

cat(
  "Selected genes found: ",
  nrow(sel),
  " / ",
  length(selected),
  "\n",
  sep = ""
)

cat(
  "Conventional genes found: ",
  nrow(conv),
  " / ",
  length(conventional),
  "\n",
  sep = ""
)


cat(
  "Spearman rho (CV rank vs M rank): ",
  round(
    cor(
      dat$CV_rank,
      dat$M_rank,
      method = "spearman"
    ),
    3
  ),
  "\n",
  sep = ""
)


cat(
  "Selected: CV rank ",
  min(sel$CV_rank),
  "-",
  max(sel$CV_rank),
  " | M rank ",
  min(sel$M_rank),
  "-",
  max(sel$M_rank),
  "\n",
  sep = ""
)


cat(
  "Conventional: CV rank ",
  min(conv$CV_rank),
  "-",
  max(conv$CV_rank),
  " | M rank ",
  min(conv$M_rank),
  "-",
  max(conv$M_rank),
  "\n",
  sep = ""
)


## ---- plot settings -----------------------------------------------------------

brk <- c(
  1,
  10,
  100,
  1000
)

lim <- c(
  0.75,
  3500
)


## ---- plot -------------------------------------------------------------------

p <- ggplot() +
  
  # ---------------------------------------------------------------------------
# Transcriptome-wide background
# ---------------------------------------------------------------------------

geom_point(
  data = bg,
  aes(
    x = CV_rank,
    y = M_rank
  ),
  colour = COL_BG,
  size = 0.95,
  alpha = 0.50
) +
  
  # ---------------------------------------------------------------------------
# Selected RT-qPCR candidates
# ---------------------------------------------------------------------------

geom_point(
  data = sel,
  aes(
    x = CV_rank,
    y = M_rank
  ),
  colour = COL_SEL,
  shape = 16,
  size = 2.3
) +
  
  # ---------------------------------------------------------------------------
# Conventional reference genes
# ---------------------------------------------------------------------------

geom_point(
  data = conv,
  aes(
    x = CV_rank,
    y = M_rank
  ),
  colour = COL_CONV,
  shape = 18,
  size = 2.6
) +
  
  # ---------------------------------------------------------------------------
# Labels — selected genes
# ---------------------------------------------------------------------------

geom_text_repel(
  data = sel,
  aes(
    x = CV_rank,
    y = M_rank,
    label = gene_name
  ),
  
  colour = COL_SEL,
  fontface = "italic",
  size = 2.7,
  
  box.padding = 0.30,
  point.padding = 0.20,
  
  min.segment.length = 0,
  
  segment.colour = COL_SEL,
  segment.size = 0.20,
  segment.alpha = 0.40,
  
  force = 1.0,
  
  max.overlaps = Inf,
  
  seed = 42,
  
  show.legend = FALSE
) +
  
  # ---------------------------------------------------------------------------
# Labels — conventional reference genes
# ---------------------------------------------------------------------------

geom_text_repel(
  data = conv,
  aes(
    x = CV_rank,
    y = M_rank,
    label = gene_name
  ),
  
  colour = COL_CONV,
  fontface = "italic",
  size = 2.7,
  
  box.padding = 0.45,
  point.padding = 0.25,
  
  min.segment.length = 0,
  
  segment.colour = COL_CONV,
  segment.size = 0.20,
  segment.alpha = 0.45,
  
  force = 1.5,
  
  max.overlaps = Inf,
  
  seed = 42,
  
  show.legend = FALSE
) +
  
  # ---------------------------------------------------------------------------
# X axis
# ---------------------------------------------------------------------------

scale_x_log10(
  name = "Rank by coefficient of variation",
  
  breaks = brk,
  
  labels = brk,
  
  limits = lim,
  
  expand = c(
    0,
    0
  )
) +
  
  # ---------------------------------------------------------------------------
# Y axis
# ---------------------------------------------------------------------------

scale_y_log10(
  name = expression(
    "Rank by pairwise stability"
  ),
  
  breaks = brk,
  
  labels = brk,
  
  limits = lim,
  
  expand = c(
    0,
    0
  )
) +
  
  # ---------------------------------------------------------------------------
# Dummy points used only to create the legend
# ---------------------------------------------------------------------------

geom_point(
  data = data.frame(
    
    x = c(
      NA,
      NA,
      NA
    ),
    
    y = c(
      NA,
      NA,
      NA
    ),
    
    group = factor(
      c(
        LAB_SEL,
        LAB_CONV,
        LAB_BG
      ),
      
      levels = c(
        LAB_SEL,
        LAB_CONV,
        LAB_BG
      )
    )
  ),
  
  aes(
    x = x,
    y = y,
    colour = group,
    shape = group
  ),
  
  size = 2
) +
  
  # ---------------------------------------------------------------------------
# Legend colours
# ---------------------------------------------------------------------------

scale_colour_manual(
  values = setNames(
    c(
      COL_SEL,
      COL_CONV,
      COL_BG
    ),
    
    c(
      LAB_SEL,
      LAB_CONV,
      LAB_BG
    )
  ),
  
  name = NULL
) +
  
  # ---------------------------------------------------------------------------
# Legend shapes
# ---------------------------------------------------------------------------

scale_shape_manual(
  values = setNames(
    c(
      16,
      18,
      16
    ),
    
    c(
      LAB_SEL,
      LAB_CONV,
      LAB_BG
    )
  ),
  
  name = NULL
) +
  
  # ---------------------------------------------------------------------------
# Legend formatting
# ---------------------------------------------------------------------------

guides(
  
  colour = guide_legend(
    
    override.aes = list(
      
      size = c(
        2.2,
        2.4,
        1.4
      ),
      
      alpha = c(
        1,
        1,
        1
      )
    )
  ),
  
  shape = "none"
) +
  
  # ---------------------------------------------------------------------------
# Journal-style theme
# ---------------------------------------------------------------------------

theme_classic(
  base_size = 10
) +
  
  theme(
    
    # axes
    axis.line = element_line(
      linewidth = 0.40,
      colour = "black"
    ),
    
    axis.ticks = element_line(
      linewidth = 0.35,
      colour = "black"
    ),
    
    axis.ticks.length = unit(
      1.5,
      "mm"
    ),
    
    axis.text = element_text(
      colour = "black",
      size = 10
    ),
    
    axis.title = element_text(
      colour = "black",
      size = 11
    ),
    
    # grid
    panel.grid.major = element_line(
      linewidth = 0.25,
      colour = "#D8D8D8",
      linetype = "dotted"
    ),
    
    panel.grid.minor = element_blank(),
    
    # legend
    legend.position = c(
      0.035,
      0.985
    ),
    
    legend.justification = c(
      0,
      1
    ),
    
    legend.background = element_rect(
      fill = "white",
      colour = "#CFCFCF",
      linewidth = 0.25
    ),
    
    legend.key = element_blank(),
    
    legend.key.height = unit(
      9,
      "pt"
    ),
    
    legend.key.width = unit(
      10,
      "pt"
    ),
    
    legend.text = element_text(
      size = 8,
      colour = "black"
    ),
    
    legend.margin = margin(
      3,
      5,
      3,
      3
    ),
    
    # plot margins
    plot.margin = margin(
      4,
      6,
      3,
      3
    )
  )


## ---- display ----------------------------------------------------------------

print(p)


## ---- export PDF --------------------------------------------------------------

ggsave(
  filename = out_pdf,
  plot = p,
  width = 140,
  height = 135,
  units = "mm",
  device = function(filename, ...) {
    grDevices::pdf(
      file = filename,
      ...,
      useDingbats = FALSE
    )
  }
)


## ---- show saved location -----------------------------------------------------

cat(
  "\nPDF saved to:\n",
  normalizePath(out_pdf, winslash = "/", mustWork = FALSE),
  "\n"
)