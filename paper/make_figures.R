# Figure generator for the ivcheck R Journal paper.
#
# Builds two figures into paper/figures/:
#   fig-card-bootstrap.pdf   Kitagawa bootstrap distribution on Card 1995
#   fig-power-curve.pdf      Kitagawa power curve under increasing violation
#
# Run from the package root after devtools::load_all(".") or with the
# installed version on the library path.

suppressPackageStartupMessages({
  library(ivcheck)
  library(ggplot2)
  library(showtext)
})

# Register Helvetica for chart text when the macOS font is present;
# otherwise fall back to the platform default so the script runs on
# Linux and Windows (e.g. a referee's machine or the journal build).
.helvetica <- "/System/Library/Fonts/Helvetica.ttc"
.use_helvetica <- file.exists(.helvetica)
if (.use_helvetica) {
  font_add("HelveticaNeue",
           regular = .helvetica,
           bold    = .helvetica,
           italic  = .helvetica)
  showtext_auto()
  showtext_opts(dpi = 300)
}

fig_dir <- "paper/figures"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

ok_blue   <- "#0072B2"
ok_orange <- "#E69F00"
ok_green  <- "#009E73"
ok_red    <- "#D55E00"
ok_purple <- "#CC79A7"
ok_sky    <- "#56B4E9"

fam <- if (.use_helvetica) "HelveticaNeue" else "sans"

theme_wp <- function(base_size = 10) {
  theme_bw(base_size = base_size, base_family = fam) +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      panel.border = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(linewidth = 0.25, colour = "grey85"),
      axis.line = element_line(linewidth = 0.35, colour = "grey25"),
      axis.ticks = element_line(linewidth = 0.35, colour = "grey25"),
      axis.ticks.length = unit(2.5, "pt"),
      axis.text = element_text(size = base_size, colour = "grey20"),
      axis.title = element_text(size = base_size, colour = "grey20"),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1, family = fam),
      legend.key.height = unit(10, "pt"),
      legend.key.width = unit(22, "pt"),
      plot.margin = margin(6, 10, 6, 6)
    )
}

# -----------------------------------------------------------------------------
# Figure 1: Kitagawa bootstrap distribution on Card (1995) data.
# -----------------------------------------------------------------------------
set.seed(1)
data(card1995, envir = environment())
k_card <- iv_kitagawa(
  card1995$lwage,
  card1995$college,
  card1995$near_college,
  n_boot = 1000,
  parallel = FALSE
)

df_boot <- data.frame(stat = k_card$boot_stats)
crit_95 <- quantile(df_boot$stat, 0.95, na.rm = TRUE)

p_boot <- ggplot(df_boot, aes(x = stat)) +
  geom_histogram(bins = 40, fill = ok_blue, colour = "white", alpha = 0.85) +
  geom_vline(xintercept = k_card$statistic,
             colour = ok_red, linewidth = 0.9) +
  geom_vline(xintercept = crit_95,
             colour = "grey40", linetype = "dashed", linewidth = 0.5) +
  # Label sits left of the observed line, clear of the bars; a bootstrap
  # p-value of zero is reported as below 1 / n_boot.
  annotate("text",
           x = k_card$statistic - 0.1,
           y = 80,
           label = sprintf("observed T = %.2f\n%s",
                           k_card$statistic,
                           if (k_card$p_value == 0) "p < 0.001"
                           else sprintf("p = %.3f", k_card$p_value)),
           hjust = 1, size = 3.2, family = fam, colour = ok_red) +
  scale_x_continuous(expand = expansion(mult = c(0.04, 0.08))) +
  labs(x = "Bootstrap statistic", y = "Frequency") +
  theme_wp()

ggsave(file.path(fig_dir, "fig-card-bootstrap.pdf"),
       p_boot, width = 5.5, height = 3.4, device = cairo_pdf)

# The table of Card results: nothing, age, and the five covariates of Kitagawa
# (2015, Table I) reduced to the fitted probability of the instrument.
card1995$p_near <- fitted(glm(
  near_college ~ smsa + smsa66 + black + south + south66,
  family = binomial, data = card1995
))
card_test <- function(x = NULL) {
  set.seed(1)
  r <- iv_mw(card1995$lwage, card1995$college, card1995$near_college, x = x,
             n_boot = 5000, parallel = FALSE)
  list(statistic = r$statistic, p = r$p_value, binding = r$binding)
}
first_stage <- summary(lm(college ~ near_college + p_near, data = card1995))

# The seven groups of Mourifie and Wan (2014, Tables 11 and 12). They leave out
# the eighth, black men outside the South and outside cities, who number five.
card_groups <- do.call(rbind, lapply(
  split(card1995, with(card1995, paste(
    ifelse(black == 1, "B", "NB"), ifelse(south66 == 1, "S", "NS"),
    ifelse(smsa66 == 1, "M", "NM"), sep = ","
  ))),
  function(g) {
    if (nrow(g) <= 5) return(NULL)
    set.seed(1)
    # Several first stages are weak, which the function warns about.
    r <- suppressWarnings(iv_kitagawa(g$lwage, g$college, g$near_college,
                                      n_boot = 5000, parallel = FALSE))
    data.frame(n = nrow(g), near = mean(g$college[g$near_college == 1]),
               far = mean(g$college[g$near_college == 0]),
               statistic = r$statistic, p = r$p_value)
  }
))
card_groups$group <- rownames(card_groups)
saveRDS(list(
  none = card_test(),
  age  = card_test(card1995$age),
  five = card_test(card1995$p_near),
  groups = card_groups,
  f    = first_stage$coefficients["near_college", "t value"]^2
), file.path("paper", "card_stats.rds"))

nreps_power_kit <- 300

# -----------------------------------------------------------------------------
# Figure 2: Power curve for iv_kitagawa under increasing violation size.
# -----------------------------------------------------------------------------
set.seed(2)
n <- 500
z <- sample(0:1, n, replace = TRUE)
d <- rbinom(n, 1, 0.3 + 0.4 * z)
y <- rnorm(n, mean = d)

power_grid <- seq(0, 2.0, length.out = 7)
pc <- iv_power(y, d, z,
               method = "kitagawa",
               n_sims = nreps_power_kit,
               delta_grid = power_grid,
               n_boot = 300,
               parallel = FALSE)

p_power <- ggplot(pc, aes(delta, power)) +
  geom_hline(yintercept = 0.05, linetype = "dashed",
             colour = "grey55", linewidth = 0.35) +
  geom_line(colour = ok_blue, linewidth = 0.8) +
  geom_point(colour = ok_blue, size = 2.2) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     labels = scales::label_number(accuracy = 0.01)) +
  labs(x = "Violation size (delta, in units of sigma)",
       y = "Rejection probability") +
  theme_wp()

ggsave(file.path(fig_dir, "fig-power-curve.pdf"),
       p_power, width = 5.5, height = 3.4, device = cairo_pdf)

# Save the power curve and replication count, which the paper quotes.
saveRDS(
  list(nreps_power_kit = nreps_power_kit,
       kitagawa = as.data.frame(pc)),
  file.path("paper", "power_stats.rds")
)

cat("\n--- figures built ---\n")
