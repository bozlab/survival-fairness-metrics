suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readxl)
  library(stringr)
})

fairness_file <- "Fairness_Keya_12m.xlsx"
model_colors <- c(CoxPH = "#4E79A7", RSF = "#F28E2B", BlackBoost = "#59A14F")
attribute_labels <- c(
  Age_grouped = "Age", Gender = "Sex", Race_grouped = "Race",
  Marital_grouped = "Marital status", Income_group = "Income",
  Urban_Rural = "Urban/rural"
)

model_factor <- function(x) {
  x[x == "Cox"] <- "CoxPH"
  stopifnot(all(x %in% names(model_colors)))
  factor(x, levels = names(model_colors))
}

parse_interval <- function(x) {
  number <- "([0-9]+(?:[.][0-9]+)?)"
  pattern <- paste0("^\\s*", number, "\\s*\\[\\s*", number,
                    "\\s*,\\s*", number, "\\s*\\]\\s*$")
  parts <- str_match(x, pattern)
  if (anyNA(parts)) stop("Invalid estimate or interval in the fairness workbook.")
  tibble(estimate = as.numeric(parts[, 2]), lower = as.numeric(parts[, 3]),
         upper = as.numeric(parts[, 4]))
}

intersection_labels <- function(x) {
  vapply(strsplit(x, "×", fixed = TRUE), function(parts) {
    stopifnot(length(parts) == 2, all(parts %in% names(attribute_labels)))
    parts <- names(attribute_labels)[names(attribute_labels) %in% parts]
    paste(unname(attribute_labels[parts]), collapse = " × ")
  }, character(1), USE.NAMES = FALSE)
}

plot_data <- read_excel(fairness_file, sheet = "Fcap_boot_CI") |>
  transmute(Model = model_factor(Method), Intersection = intersection_labels(Combo),
            parse_interval(`F∩ [95% CI]`))
stopifnot(!anyNA(plot_data), !anyDuplicated(plot_data[c("Model", "Intersection")]))

display_order <- plot_data |>
  group_by(Intersection) |>
  summarise(max_estimate = max(estimate), .groups = "drop") |>
  arrange(max_estimate, Intersection) |>
  pull(Intersection)
plot_data <- mutate(plot_data, Intersection = factor(Intersection, levels = display_order))

figure7 <- ggplot(plot_data, aes(estimate, Intersection, color = Model)) +
  geom_vline(xintercept = 0, linewidth = 0.3, color = "grey60") +
  geom_pointrange(aes(xmin = lower, xmax = upper), orientation = "y",
                  position = position_dodge(width = 0.65),
                  linewidth = 0.4) +
  scale_color_manual(values = model_colors) +
  labs(x = "Intersectional fairness metric", y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "top")

print(figure7)
ggsave("Figure_7_intersectional_fairness_12m.png", figure7, width = 8.5, height = 7, dpi = 600)
ggsave("Figure_7_intersectional_fairness_12m.pdf", figure7, width = 8.5, height = 7)
