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

# Concordance imparity comes from the original model evaluation workbook.
ci_file <- "Table_OS_Fairness(1).xlsx"
if (!file.exists(ci_file)) ci_file <- "Table_OS_Fairness.xlsx"

fi <- read_excel(fairness_file, sheet = "Fi_boot_CI") |>
  distinct(Method, `Fi [95% CI]`) |>
  transmute(Model = model_factor(Method), Attribute = "All patients",
            Panel = "A  Individual fairness",
            parse_interval(`Fi [95% CI]`))
stopifnot(nrow(fi) == length(model_colors), !anyDuplicated(fi$Model))

fg <- read_excel(fairness_file, sheet = "Fg_boot_CI") |>
  transmute(Model = model_factor(Method), Attribute = unname(attribute_labels[Sensitive]),
            Panel = "C  Group fairness",
            parse_interval(`Fg [95% CI]`))

ci <- read_excel(ci_file, sheet = "Fairness_CI_FCI_FCG_Boot") |>
  transmute(Model = model_factor(Method), Attribute = unname(attribute_labels[Sensitive]),
            Panel = "B  Concordance imparity (%)",
            estimate = CI_mean, lower = CI_lower, upper = CI_upper)

plot_data <- bind_rows(fi, ci, fg) |>
  mutate(Attribute = factor(Attribute, levels = c("All patients", unname(attribute_labels))),
         Panel = factor(Panel, levels = c(unique(fi$Panel), unique(ci$Panel), unique(fg$Panel))))
stopifnot(!anyNA(plot_data), !anyDuplicated(plot_data[c("Model", "Attribute", "Panel")]))

dodge <- position_dodge(width = 0.76)
figure6 <- ggplot(plot_data, aes(Attribute, estimate, fill = Model)) +
  geom_col(position = dodge, width = 0.67) +
  geom_errorbar(aes(ymin = lower, ymax = upper), position = dodge,
                width = 0.18, linewidth = 0.35) +
  facet_wrap(vars(Panel), nrow = 1, scales = "free") +
  scale_fill_manual(values = model_colors) +
  labs(x = NULL, y = "Metric estimate") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        panel.grid.major.x = element_blank(), legend.position = "top",
        axis.text.x = element_text(angle = 45, hjust = 1))

print(figure6)
ggsave("Figure_6_fairness_12m.png", figure6, width = 12, height = 4.2, dpi = 600)
ggsave("Figure_6_fairness_12m.pdf", figure6, width = 12, height = 4.2)
