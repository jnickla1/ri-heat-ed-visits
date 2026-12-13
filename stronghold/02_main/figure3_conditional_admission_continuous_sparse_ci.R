## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
# Figure 3: continuous marginally standardized admission probabilities with
# sparse point-and-whisker confidence intervals.
#
# Run after the conditional-admission model script has created:
#   conditional_models
#   conditional_counts
# and either conditional_admission_estimates or temperature_reference.

library(data.table)
library(dlnm)
library(ggplot2)

needed <- c("conditional_models", "conditional_counts")
missing <- needed[!vapply(needed, exists, logical(1), inherits = TRUE)]
if (length(missing)) stop("Missing: ", paste(missing, collapse = ", "))

constant_basis <- function(basis, temperature) {
  lag_range <- attr(basis, "lag")
  history <- matrix(rep(temperature, diff(lag_range) + 1L), nrow = 1L)
  do.call(crossbasis, list(
    x = history,
    lag = lag_range,
    argvar = attr(basis, "argvar"),
    arglag = attr(basis, "arglag")
  ))
}

make_standardizer <- function(result) {
  model <- result$model
  basis <- result$basis
  X <- model.matrix(model)
  beta <- coef(model)
  V <- vcov(model)

  if (!identical(colnames(X), names(beta))) {
    stop("Model matrix and coefficients do not align for ", result$outcome)
  }
  if (anyNA(beta) || anyNA(V)) {
    stop("Aliased coefficients in ", result$outcome)
  }

  basis_cols <- grep("^basis", colnames(X))
  if (length(basis_cols) != ncol(basis)) {
    stop("Temperature-basis columns not identified for ", result$outcome)
  }
  other_cols <- setdiff(seq_len(ncol(X)), basis_cols)
  w <- model$prior.weights
  if (is.null(w) || length(w) != nrow(X)) {
    stop("Grouped-binomial weights unavailable for ", result$outcome)
  }
  W <- sum(w)
  X_other <- X[, other_cols, drop = FALSE]
  eta_without_temperature <- as.numeric(X_other %*% beta[other_cols])
  if (!is.null(model$offset)) {
    eta_without_temperature <- eta_without_temperature + model$offset
  }

  function(temperature) {
    b_new <- as.numeric(constant_basis(basis, temperature))
    eta <- eta_without_temperature + sum(b_new * beta[basis_cols])
    p <- plogis(eta)
    p_bar <- sum(w * p) / W

    # Delta-method uncertainty for the marginally standardized probability.
    dp <- p * (1 - p)
    gradient <- numeric(length(beta))
    gradient[other_cols] <- colSums(X_other * (w * dp)) / W
    gradient[basis_cols] <- b_new * sum(w * dp) / W
    gradient_logit <- gradient / (p_bar * (1 - p_bar))
    se_logit <- sqrt(drop(t(gradient_logit) %*% V %*% gradient_logit))
    limits <- plogis(qlogis(p_bar) + qnorm(c(.025, .975)) * se_logit)

    data.table(
      temperature_C = temperature,
      predicted_probability = p_bar,
      lower_95_CI = limits[1L],
      upper_95_CI = limits[2L],
      modeled_presentations = W
    )
  }
}

percentiles <- c(.85, .90, .95, .99)
percentile_names <- paste0("p", percentiles * 100)

# Reuse the exact temperatures reported with the conditional OR estimates.
if (exists("conditional_admission_estimates", inherits = TRUE)) {
  percentile_temperatures <- as.data.table(
    get("conditional_admission_estimates", inherits = TRUE)
  )[outcome == "all_cause" & percentile %in% percentile_names][
    match(percentile_names, percentile), temperature_C
  ]
} else if (exists("temperature_reference", inherits = TRUE)) {
  percentile_temperatures <- unname(quantile(
    get("temperature_reference", inherits = TRUE)$b0,
    percentiles,
    na.rm = TRUE
  ))
} else {
  stop(
    "Need conditional_admission_estimates or the ZIP-day ",
    "temperature_reference from the model script."
  )
}

if (length(percentile_temperatures) != 4L ||
    any(!is.finite(percentile_temperatures))) {
  stop("Could not identify all four percentile temperatures.")
}

p50_temperature <- if (exists("conditional_admission_estimates", inherits = TRUE)) {
  p50_row <- as.data.table(
    get("conditional_admission_estimates", inherits = TRUE)
  )[outcome == "all_cause" & percentile == "p50"]
  if (nrow(p50_row) == 1L) p50_row$temperature_C else
    unname(quantile(
      get("temperature_reference", inherits = TRUE)$b0, .50, na.rm = TRUE
    ))
} else {
  unname(quantile(
    get("temperature_reference", inherits = TRUE)$b0, .50, na.rm = TRUE
  ))
}
if (!is.finite(p50_temperature)) stop("Could not compute p50 temperature.")
p70_temperature <- if (exists("conditional_admission_estimates", inherits = TRUE)) {
  p70_row <- as.data.table(
    get("conditional_admission_estimates", inherits = TRUE)
  )[outcome == "all_cause" & percentile == "p70"]
  if (nrow(p70_row) == 1L) p70_row$temperature_C else
    unname(quantile(
      get("temperature_reference", inherits = TRUE)$b0, .70, na.rm = TRUE
    ))
} else {
  unname(quantile(
    get("temperature_reference", inherits = TRUE)$b0, .70, na.rm = TRUE
  ))
}
if (!is.finite(p70_temperature)) stop("Could not compute p70 temperature.")

reference_temperature_C <- 18
checkpoint_temperatures <- c(
  reference_temperature_C,
  p50_temperature,
  p70_temperature,
  percentile_temperatures
)
checkpoint_names <- c("reference","p50", "p70", percentile_names)

# A 0.05 C grid makes the displayed line effectively continuous while keeping
# the original nonlinear temperature specification unchanged.
dense_temperatures <- sort(unique(c(
  seq(
    reference_temperature_C,
    max(percentile_temperatures),
    by = .05
  ),
  checkpoint_temperatures
)))

model_names <- c("all_cause", "renal", "fluid")
if (!all(model_names %in% names(conditional_models))) {
  stop("conditional_models must contain all_cause, renal, and fluid")
}

standardize_grid <- function(result, temperatures) {
  standardizer <- make_standardizer(result)
  answer <- rbindlist(lapply(
    temperatures,
    standardizer
  ))
  answer[, outcome := result$outcome]
  answer
}

standardized_admission_probability_curves <- rbindlist(lapply(
  conditional_models[model_names],
  standardize_grid,
  temperatures = dense_temperatures
))

standardized_admission_probability_checkpoints <-
  standardized_admission_probability_curves[
    temperature_C %in% checkpoint_temperatures
  ]
standardized_admission_probability_checkpoints[, `:=`(
  checkpoint = checkpoint_names[match(
    temperature_C, checkpoint_temperatures
  )],
  percentile = c(NA_real_, .50, .70, percentiles)[match(
    temperature_C, checkpoint_temperatures
  )]
)]

probability_columns <- c(
  "predicted_probability", "lower_95_CI", "upper_95_CI"
)
for (column in probability_columns) {
  standardized_admission_probability_curves[
    , paste0(column, "_percent") := 100 * get(column)
  ]
  standardized_admission_probability_checkpoints[
    , paste0(column, "_percent") := 100 * get(column)
  ]
}

fwrite(
  standardized_admission_probability_curves,
  file.path(ROOT, "AnnalsED_figures/conditional_admission_standardized_probability_curves.csv")
)
fwrite(
  standardized_admission_probability_checkpoints,
  file.path(ROOT, "AnnalsED_figures/conditional_admission_standardized_probability_checkpoints.csv")
)

outcome_labels <- c(
  all_cause = "All ED Visits",
  renal = "Renal Diagnoses",
  fluid = "Fluid / Electrolyte Diagnoses"
)
colors <- c(
  "All ED Visits" = "#888888",
  "Renal Diagnoses" = "#D18F00",
  "Fluid / Electrolyte Diagnoses" = "#4C78A8"
)
shapes <- c(
  "All ED Visits" = 16,
  "Renal Diagnoses" = 17,
  "Fluid / Electrolyte Diagnoses" = 15
)

prepare_plot_data <- function(d) {
  answer <- copy(d)
  answer[, outcome_label := factor(
    outcome_labels[outcome],
    levels = unname(outcome_labels[model_names])
  )]
  answer
}

curve_data <- prepare_plot_data(standardized_admission_probability_curves)
checkpoint_data <- prepare_plot_data(
  standardized_admission_probability_checkpoints
)

# Offset only the checkpoint markers and whiskers. Curves remain at their exact
# temperatures and the offset carries no statistical meaning.
point_dodge <- position_dodge(width = .18)
x_limits <- c(reference_temperature_C-0.5, max(percentile_temperatures))
x_breaks <- seq(
  ceiling(x_limits[1] / 2) * 2,
  floor(x_limits[2] / 2) * 2,
  by = 2
)

figure3 <- ggplot(
  curve_data,
  aes(
    x = temperature_C,
    y = predicted_probability_percent,
    color = outcome_label,
    group = outcome_label
  )
) +
  geom_line(linewidth = 1.0) +
  geom_errorbar(
    data = checkpoint_data,
    aes(
      ymin = lower_95_CI_percent,
      ymax = upper_95_CI_percent
    ),
    width = .22,
    linewidth = .65,
    position = point_dodge,
    show.legend = FALSE
  ) +
  geom_point(
    data = checkpoint_data,
    aes(shape = outcome_label),
    size = 1.5,
    stroke = .9,
    position = point_dodge
  ) +
  annotate( "text", x=checkpoint_temperatures + c(0,0,0,-0.3,0.2,0,0), y=39,
    label = c("Reference\n(18°C)","50th\npercentile", "70th\npercentile",
              "85th\npercentile",
              "90th\npercentile",
              "95th\npercentile",
              "99th\npercentile"
    ),
    color = "grey30",
    size = 3,
    lineheight = .9,
    vjust = 1
  )+ # coord_cartesian(clip = "off")+
  scale_color_manual(values = colors) +
  scale_shape_manual(values = shapes) +
  scale_x_continuous(
    name = "Mean temperature (°C)",
    breaks = x_breaks,
    expand = expansion(add = .4)
  ) +
  scale_y_continuous(
    name = "Probability of admission by cause\namong ED patients (%)",
    labels = function(x) sprintf("%.0f%%", x),
    limits = c(NA,40.5),
    breaks = seq(24,40,by=4),
    expand = expansion(mult = c(.08, .12))
  ) +
  labs(color = NULL, shape = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position =c(0.001,0.98),#"top",
    legend.justification = c(0,1),#"left",
    legend.direction = "horizontal",
    legend.background = element_rect(fill = alpha("white",0.85),linewidth=0.3),
    axis.text = element_text(size=13)
  )

# Save first, then print so the final drawing targets the RStudio plot device.
ggsave(
  file.path(ROOT, "AnnalsED_figures/figure3_conditional_admission_continuous_sparse_ci.png"),
  figure3,
  width = 8.2,
  height = 5.4,
  units = "in",
  dpi = 400,
  bg = "white"
)
ggsave(
  file.path(ROOT, "AnnalsED_figures/figure3_conditional_admission_continuous_sparse_ci.pdf"),
  figure3,
  width = 8.2,
  height = 5.4,
  units = "in",
  device = cairo_pdf
)
print(figure3)

message(
  "Saved the continuous Figure 3 PNG/PDF and dense/checkpoint CSV files."
)
