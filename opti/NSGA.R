# Load shared setup
source("code/setup.R")

# NSGA-II implementation using mco::nsga2

# Load mco package
if (!requireNamespace("mco", quietly = TRUE)) {
  install.packages("mco")
}
library(mco)

# Load project instance
inst <- get_project_instance()

timeslots <- inst$timeslots
enrol <- inst$enrol
courses_vec <- inst$courses_vec
slot_orders <- inst$slot_orders

# Set NSGA-II bounds
n_courses <- as.integer(length(courses_vec))
lower_slot <- as.numeric(min(slot_orders))
upper_slot <- as.numeric(max(slot_orders))

# Adjust population size for mco
mco_pop_size <- as.integer(ceiling(run_cfg$nsga_pop_size / 4) * 4)

# Repair decoded timetable deterministically
repair_solution_deterministic <- function(solution, slot_orders) {
  names_solution <- names(solution)
  solution <- as.integer(solution)
  names(solution) <- names_solution

  slot_orders <- sort(as.integer(slot_orders))
  used <- integer()

  for (k in seq_along(solution)) {
    original_value <- solution[k]

    if (!(original_value %in% slot_orders) || original_value %in% used) {
      available <- slot_orders[!(slot_orders %in% used)]

      if (length(available) == 0) {
        stop("No available timeslots left during repair.")
      }

      # Choose the available slot closest to the candidate value.
      # Ties are broken by selecting the smaller slot order.
      solution[k] <- available[which.min(abs(available - original_value))]
    }

    used <- c(used, solution[k])
  }

  names(solution) <- names_solution
  solution
}

# Decode continuous NSGA-II vector
decode_nsga_solution <- function(x, courses_vec, slot_orders) {
  slot_values <- round(as.numeric(x))
  slot_values <- pmin(pmax(slot_values, min(slot_orders)), max(slot_orders))

  solution <- slot_values
  names(solution) <- courses_vec

  # In the processed dataset all selected courses conflict pairwise, so a
  # feasible solution needs unique timeslots. The repair below enforces this.
  repair_solution_deterministic(solution, slot_orders)
}

# Ensure courses are named correctly
ensure_named_solution <- function(solution, courses_vec) {
  solution <- as.integer(solution)
  
  if (is.null(names(solution)) || length(names(solution)) != length(solution)) {
    names(solution) <- courses_vec
  }
  
  solution <- solution[courses_vec]
  
  if (any(is.na(solution))) {
    stop("Solution could not be matched to courses.")
  }
  
  solution
}

# Evaluate NSGA-II candidate
exam_eval_fn <- function(x) {
  solution <- decode_nsga_solution(x, courses_vec, slot_orders)
  solution <- ensure_named_solution(solution, courses_vec)
  obj <- objective_vector(solution, enrol)

  # Safety check for mco::nsga2.
  obj[!is.finite(obj)] <- 1e9

  as.numeric(obj)
}

# Handle invalid objective values
safe_objective_vector <- function(solution, enrol_data) {
  obj <- objective_vector(solution, enrol_data)
  
  if (length(obj) != 3 || any(!is.finite(obj)) || any(is.na(obj))) {
    obj <- c(
      close_penalty = 1e9,
      neg_min_gap = 1e9,
      neg_span = 1e9
    )
  }
  
  as.numeric(obj)
}

set.seed(PROJECT_SEED)

# Run NSGA-II
result <- mco::nsga2(
  fn = exam_eval_fn,
  idim = n_courses,
  odim = 3,
  lower.bounds = as.numeric(rep(lower_slot, n_courses)),
  upper.bounds = as.numeric(rep(upper_slot, n_courses)),
  popsize = as.integer(mco_pop_size),
  generations = as.integer(run_cfg$nsga_n_generations)
)

# Decode final NSGA-II population
nsga_solutions <- lapply(seq_len(nrow(result$par)), function(i) {
  solution <- decode_nsga_solution(result$par[i, ], courses_vec, slot_orders)
  ensure_named_solution(solution, courses_vec)
})

nsga_source <- rep("mco_NSGAII", length(nsga_solutions))

# Keep only NSGA-II solutions
all_solutions <- nsga_solutions
all_source <- nsga_source

# Calculate objective matrix
all_objectives <- t(sapply(
  all_solutions,
  safe_objective_vector,
  enrol_data = enrol
))

all_objectives <- as.matrix(all_objectives)
storage.mode(all_objectives) <- "double"

valid_objective_rows <- complete.cases(all_objectives) &
  apply(all_objectives, 1, function(z) all(is.finite(z)))

# Remove invalid objective rows
if (any(!valid_objective_rows)) {
  warning(sum(!valid_objective_rows), " invalid objective rows removed before Pareto sorting.")
  all_solutions <- all_solutions[valid_objective_rows]
  all_source <- all_source[valid_objective_rows]
  all_objectives <- all_objectives[valid_objective_rows, , drop = FALSE]
}

# Extract first Pareto front
sort_result <- fast_non_dominated_sort(all_objectives)
front_idx <- sort_result$fronts[[1]]

# Build Pareto front table
pareto_rows <- list()

for (k in seq_along(front_idx)) {
  idx <- front_idx[k]
  comp <- evaluate_components(all_solutions[[idx]], enrol)

  pareto_rows[[k]] <- cbind(
    data.table(
      solution_id = k,
      candidate_index = idx,
      source = all_source[idx]
    ),
    comp
  )
}

pareto_dt <- rbindlist(pareto_rows, use.names = TRUE, fill = TRUE)
setorder(pareto_dt, close_penalty, -average_min_gap, -average_span)

# Confirm front source is NSGA-II
if (any(pareto_dt$source != "mco_NSGAII")) {
  stop("NSGA-II Pareto front still contains non-NSGA solutions.")
}

# Select representative solution
representative_index <- pareto_dt$candidate_index[1]
representative_solution <- all_solutions[[representative_index]]
representative_solution <- ensure_named_solution(representative_solution, courses_vec)

representative_comp <- evaluate_components(representative_solution, enrol)

# Validate and summarize representative
validate_solution(representative_solution, enrol)

representative_timetable <- solution_to_timetable(representative_solution, timeslots)
representative_summary <- student_summary_from_solution(representative_solution, enrol)

# Save NSGA-II outputs
fwrite(pareto_dt, file.path(output_dir, "nsga2_pareto_front.csv"))
fwrite(representative_timetable, file.path(output_dir, "nsga2_representative_timetable.csv"))
fwrite(representative_summary, file.path(output_dir, "nsga2_student_stress_summary.csv"))

# Save final population objectives
mco_population_dt <- as.data.table(t(sapply(
  nsga_solutions,
  safe_objective_vector,
  enrol_data = enrol
)))
setnames(mco_population_dt, c("close_penalty", "neg_average_min_gap", "neg_average_span"))
mco_population_dt[, source := "mco_NSGAII"]
fwrite(mco_population_dt, file.path(output_dir, "nsga2_mco_final_population.csv"))

# Save final front summary
nsga2_history <- data.table(
  generation = run_cfg$nsga_n_generations,
  best_close_penalty = min(pareto_dt$close_penalty),
  best_average_min_gap = max(pareto_dt$average_min_gap),
  best_average_span = max(pareto_dt$average_span),
  front_size = nrow(pareto_dt)
)

fwrite(nsga2_history, file.path(output_dir, "nsga2_convergence_history.csv"))

# Plot penalty versus minimum gap
p1 <- ggplot(
  pareto_dt,
  aes(x = close_penalty, y = average_min_gap, shape = source)
) +
  geom_point(size = 3, alpha = 0.85) +
  labs(
    title = "NSGA-II Pareto Front: Close-Exam Penalty vs Minimum Gap",
    subtitle = "NSGA-II implemented using mco::nsga2",
    x = "Close-exam penalty, lower is better",
    y = "Average minimum gap, higher is better",
    shape = "Source"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(output_dir, "nsga2_pareto_close_vs_mingap.png"),
  plot = p1,
  width = 7,
  height = 4,
  dpi = 300
)

# Plot penalty versus exam span
p2 <- ggplot(
  pareto_dt,
  aes(x = close_penalty, y = average_span, shape = source)
) +
  geom_point(size = 3, alpha = 0.85) +
  labs(
    title = "NSGA-II Pareto Front: Close-Exam Penalty vs Exam Span",
    subtitle = "NSGA-II implemented using mco::nsga2",
    x = "Close-exam penalty, lower is better",
    y = "Average exam span, higher is better",
    shape = "Source"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(output_dir, "nsga2_pareto_close_vs_span.png"),
  plot = p2,
  width = 7,
  height = 4,
  dpi = 300
)

comparison_rows <- list()

comparison_rows[["MIP"]] <- summary_row_from_file(
  "MIP feasibility baseline",
  file.path(output_dir, "mip_student_stress_summary.csv")
)

comparison_rows[["SA"]] <- summary_row_from_file(
  "Simulated annealing",
  file.path(output_dir, "sa_student_stress_summary.csv")
)

comparison_rows[["GA"]] <- summary_row_from_file(
  "Genetic algorithm",
  file.path(output_dir, "ga_student_stress_summary.csv")
)

comparison_rows[["Chebyshev GP"]] <- summary_row_from_file(
  "Chebyshev goal programming",
  file.path(output_dir, "gp_student_stress_summary.csv")
)

comparison_rows[["NSGA-II"]] <- summary_row_from_file(
  "NSGA-II representative",
  file.path(output_dir, "nsga2_student_stress_summary.csv")
)

# Save final method comparison
save_method_comparison(
  comparison_rows,
  "method_comparison_final.csv"
)

# Print NSGA-II summary
cat("NSGA-II complete using mco::nsga2.\n")
cat("mco final population size:", length(nsga_solutions), "\n")
cat("Final Pareto front size:", nrow(pareto_dt), "\n")
cat("Representative source:", pareto_dt$source[1], "\n")
cat("Representative close penalty:", representative_comp$close_penalty, "\n")
cat("Representative back-to-back cases:", representative_comp$total_back_to_back, "\n")
cat("Representative gap-2 cases:", representative_comp$total_gap_2, "\n")
cat("Representative gap-3 cases:", representative_comp$total_gap_3, "\n")
cat("Representative average span:", representative_comp$average_span, "\n")
cat("Representative average minimum gap:", representative_comp$average_min_gap, "\n")
