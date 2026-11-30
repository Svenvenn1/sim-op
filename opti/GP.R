# Load shared setup and instance
source("code/setup.R")

inst <- get_project_instance()

timeslots <- inst$timeslots
enrol <- inst$enrol
courses_vec <- inst$courses_vec
slot_orders <- inst$slot_orders

# Store candidate solutions
solutions <- list()

# Add candidate if available
add_solution <- function(name, solution) {
  if (!is.null(solution)) {
    solutions[[name]] <<- solution
  }
}

# Add previous method solutions
add_solution(
  "MIP",
  solution_from_timetable(
    file.path(output_dir, "mip_exam_timetable.csv"),
    courses_vec
  )
)

add_solution(
  "SA",
  solution_from_timetable(
    file.path(output_dir, "sa_exam_timetable.csv"),
    courses_vec
  )
)

add_solution(
  "GA",
  solution_from_timetable(
    file.path(output_dir, "ga_exam_timetable.csv"),
    courses_vec
  )
)

set.seed(PROJECT_SEED)

# Add random candidate solutions
for (i in seq_len(run_cfg$gp_random_candidates)) {
  add_solution(
    paste0("Random_", i),
    random_solution(courses_vec, slot_orders)
  )
}

# Define weighted SA settings
weight_grid <- data.table(
  run_id = 1:3,
  w_close = c(1.00, 0.50, 0.25),
  w_gap   = c(1.00, 1.00, 0.50),
  w_span  = c(0.25, 1.00, 1.50)
)

# Add weighted SA candidates
for (i in seq_len(nrow(weight_grid))) {
  w <- weight_grid[i]
  
  solution <- weighted_sa(
    courses_vec = courses_vec,
    slot_orders = slot_orders,
    enrol_data = enrol,
    w_close = w$w_close,
    w_gap = w$w_gap,
    w_span = w$w_span,
    n_iter = run_cfg$gp_weighted_sa_iter
  )
  
  add_solution(paste0("WeightedSA_", i), solution)
}

# Evaluate all candidates
candidate_rows <- list()

for (i in seq_along(solutions)) {
  comp <- evaluate_components(solutions[[i]], enrol)
  
  candidate_rows[[i]] <- cbind(
    data.table(
      candidate_id = i,
      source = names(solutions)[i]
    ),
    comp
  )
}

candidates <- rbindlist(candidate_rows, use.names = TRUE)

# Compute ideal objective values
ideal_close <- min(candidates$close_penalty)
ideal_gap <- max(candidates$average_min_gap)
ideal_span <- max(candidates$average_span)

# Compute objective ranges
range_close <- max(candidates$close_penalty) - min(candidates$close_penalty)
range_gap <- max(candidates$average_min_gap) - min(candidates$average_min_gap)
range_span <- max(candidates$average_span) - min(candidates$average_span)

if (range_close == 0) range_close <- 1
if (range_gap == 0) range_gap <- 1
if (range_span == 0) range_span <- 1

# Set Chebyshev weights
w_close <- 1
w_gap <- 1
w_span <- 1
epsilon <- 0.001

# Calculate normalized deviations
candidates[
  ,
  `:=`(
    d_close = (close_penalty - ideal_close) / range_close,
    d_gap = (ideal_gap - average_min_gap) / range_gap,
    d_span = (ideal_span - average_span) / range_span
  )
]

# Calculate Chebyshev value
candidates[
  ,
  chebyshev_value := pmax(
    w_close * d_close,
    w_gap * d_gap,
    w_span * d_span
  ) + epsilon * (
    w_close * d_close +
      w_gap * d_gap +
      w_span * d_span
  )
]

# Select best compromise candidate
setorder(candidates, chebyshev_value)

best_candidate <- candidates[1]
best_solution <- solutions[[best_candidate$candidate_id]]

# Validate and summarize GP solution
validate_solution(best_solution, enrol)

gp_timetable <- solution_to_timetable(best_solution, timeslots)
gp_summary <- student_summary_from_solution(best_solution, enrol)

# Save GP outputs
fwrite(candidates, file.path(output_dir, "gp_chebyshev_candidates.csv"))
fwrite(best_candidate, file.path(output_dir, "gp_chebyshev_solution.csv"))
fwrite(gp_timetable, file.path(output_dir, "gp_exam_timetable.csv"))
fwrite(gp_summary, file.path(output_dir, "gp_student_stress_summary.csv"))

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

# Save comparison with GP
save_method_comparison(
  comparison_rows,
  "method_comparison_with_gp.csv"
)

# Print GP summary
cat("Chebyshev GP complete.\n")
cat("Selected candidate:", best_candidate$source, "\n")
cat("Chebyshev value:", best_candidate$chebyshev_value, "\n")
cat("Close penalty:", best_candidate$close_penalty, "\n")
cat("Back-to-back cases:", best_candidate$total_back_to_back, "\n")
cat("Gap-2 cases:", best_candidate$total_gap_2, "\n")
cat("Gap-3 cases:", best_candidate$total_gap_3, "\n")
cat("Average span:", best_candidate$average_span, "\n")
cat("Average minimum gap:", best_candidate$average_min_gap, "\n")