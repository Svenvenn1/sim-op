# Load shared setup and instance
source("code/setup.R")

inst <- get_project_instance()

timeslots <- inst$timeslots
enrol <- inst$enrol
courses_vec <- inst$courses_vec
slot_orders <- inst$slot_orders

# Simulated annealing search
simulated_annealing <- function(
    courses_vec,
    slot_orders,
    enrol_data,
    n_iter = 20000,
    initial_temp = 1000,
    cooling_rate = 0.9995,
    min_temp = 0.001
) {
  # Start from random feasible timetable
  current_solution <- random_solution(courses_vec, slot_orders)
  current_score <- evaluate_solution(current_solution, enrol_data)
  
  best_solution <- current_solution
  best_score <- current_score
  temp <- initial_temp
  
  # Store convergence history
  history <- data.table(
    iteration = integer(),
    best_score = numeric(),
    temperature = numeric()
  )
  
  for (iter in seq_len(n_iter)) {
    # Generate neighbouring timetable
    candidate_solution <- make_neighbour(current_solution, slot_orders)
    candidate_score <- evaluate_solution(candidate_solution, enrol_data)
    delta <- candidate_score - current_score
    
    # Accept improving or probabilistic worse move
    if (delta <= 0 || runif(1) < exp(-delta / temp)) {
      current_solution <- candidate_solution
      current_score <- candidate_score
    }
    
    # Update best solution found
    if (current_score < best_score) {
      best_solution <- current_solution
      best_score <- current_score
    }
    
    # Record progress every 100 iterations
    if (iter %% 100 == 0) {
      history <- rbind(
        history,
        data.table(
          iteration = iter,
          best_score = best_score,
          temperature = temp
        )
      )
    }
    
    # Cool temperature
    temp <- max(temp * cooling_rate, min_temp)
  }
  
  list(
    best_solution = best_solution,
    best_score = best_score,
    history = history
  )
}

set.seed(PROJECT_SEED)

# Run simulated annealing
sa_result <- simulated_annealing(
  courses_vec = courses_vec,
  slot_orders = slot_orders,
  enrol_data = enrol,
  n_iter = run_cfg$sa_n_iter,
  initial_temp = 1000,
  cooling_rate = run_cfg$sa_cooling_rate,
  min_temp = 0.001
)

# Validate and summarize solution
validate_solution(sa_result$best_solution, enrol)

sa_timetable <- solution_to_timetable(sa_result$best_solution, timeslots)
student_summary <- student_summary_from_solution(sa_result$best_solution, enrol)

# Save SA outputs
fwrite(sa_timetable, file.path(output_dir, "sa_exam_timetable.csv"))
fwrite(student_summary, file.path(output_dir, "sa_student_stress_summary.csv"))
fwrite(sa_result$history, file.path(output_dir, "sa_convergence_history.csv"))

# Plot SA convergence
p <- ggplot(sa_result$history, aes(x = iteration, y = best_score)) +
  geom_line() +
  labs(
    title = "Simulated Annealing Convergence",
    x = "Iteration",
    y = "Best stress score"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(output_dir, "sa_convergence_plot.png"),
  plot = p,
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

# Save MIP vs SA comparison
save_method_comparison(
  comparison_rows,
  "mip_vs_sa_comparison.csv"
)

# Print SA summary
cat("SA complete.\n")
cat("Best stress score:", sa_result$best_score, "\n")
cat("Back-to-back cases:", sum(student_summary$back_to_back), "\n")
cat("Gap-2 cases:", sum(student_summary$gap_2), "\n")
cat("Gap-3 cases:", sum(student_summary$gap_3), "\n")
cat("Average span:", mean(student_summary$span), "\n")
cat("Average minimum gap:", mean(student_summary$min_gap, na.rm = TRUE), "\n")