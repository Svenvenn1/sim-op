# Load shared setup and instance
source("code/setup.R")

inst <- get_project_instance()

timeslots <- inst$timeslots
enrol <- inst$enrol
courses_vec <- inst$courses_vec
slot_orders <- inst$slot_orders

# Genetic algorithm search
run_ga <- function(
    courses_vec,
    slot_orders,
    enrol_data,
    pop_size = 80,
    n_generations = 300,
    tournament_size = 3,
    crossover_rate = 0.90,
    mutation_rate = 0.20,
    elite_count = 4,
    initial_solutions = list()
) {
  # Create initial random population
  population <- initialize_population(pop_size, courses_vec, slot_orders)
  # Seed population with previous solutions
  initial_solutions <- Filter(Negate(is.null), initial_solutions)
  
  if (length(initial_solutions) > 0) {
    n_seed <- min(length(initial_solutions), pop_size)
    
    for (i in seq_len(n_seed)) {
      seed_solution <- initial_solutions[[i]]
      seed_solution <- seed_solution[courses_vec]
      seed_solution <- repair_chromosome(seed_solution, slot_orders)
      names(seed_solution) <- courses_vec
      
      population[[i]] <- seed_solution
    }
  }
  
  # Store convergence history
  history <- data.table(
    generation = integer(),
    best_score = numeric(),
    mean_score = numeric(),
    worst_score = numeric()
  )
  
  best_solution <- NULL
  best_score <- Inf
  
  for (gen in seq_len(n_generations)) {
    # Evaluate current population
    scores <- evaluate_population(population, enrol_data)
    order_idx <- order(scores)
    
    # Update best solution found
    if (scores[order_idx[1]] < best_score) {
      best_score <- scores[order_idx[1]]
      best_solution <- population[[order_idx[1]]]
    }
    
    history <- rbind(
      history,
      data.table(
        generation = gen,
        best_score = min(scores),
        mean_score = mean(scores),
        worst_score = max(scores)
      )
    )
    
    # Keep best solutions unchanged
    new_population <- population[order_idx[seq_len(elite_count)]]
    
    # Select parents and create offspring
    while (length(new_population) < pop_size) {
      parent1 <- select_parent(population, scores, tournament_size)
      parent2 <- select_parent(population, scores, tournament_size)
      
      if (runif(1) < crossover_rate) {
        children <- crossover(parent1, parent2, slot_orders)
        child1 <- children[[1]]
        child2 <- children[[2]]
      } else {
        child1 <- parent1
        child2 <- parent2
      }
      
      # Apply mutation
      child1 <- mutate(child1, slot_orders, mutation_rate)
      child2 <- mutate(child2, slot_orders, mutation_rate)
      
      new_population[[length(new_population) + 1]] <- child1
      
      if (length(new_population) < pop_size) {
        new_population[[length(new_population) + 1]] <- child2
      }
    }
    
    population <- new_population
  }
  
  list(
    best_solution = best_solution,
    best_score = best_score,
    history = history
  )
}

set.seed(PROJECT_SEED)

# Load MIP and SA seed solutions
initial_solutions <- list(
  MIP = solution_from_timetable(
    file.path(output_dir, "mip_exam_timetable.csv"),
    courses_vec
  ),
  SA = solution_from_timetable(
    file.path(output_dir, "sa_exam_timetable.csv"),
    courses_vec
  )
)

# Run genetic algorithm
ga_result <- run_ga(
  courses_vec = courses_vec,
  slot_orders = slot_orders,
  enrol_data = enrol,
  pop_size = run_cfg$ga_pop_size,
  n_generations = run_cfg$ga_n_generations,
  tournament_size = 3,
  crossover_rate = 0.90,
  mutation_rate = 0.20,
  elite_count = run_cfg$ga_elite_count,
  initial_solutions = initial_solutions
)

# Validate and summarize solution
validate_solution(ga_result$best_solution, enrol)

ga_timetable <- solution_to_timetable(ga_result$best_solution, timeslots)
student_summary <- student_summary_from_solution(ga_result$best_solution, enrol)

# Save GA outputs
fwrite(ga_timetable, file.path(output_dir, "ga_exam_timetable.csv"))
fwrite(student_summary, file.path(output_dir, "ga_student_stress_summary.csv"))
fwrite(ga_result$history, file.path(output_dir, "ga_convergence_history.csv"))

# Plot GA convergence
p <- ggplot(ga_result$history, aes(x = generation, y = best_score)) +
  geom_line() +
  labs(
    title = "Genetic Algorithm Convergence",
    x = "Generation",
    y = "Best stress score"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(output_dir, "ga_convergence_plot.png"),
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

comparison_rows[["GA"]] <- summary_row_from_file(
  "Genetic algorithm",
  file.path(output_dir, "ga_student_stress_summary.csv")
)

# Save MIP, SA, and GA comparison
save_method_comparison(
  comparison_rows,
  "method_comparison_mip_sa_ga.csv"
)

# Print GA summary
cat("GA complete.\n")
cat("Best stress score:", ga_result$best_score, "\n")
cat("Back-to-back cases:", sum(student_summary$back_to_back), "\n")
cat("Gap-2 cases:", sum(student_summary$gap_2), "\n")
cat("Gap-3 cases:", sum(student_summary$gap_3), "\n")
cat("Average span:", mean(student_summary$span), "\n")
cat("Average minimum gap:", mean(student_summary$min_gap, na.rm = TRUE), "\n")