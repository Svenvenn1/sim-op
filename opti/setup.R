options(datatable.verbose = FALSE)

# Install and use packages
pkgs <- c("data.table", "ggplot2", "Rglpk", "slam")
to_install <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(to_install) > 0) install.packages(to_install)

library(data.table)
library(ggplot2)
library(Rglpk)
library(slam)

# Set directories for project data and output
project_dir <- getwd()
data_dir <- file.path(project_dir, "data", "exam-schedule")
output_dir <- file.path(project_dir, "output")

RUN_MODE <- "final"
# Use "fast" while testing.
# Change to "final" before producing final results.

# Fixed project settings
PROJECT_MAX_COURSES <- 22
PROJECT_MAX_SLOTS <- NULL
PROJECT_SEED <- 5071

# Load prject instance
get_project_instance <- function() {
  load_exam_instance(
    max_courses = PROJECT_MAX_COURSES,
    max_slots = PROJECT_MAX_SLOTS,
    seed = PROJECT_SEED
  )
}

# Set seed for reproducability
set.seed(2026)

# Set run time settings
run_cfg <- switch(
  RUN_MODE,
  
  # Fast settings
  fast = list(
    sa_n_iter = 5000,
    sa_cooling_rate = 0.9990,
    
    ga_pop_size = 50,
    ga_n_generations = 120,
    ga_elite_count = 3,
    
    gp_random_candidates = 2,
    gp_weighted_sa_iter = 300,
    
    nsga_pop_size = 35,
    nsga_n_generations = 40
  ),
  
  # Final settings
  final = list(
    sa_n_iter = 20000,
    sa_cooling_rate = 0.9995,
    
    ga_pop_size = 80,
    ga_n_generations = 300,
    ga_elite_count = 4,
    
    gp_random_candidates = 3,
    gp_weighted_sa_iter = 500,
    
    nsga_pop_size = 50,
    nsga_n_generations = 80
  ),
  
  stop("RUN_MODE must be either 'fast' or 'final'.")
)

# Check and create directories
if (!dir.exists(output_dir)) dir.create(output_dir)
if (!dir.exists(data_dir)) stop("Data folder not found.")

# Standardize names
clean_names <- function(x) {
  tolower(gsub("[^a-z0-9]+", "_", x))
}

# Read CSV
read_clean <- function(file) {
  dt <- fread(file.path(data_dir, file))
  setnames(dt, clean_names(names(dt)))
  dt
}

# Find matching column name
find_col <- function(dt, candidates, label) {
  hit <- intersect(candidates, names(dt))
  if (length(hit) == 0) stop(paste("Could not find", label))
  hit[1]
}

# Load and prepare exam timetabling instance
load_exam_instance <- function(max_courses = 22, max_slots = NULL, seed = 5071) {
  set.seed(seed)
  
  courses <- read_clean("courses.csv")
  schedule <- read_clean("schedule.csv")
  timeslots <- read_clean("timeslots.csv")
  
  course_col <- find_col(
    schedule,
    c("course_id", "courseid", "course", "exam_id", "examid"),
    "course id"
  )
  
  student_col <- find_col(
    schedule,
    c("student_id", "studentid", "student"),
    "student id"
  )
  
  timeslot_col <- find_col(
    timeslots,
    c("timeslot_id", "slot_id", "timeslotid", "id"),
    "timeslot id"
  )
  
  setnames(schedule, course_col, "course_id")
  setnames(schedule, student_col, "student_id")
  setnames(timeslots, timeslot_col, "timeslot_id")
  
  schedule[, course_id := as.character(course_id)]
  schedule[, student_id := as.character(student_id)]
  timeslots[, timeslot_id := as.character(timeslot_id)]
  
  day_col <- intersect(c("day", "date"), names(timeslots))
  start_col <- intersect(c("start_time", "start", "time_start"), names(timeslots))
  
  day_order <- c(
    Monday = 1L,
    Tuesday = 2L,
    Wednesday = 3L,
    Thursday = 4L,
    Friday = 5L,
    Saturday = 6L,
    Sunday = 7L
  )
  
  parse_time_minutes <- function(x) {
    x <- as.character(x)
    hour <- suppressWarnings(as.integer(substr(x, 1, 2)))
    minute <- suppressWarnings(as.integer(substr(x, 4, 5)))
    hour * 60L + minute
  }
  
  if (length(day_col) > 0 && length(start_col) > 0) {
    timeslots[, day_index := unname(day_order[as.character(get(day_col[1]))])]
    timeslots[is.na(day_index), day_index := 99L]
    timeslots[, start_minutes := parse_time_minutes(get(start_col[1]))]
    setorder(timeslots, day_index, start_minutes, timeslot_id)
    timeslots[, c("day_index", "start_minutes") := NULL]
  } else {
    setorder(timeslots, timeslot_id)
  }
  
  timeslots[, slot_order := .I]
  
  enrol_all <- unique(schedule[, .(student_id, course_id)])
  course_counts <- enrol_all[, .(n_students = uniqueN(student_id)), by = course_id]
  
  keep_courses <- sample(
    course_counts$course_id,
    size = min(max_courses, nrow(course_counts))
  )
  
  if (!is.null(max_slots)) {
    timeslots <- timeslots[1:min(max_slots, nrow(timeslots))]
  }
  
  enrol <- enrol_all[course_id %in% keep_courses]
  courses_vec <- sort(unique(enrol$course_id))
  
  slot_orders <- timeslots$slot_order
  names(slot_orders) <- timeslots$timeslot_id
  
  if (length(slot_orders) < length(courses_vec)) {
    stop("Not enough timeslots.")
  }
  
  list(
    courses = courses,
    schedule = schedule,
    timeslots = timeslots,
    enrol = enrol,
    courses_vec = courses_vec,
    slot_orders = slot_orders
  )
}

# Calculate stress metrics
evaluate_components <- function(solution, enrol_data) {
  student_slots <- enrol_data[
    ,
    .(slot_order = as.numeric(solution[course_id])),
    by = .(student_id, course_id)
  ]
  
  summary <- student_slots[
    order(student_id, slot_order),
    {
      sorted_slots <- sort(as.numeric(slot_order))
      diffs <- diff(sorted_slots)
      
      back_to_back <- if (length(diffs) == 0) 0 else sum(diffs == 1)
      gap_2 <- if (length(diffs) == 0) 0 else sum(diffs == 2)
      gap_3 <- if (length(diffs) == 0) 0 else sum(diffs == 3)
      min_gap <- if (length(diffs) == 0) NA_real_ else as.numeric(min(diffs))
      span <- as.numeric(max(sorted_slots) - min(sorted_slots))
      
      .(
        back_to_back = as.numeric(back_to_back),
        gap_2 = as.numeric(gap_2),
        gap_3 = as.numeric(gap_3),
        min_gap = as.numeric(min_gap),
        span = as.numeric(span)
      )
    },
    by = student_id
  ]
  
  close_penalty <- 100 * sum(summary$back_to_back) +
    25 * sum(summary$gap_2) +
    5 * sum(summary$gap_3)
  
  data.table(
    close_penalty = as.numeric(close_penalty),
    total_back_to_back = as.numeric(sum(summary$back_to_back)),
    total_gap_2 = as.numeric(sum(summary$gap_2)),
    total_gap_3 = as.numeric(sum(summary$gap_3)),
    average_span = as.numeric(mean(summary$span)),
    average_min_gap = as.numeric(mean(summary$min_gap, na.rm = TRUE))
  )
}

# Singl objective stress score
evaluate_solution <- function(solution, enrol_data) {
  comp <- evaluate_components(solution, enrol_data)
  
  as.numeric(
    100 * comp$total_back_to_back +
      25 * comp$total_gap_2 +
      5 * comp$total_gap_3 -
      0.10 * comp$average_span
  )
}

# Multi objective evaluation
objective_vector <- function(solution, enrol_data) {
  comp <- evaluate_components(solution, enrol_data)
  c(
    close_penalty = comp$close_penalty,
    neg_min_gap = -comp$average_min_gap,
    neg_span = -comp$average_span
  )
}

# Create stress summary for each student
student_summary_from_solution <- function(solution, enrol_data) {
  course_slot <- data.table(
    course_id = names(solution),
    slot_order = as.numeric(solution)
  )
  
  student_slots <- merge(enrol_data, course_slot, by = "course_id", allow.cartesian = TRUE)
  
  student_slots[
    order(student_id, slot_order),
    {
      sorted_slots <- sort(as.numeric(slot_order))
      diffs <- diff(sorted_slots)
      
      .(
        n_exams = as.numeric(.N),
        E_s = as.numeric(min(sorted_slots)),
        L_s = as.numeric(max(sorted_slots)),
        span = as.numeric(max(sorted_slots) - min(sorted_slots)),
        min_gap = if (.N <= 1) NA_real_ else as.numeric(min(diffs)),
        back_to_back = if (.N <= 1) 0 else as.numeric(sum(diffs == 1)),
        gap_2 = if (.N <= 1) 0 else as.numeric(sum(diffs == 2)),
        gap_3 = if (.N <= 1) 0 else as.numeric(sum(diffs == 3))
      )
    },
    by = student_id
  ]
}

# Convert solution vector to timetable
solution_to_timetable <- function(solution, timeslots) {
  timetable <- data.table(
    course_id = names(solution),
    slot_order = as.integer(solution)
  )
  
  timetable <- merge(
    timetable,
    timeslots,
    by = "slot_order",
    all.x = TRUE
  )
  
  setorder(timetable, slot_order, course_id)
  timetable
}

# Load saved timetable solution
solution_from_timetable <- function(path, courses_vec) {
  if (!file.exists(path)) return(NULL)
  
  dt <- fread(path)
  
  if (!all(c("course_id", "slot_order") %in% names(dt))) return(NULL)
  
  solution <- dt$slot_order
  names(solution) <- as.character(dt$course_id)
  solution <- solution[names(solution) %in% courses_vec]
  solution <- solution[courses_vec]
  
  if (any(is.na(solution))) return(NULL)
  
  solution
}

# Check feasibility
validate_solution <- function(solution, enrol_data) {
  if (anyDuplicated(names(solution)) > 0) {
    stop("Validation failed: duplicate course.")
  }
  
  if (anyDuplicated(as.numeric(solution)) > 0) {
    stop("Validation failed: duplicate slot.")
  }
  
  course_slot <- data.table(
    course_id = names(solution),
    slot_order = as.numeric(solution)
  )
  
  student_slots <- merge(enrol_data, course_slot, by = "course_id", allow.cartesian = TRUE)
  student_slot_check <- student_slots[, .N, by = .(student_id, slot_order)]
  
  if (nrow(student_slot_check[N > 1]) > 0) {
    stop("Validation failed: student conflict.")
  }
  
  TRUE
}

# Generate random feasible solutions
random_solution <- function(courses_vec, slot_orders) {
  solution <- sample(slot_orders, length(courses_vec), replace = FALSE)
  names(solution) <- courses_vec
  solution
}

# Create neighoruring timetable
make_neighbour <- function(solution, slot_orders) {
  new_solution <- solution
  move_type <- sample(c("swap", "move"), 1, prob = c(0.7, 0.3))
  
  if (move_type == "swap") {
    selected_courses <- sample(names(new_solution), 2)
    temp <- new_solution[selected_courses[1]]
    new_solution[selected_courses[1]] <- new_solution[selected_courses[2]]
    new_solution[selected_courses[2]] <- temp
  }
  
  if (move_type == "move") {
    available_slots <- slot_orders[!(slot_orders %in% new_solution)]
    
    if (length(available_slots) > 0) {
      selected_course <- sample(names(new_solution), 1)
      new_solution[selected_course] <- sample(available_slots, 1)
    }
  }
  
  new_solution
}

# Create intial GA population
initialize_population <- function(pop_size, courses_vec, slot_orders) {
  lapply(seq_len(pop_size), function(i) random_solution(courses_vec, slot_orders))
}

# Score all population members
evaluate_population <- function(population, enrol_data) {
  sapply(population, evaluate_solution, enrol_data = enrol_data)
}

# Select parent by tournament
select_parent <- function(population, scores, tournament_size = 3) {
  candidates <- sample(seq_along(population), tournament_size)
  population[[candidates[which.min(scores[candidates])]]]
}

# Repair duplicate timeslot assignments
repair_chromosome <- function(chromosome, slot_orders) {
  duplicates <- duplicated(chromosome)
  
  if (any(duplicates)) {
    used <- unique(chromosome[!duplicates])
    available <- slot_orders[!(slot_orders %in% used)]
    chromosome[duplicates] <- sample(available, sum(duplicates), replace = FALSE)
  }
  
  chromosome
}

# Combine two parent timetables
crossover <- function(parent1, parent2, slot_orders) {
  mask <- sample(c(TRUE, FALSE), length(parent1), replace = TRUE)
  
  child1 <- parent1
  child2 <- parent2
  
  child1[mask] <- parent2[mask]
  child2[mask] <- parent1[mask]
  
  list(
    repair_chromosome(child1, slot_orders),
    repair_chromosome(child2, slot_orders)
  )
}

# Randomly mutate a timetable
mutate <- function(chromosome, slot_orders, mutation_rate = 0.20) {
  if (runif(1) >= mutation_rate) return(chromosome)
  
  make_neighbour(chromosome, slot_orders)
}

# Weighted score for GP candidates
weighted_score <- function(solution, enrol_data, w_close, w_gap, w_span) {
  comp <- evaluate_components(solution, enrol_data)
  
  as.numeric(
    w_close * comp$close_penalty -
      w_gap * 100 * comp$average_min_gap -
      w_span * 10 * comp$average_span
  )
}

# Weighted simulated annealing search
weighted_sa <- function(
    courses_vec,
    slot_orders,
    enrol_data,
    w_close,
    w_gap,
    w_span,
    n_iter = 3000,
    initial_temp = 1000,
    cooling_rate = 0.9995,
    min_temp = 0.001
) {
  current_solution <- random_solution(courses_vec, slot_orders)
  current_score <- weighted_score(current_solution, enrol_data, w_close, w_gap, w_span)
  
  best_solution <- current_solution
  best_score <- current_score
  temp <- initial_temp
  
  for (iter in seq_len(n_iter)) {
    candidate_solution <- make_neighbour(current_solution, slot_orders)
    candidate_score <- weighted_score(candidate_solution, enrol_data, w_close, w_gap, w_span)
    delta <- candidate_score - current_score
    
    if (delta <= 0 || runif(1) < exp(-delta / temp)) {
      current_solution <- candidate_solution
      current_score <- candidate_score
    }
    
    if (current_score < best_score) {
      best_solution <- current_solution
      best_score <- current_score
    }
    
    temp <- max(temp * cooling_rate, min_temp)
  }
  
  best_solution
}

# Summarize method output file
summary_row_from_file <- function(method_name, path) {
  if (!file.exists(path)) return(NULL)
  
  summary <- fread(path)
  
  gap_2 <- if ("gap_2" %in% names(summary)) sum(summary$gap_2) else NA_real_
  gap_3 <- if ("gap_3" %in% names(summary)) sum(summary$gap_3) else NA_real_
  
  close_penalty <- 100 * sum(summary$back_to_back)
  
  if (!is.na(gap_2)) close_penalty <- close_penalty + 25 * gap_2
  if (!is.na(gap_3)) close_penalty <- close_penalty + 5 * gap_3
  
  data.table(
    method = method_name,
    total_back_to_back = as.numeric(sum(summary$back_to_back)),
    total_gap_2 = as.numeric(gap_2),
    total_gap_3 = as.numeric(gap_3),
    close_penalty = as.numeric(close_penalty),
    average_span = as.numeric(mean(summary$span)),
    average_min_gap = as.numeric(mean(summary$min_gap, na.rm = TRUE))
  )
}

# Save comparison table
save_method_comparison <- function(rows, filename) {
  comparison <- rbindlist(rows, use.names = TRUE, fill = TRUE)
  fwrite(comparison, file.path(output_dir, filename))
  comparison
}

# Check Pareto dominance
dominates_vec <- function(a, b) {
  all(a <= b) && any(a < b)
}

# Build Pareto fronts
fast_non_dominated_sort <- function(objectives) {
  n <- nrow(objectives)
  S <- vector("list", n)
  n_dom <- integer(n)
  rank <- integer(n)
  fronts <- list()
  first_front <- integer()
  
  for (p in seq_len(n)) {
    S[[p]] <- integer()
    n_dom[p] <- 0
    
    for (q in seq_len(n)) {
      if (p == q) next
      
      if (dominates_vec(objectives[p, ], objectives[q, ])) {
        S[[p]] <- c(S[[p]], q)
      } else if (dominates_vec(objectives[q, ], objectives[p, ])) {
        n_dom[p] <- n_dom[p] + 1
      }
    }
    
    if (n_dom[p] == 0) {
      rank[p] <- 1
      first_front <- c(first_front, p)
    }
  }
  
  fronts[[1]] <- first_front
  i <- 1
  
  while (length(fronts[[i]]) > 0) {
    next_front <- integer()
    
    for (p in fronts[[i]]) {
      for (q in S[[p]]) {
        n_dom[q] <- n_dom[q] - 1
        
        if (n_dom[q] == 0) {
          rank[q] <- i + 1
          next_front <- c(next_front, q)
        }
      }
    }
    
    i <- i + 1
    fronts[[i]] <- next_front
  }
  
  if (length(fronts[[length(fronts)]]) == 0) {
    fronts <- fronts[-length(fronts)]
  }
  
  list(fronts = fronts, rank = rank)
}

# Compute NSGA-II crowding distance
crowding_distance <- function(objectives, front) {
  distance <- rep(0, length(front))
  
  if (length(front) <= 2) {
    distance[] <- Inf
    return(distance)
  }
  
  front_obj <- objectives[front, , drop = FALSE]
  
  for (j in seq_len(ncol(front_obj))) {
    order_j <- order(front_obj[, j])
    
    distance[order_j[1]] <- Inf
    distance[order_j[length(order_j)]] <- Inf
    
    min_j <- min(front_obj[, j])
    max_j <- max(front_obj[, j])
    
    if (max_j == min_j) next
    
    for (k in 2:(length(order_j) - 1)) {
      distance[order_j[k]] <- distance[order_j[k]] +
        (front_obj[order_j[k + 1], j] - front_obj[order_j[k - 1], j]) /
        (max_j - min_j)
    }
  }
  
  distance
}

# Assign Pareto rank and distance
assign_rank_distance <- function(objectives) {
  sort_result <- fast_non_dominated_sort(objectives)
  rank <- sort_result$rank
  distance <- rep(0, nrow(objectives))
  
  for (front in sort_result$fronts) {
    distance[front] <- crowding_distance(objectives, front)
  }
  
  list(rank = rank, distance = distance, fronts = sort_result$fronts)
}