# Load shared setup and instance
source("code/setup.R")

inst <- get_project_instance()

timeslots <- inst$timeslots
enrol <- inst$enrol
courses_vec <- inst$courses_vec
slots_vec <- as.character(timeslots$timeslot_id)

# Create binary decision variables
x_df <- CJ(course_id = courses_vec, timeslot_id = slots_vec)
x_df[, var_id := .I]

n_vars <- nrow(x_df)
obj <- rep(0, n_vars)

# Store constraint matrix entries
I <- integer()
J <- integer()
V <- numeric()
dir_vec <- character()
rhs_vec <- numeric()
row_id <- 0L

# Add one linear constraint
add_constraint <- function(vars, coefs = NULL, sense, rhs) {
  if (length(vars) == 0) return(invisible(NULL))
  if (is.null(coefs)) coefs <- rep(1, length(vars))
  
  row_id <<- row_id + 1L
  I <<- c(I, rep(row_id, length(vars)))
  J <<- c(J, vars)
  V <<- c(V, coefs)
  dir_vec <<- c(dir_vec, sense)
  rhs_vec <<- c(rhs_vec, rhs)
  
  invisible(NULL)
}

# Assign each course once
for (course in courses_vec) {
  ids <- x_df[course_id == course, var_id]
  add_constraint(ids, sense = "==", rhs = 1)
}

# Allow at most one course per slot
for (slot in slots_vec) {
  ids <- x_df[timeslot_id == slot, var_id]
  add_constraint(ids, sense = "<=", rhs = 1)
}

# Build sparse constraint matrix
mat <- simple_triplet_matrix(
  i = I,
  j = J,
  v = V,
  nrow = row_id,
  ncol = n_vars
)

# Solve binary MIP model
result <- Rglpk_solve_LP(
  obj = obj,
  mat = mat,
  dir = dir_vec,
  rhs = rhs_vec,
  types = rep("B", n_vars),
  max = FALSE,
  control = list(
    verbose = FALSE,
    presolve = TRUE,
    tm_limit = 300000
  )
)

if (result$status != 0) {
  stop(paste("Rglpk failed. Solver status:", result$status))
}

x_df[, value := result$solution[var_id]]

# Extract selected assignments
selected <- x_df[value > 0.5]

if (nrow(selected) == 0) {
  stop("No exam-timeslot assignments found.")
}

selected <- merge(selected, timeslots, by = "timeslot_id", all.x = TRUE)
setorder(selected, slot_order, course_id)

# Convert MIP output to solution vector
solution <- selected$slot_order
names(solution) <- selected$course_id
solution <- solution[courses_vec]

# Check feasibility and summarize stress
validate_solution(solution, enrol)

student_summary <- student_summary_from_solution(solution, enrol)

# Save MIP outputs
fwrite(selected, file.path(output_dir, "mip_exam_timetable.csv"))
fwrite(student_summary, file.path(output_dir, "mip_student_stress_summary.csv"))

# Print MIP summary
cat("MIP complete.\n")
cat("Exams:", length(courses_vec), "\n")
cat("Timeslots:", length(slots_vec), "\n")
cat("Back-to-back cases:", sum(student_summary$back_to_back), "\n")
cat("Average span:", mean(student_summary$span), "\n")
cat("Average minimum gap:", mean(student_summary$min_gap, na.rm = TRUE), "\n")