################################################################################
# 05_07_conformal_parallel_baseline.R
#
# Parallel pointwise conformal inference for conventional SCM.
# Baseline analysis (1977–2014).
#
# Reuses the original inference procedure defined in
# 05_04_conformal_main_baseline_lrz.R.
################################################################################

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]

main_file <- "Workflow/05_conformal_inference/05_04_conformal_main_baseline_lrz.R"

lines <- readLines(main_file)

start_inference <- which(
  trimws(lines) == "# 4. Pointwise conformal inference"
)

start_summary <- which(
  trimws(lines) == "# 5. Confidence sets and result summary"
)

stopifnot(
  length(start_inference) == 1L,
  length(start_summary) == 1L
)

# Load original settings, models and checkpoint.
# The original checkpoint validation remains active.

eval(parse(text = lines[seq_len(start_inference - 1L)]))

if (!file.exists(checkpoint_path)) {
    if (mode != "prepare") stop("Run prepare first.")
    save_checkpoint(conformal_results)
}

base_checkpoint_hash <- unname(tools::md5sum(checkpoint_path))

parallel_dir <- file.path(output_dir, "parallel_resume")
dir.create(parallel_dir, recursive = TRUE, showWarnings = FALSE)

manifest_path <- file.path(parallel_dir, "manifest.rds")

atomic_save <- function(x, filename) {
  tmp <- paste0(filename, ".", Sys.getpid(), ".tmp")
  saveRDS(x, tmp)

  if (!file.rename(tmp, filename)) {
    stop("Could not save: ", filename)
  }
}

expected_years <- function(method, state) {
  result <- results[[method]][[state]]

  years <- setdiff(result$plot_years, result$pre_years)

  if (!is.null(selected_event_times)) {
    years <- years[
      (years - result$treatment_year) %in% selected_event_times
    ]
  }

  as.character(years)
}

################################################################################
# Prepare list of unfinished tasks
################################################################################

if (mode == "prepare") {

  tasks <- data.frame(
    method = rep(methods, each = length(selected_states)),
    state = rep(selected_states, times = length(methods)),
    stringsAsFactors = FALSE
  )

  unfinished <- vapply(seq_len(nrow(tasks)), function(i) {

    M <- tasks$method[i]
    st <- tasks$state[i]

    missing <- setdiff(
      expected_years(M, st),
      names(conformal_results[[M]][[st]])
    )

    length(missing) > 0L

  }, logical(1))

  tasks <- tasks[unfinished, , drop = FALSE]
  rownames(tasks) <- NULL

  manifest <- list(
    settings = run_settings,
    base_hash = base_checkpoint_hash,
    tasks = tasks
  )

  if (file.exists(manifest_path)) {
    stopifnot(identical(readRDS(manifest_path), manifest))
  } else {
    atomic_save(manifest, manifest_path)
  }

  print(tasks)

  cat("\nNUMBER OF ARRAY TASKS:", nrow(tasks), "\n")
  quit(save = "no")
}

################################################################################
# Validate task manifest
################################################################################

manifest <- readRDS(manifest_path)

stopifnot(
  identical(manifest$settings, run_settings),
  identical(manifest$base_hash, base_checkpoint_hash)
)

tasks <- manifest$tasks

task_file <- function(i) {
  file.path(parallel_dir, sprintf("task_%03d.rds", i))
}

read_task <- function(i) {

  saved <- readRDS(task_file(i))

  stopifnot(
    identical(saved$settings, run_settings),
    identical(saved$base_hash, base_checkpoint_hash),
    identical(saved$task, tasks[i, , drop = FALSE])
  )

  saved$results
}

################################################################################
# Run one method-state task
################################################################################

if (mode == "worker") {

  task_id <- as.integer(args[2])

  stopifnot(
    length(task_id) == 1L,
    !is.na(task_id),
    task_id >= 1L,
    task_id <= nrow(tasks)
  )

  task <- tasks[task_id, , drop = FALSE]

  task_method <- task$method
  task_state <- task$state

  cat("\nTASK:", task_id, task_method, task_state, "\n")

  # Resume a previously interrupted parallel task, if available.

  if (file.exists(task_file(task_id))) {

    saved <- read_task(task_id)

    original <- conformal_results[[task_method]][[task_state]]

    for (yr in names(original)) {
      stopifnot(identical(original[[yr]], saved[[yr]]))
    }

    conformal_results[[task_method]][[task_state]] <- saved
  }

  # Restrict original inference loop to this task.

  methods <- task_method
  selected_states <- task_state

  # Save each newly calculated year to an independent checkpoint.

  save_checkpoint <- function(x) {

    atomic_save(
      list(
        settings = run_settings,
        base_hash = base_checkpoint_hash,
        task = task,
        results = x[[task_method]][[task_state]]
      ),
      task_file(task_id)
    )
  }

  # Execute original conformal inference loop unchanged.

  eval(parse(text = lines[start_inference:(start_summary - 1L)]))

  stopifnot(
    setequal(
      expected_years(task_method, task_state),
      names(conformal_results[[task_method]][[task_state]])
    )
  )

  cat("\nTASK COMPLETED:", task_id, "\n")
  quit(save = "no")
}

################################################################################
# Merge all completed tasks
################################################################################

if (mode == "merge") {

  incomplete_tasks <- integer(0)

  for (i in seq_len(nrow(tasks))) {

    if (!file.exists(task_file(i))) {
      incomplete_tasks <- c(incomplete_tasks, i)
      next
    }

    M <- tasks$method[i]
    st <- tasks$state[i]

    saved <- read_task(i)

    if (!setequal(expected_years(M, st), names(saved))) {
      incomplete_tasks <- c(incomplete_tasks, i)
      next
    }

    original <- conformal_results[[M]][[st]]

    for (yr in names(original)) {
      stopifnot(identical(original[[yr]], saved[[yr]]))
    }

    conformal_results[[M]][[st]] <- saved
  }

  if (length(incomplete_tasks)) {

    cat(
      "\nINCOMPLETE TASKS:",
      paste(incomplete_tasks, collapse = ","),
      "\n"
    )

    stop("Not all tasks have finished.")
  }

  for (M in methods) {
    for (st in selected_states) {

      stopifnot(
        setequal(
          expected_years(M, st),
          names(conformal_results[[M]][[st]])
        )
      )
    }
  }

  output_dir <- file.path(parallel_dir, "final")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Execute original summary and export code.

  eval(parse(text = lines[start_summary:length(lines)]))

  cat("\nFINAL RESULTS SAVED TO:", output_dir, "\n")
  quit(save = "no")
}

stop("Unknown mode. Use prepare, worker or merge.")
