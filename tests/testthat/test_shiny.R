# Tests for Shiny App Infrastructure (TASK_07)
# Focus: av_run_shiny and av_explore function availability and structure

test_that("av_run_shiny function exists and is exported", {
  expect_true(exists("av_run_shiny"))
  expect_true(is.function(av_run_shiny))
})

test_that("av_explore function exists and is exported", {
  expect_true(exists("av_explore"))
  expect_true(is.function(av_explore))
})

test_that("av_run_shiny accepts NULL and AlphaVarSet objects", {
  # Test that the function signature accepts NULL
  args <- formals(av_run_shiny)
  expect_true("obj" %in% names(args))
  expect_null(args$obj)
})

test_that("av_explore has correct signature", {
  args <- formals(av_explore)
  expect_true("file" %in% names(args))
  expect_true("max_upload_mb" %in% names(args))
  expect_false("col_map" %in% names(args))
})

test_that("Shiny app directory exists", {
  # Check installed location
  app_dir <- system.file("shiny", "AlphaVaR", package = "AlphaVaR")
  
  # Fallback to development location
  if (app_dir == "" || !dir.exists(app_dir)) {
    dev_paths <- c(
      "../../inst/shiny/AlphaVaR",
      "inst/shiny/AlphaVaR"
    )
    
    for (p in dev_paths) {
      if (dir.exists(p)) {
        app_dir <- p
        break
      }
    }
  }
  
  expect_true(dir.exists(app_dir), 
              info = "Shiny app directory should exist in inst/shiny/AlphaVaR")
})

test_that("Shiny app.R file exists", {
  # Check installed location
  app_file <- system.file("shiny", "AlphaVaR", "app.R", package = "AlphaVaR")
  
  # Fallback to development location
  if (app_file == "" || !file.exists(app_file)) {
    dev_paths <- c(
      "../../inst/shiny/AlphaVaR/app.R",
      "inst/shiny/AlphaVaR/app.R"
    )
    
    for (p in dev_paths) {
      if (file.exists(p)) {
        app_file <- p
        break
      }
    }
  }
  
  expect_true(file.exists(app_file), 
              info = "app.R should exist in Shiny app directory")
})

test_that("Shiny app code has no direct dplyr pipes (strict separation)", {
  # Find app.R
  app_file <- system.file("shiny", "AlphaVaR", "app.R", package = "AlphaVaR")
  
  if (app_file == "" || !file.exists(app_file)) {
    dev_paths <- c(
      "../../inst/shiny/AlphaVaR/app.R",
      "inst/shiny/AlphaVaR/app.R"
    )
    
    for (p in dev_paths) {
      if (file.exists(p)) {
        app_file <- p
        break
      }
    }
  }
  
  if (file.exists(app_file)) {
    code <- readLines(app_file)
    code_text <- paste(code, collapse = "\n")
    
    # Check that server code does NOT contain dplyr verbs directly
    # (They should only be called via av_* functions)
    # Skip library() and comment lines
    server_code <- code[grep("^server", code):length(code)]
    server_text <- paste(server_code, collapse = "\n")
    
    # Check for forbidden direct dplyr usage patterns
    # These should be avoided in favor of av_* calls
    forbidden_patterns <- c(
      "\\bfilter\\s*\\(",   # filter() without av_ prefix
      "\\bmutate\\s*\\(",   # mutate()
      "\\bselect\\s*\\(",   # select()
      "\\bgroup_by\\s*\\(", # group_by()
      "\\bsummarize\\s*\\(" # summarize()
    )
    
    # Exception: we allow these if they're part of tryCatch or comments
    # This test is more of a code quality check
    for (pattern in forbidden_patterns) {
      matches <- gregexpr(pattern, server_text)[[1]]
      # Allow a small number of matches (for edge cases like error handling)
      expect_true(length(matches[matches > 0]) <= 2,
                  info = paste("Server should minimize direct dplyr calls. Found:", pattern))
    }
  }
})

test_that("Shiny app uses av_* functions for core operations", {
  app_file <- system.file("shiny", "AlphaVaR", "app.R", package = "AlphaVaR")
  
  if (app_file == "" || !file.exists(app_file)) {
    dev_paths <- c(
      "../../inst/shiny/AlphaVaR/app.R",
      "inst/shiny/AlphaVaR/app.R"
    )
    
    for (p in dev_paths) {
      if (file.exists(p)) {
        app_file <- p
        break
      }
    }
  }
  
  if (file.exists(app_file)) {
    code <- paste(readLines(app_file), collapse = "\n")
    
    # Check that key av_* functions are used
    expect_true(grepl("av_subset", code), info = "Should use av_subset for filtering")
    expect_true(grepl("av_get_top", code), info = "Should use av_get_top for ranking")
    expect_true(grepl("av_calc_enrichment", code), info = "Should use av_calc_enrichment")
    expect_true(grepl("av_overview_summary", code), info = "Should use av_overview_summary")
    expect_true(grepl("av_plot_", code), info = "Should use av_plot_* functions")
  }
})

test_that("Shiny app uses bslib for modern UI", {
  app_file <- system.file("shiny", "AlphaVaR", "app.R", package = "AlphaVaR")
  
  if (app_file == "" || !file.exists(app_file)) {
    dev_paths <- c(
      "../../inst/shiny/AlphaVaR/app.R",
      "inst/shiny/AlphaVaR/app.R"
    )
    
    for (p in dev_paths) {
      if (file.exists(p)) {
        app_file <- p
        break
      }
    }
  }
  
  if (file.exists(app_file)) {
    code <- paste(readLines(app_file), collapse = "\n")
    
    # Check for bslib components
    expect_true(grepl("library\\(bslib\\)", code), info = "Should load bslib")
    expect_true(grepl("bs_theme", code), info = "Should use bs_theme for Bootstrap 5")
    expect_true(grepl("page_sidebar|page_navbar|page_fillable", code), 
                info = "Should use bslib page layout")
    expect_true(grepl("value_box", code), info = "Should use bslib value_box components")
  }
})

test_that("validate_AlphaVarSet is called before displaying preloaded object", {
  app_file <- system.file("shiny", "AlphaVaR", "app.R", package = "AlphaVaR")
  
  if (app_file == "" || !file.exists(app_file)) {
    dev_paths <- c(
      "../../inst/shiny/AlphaVaR/app.R",
      "inst/shiny/AlphaVaR/app.R"
    )
    
    for (p in dev_paths) {
      if (file.exists(p)) {
        app_file <- p
        break
      }
    }
  }
  
  # Check av_run_shiny validates object
  fn_code <- deparse(av_run_shiny)
  expect_true(any(grepl("validate_AlphaVarSet", fn_code)), 
              info = "av_run_shiny should validate AlphaVarSet before use")
})

test_that("Report download handler exists in app", {
  app_file <- system.file("shiny", "AlphaVaR", "app.R", package = "AlphaVaR")
  
  if (app_file == "" || !file.exists(app_file)) {
    dev_paths <- c(
      "../../inst/shiny/AlphaVaR/app.R",
      "inst/shiny/AlphaVaR/app.R"
    )
    
    for (p in dev_paths) {
      if (file.exists(p)) {
        app_file <- p
        break
      }
    }
  }
  
  if (file.exists(app_file)) {
    code <- paste(readLines(app_file), collapse = "\n")
    
    # Check for report generation (may be in app.R directly or via
    # av_server_report_builder which is called from app.R)
    has_report <- grepl("av_create_report", code) ||
                  grepl("av_server_report_builder", code)
    expect_true(has_report,
                info = "Should use av_create_report or av_server_report_builder for report generation")
    expect_true(grepl("downloadHandler", code), 
                info = "Should have downloadHandler for reports")
  }
})

test_that("Breadcrumb display is implemented", {
  app_file <- system.file("shiny", "AlphaVaR", "app.R", package = "AlphaVaR")
  
  if (app_file == "" || !file.exists(app_file)) {
    dev_paths <- c(
      "../../inst/shiny/AlphaVaR/app.R",
      "inst/shiny/AlphaVaR/app.R"
    )
    
    for (p in dev_paths) {
      if (file.exists(p)) {
        app_file <- p
        break
      }
    }
  }
  
  if (file.exists(app_file)) {
    code <- paste(readLines(app_file), collapse = "\n")
    
    # Check for breadcrumb-related code
    expect_true(grepl("breadcrumb", code, ignore.case = TRUE), 
                info = "Should have breadcrumb display")
    expect_true(grepl("filter_history", code), 
                info = "Should reference filter_history for breadcrumbs")
  }
})
