#!/usr/bin/env Rscript
# =============================================================================
# parse_config.R — Parse bash config.sh files into R named lists
# Usage: source("lib/parse_config.R"); cfg <- parse_config("pipelines/bulk_rnaseq/config.sh")
# =============================================================================

parse_config <- function(config_path) {
  if (!file.exists(config_path)) {
    stop(paste("Config file not found:", config_path))
  }

  lines <- readLines(config_path, warn = FALSE)
  cfg <- list()

  for (line in lines) {
    # Skip comments and empty lines
    trimmed <- trimws(line)
    if (nchar(trimmed) == 0 || grepl("^#", trimmed)) next
    # Skip source/export/function lines
    if (grepl("^(source|export|\\.|function|if|fi|for|done|case|esac)", trimmed)) next

    # Match KEY=VALUE or KEY="VALUE" or KEY='VALUE'
    m <- regmatches(trimmed, regexec("^([A-Za-z_][A-Za-z0-9_]*)=(.*)", trimmed))[[1]]
    if (length(m) < 3) next

    key <- m[2]
    value <- m[3]

    # Strip surrounding quotes
    value <- gsub("^['\"]|['\"]$", "", value)

    # Strip inline comments (outside quotes)
    value <- sub("\\s+#.*$", "", value)

    # Substitute ${VAR} references with already-parsed values
    while (grepl("\\$\\{[A-Za-z_][A-Za-z0-9_]*\\}", value)) {
      ref_match <- regmatches(value, regexec("\\$\\{([A-Za-z_][A-Za-z0-9_]*)\\}", value))[[1]]
      if (length(ref_match) < 2) break
      ref_key <- ref_match[2]
      ref_val <- if (!is.null(cfg[[ref_key]])) as.character(cfg[[ref_key]]) else ""
      value <- sub(paste0("\\$\\{", ref_key, "\\}"), ref_val, value, fixed = FALSE)
    }

    # Also handle $VAR references (without braces)
    while (grepl("\\$[A-Za-z_][A-Za-z0-9_]*", value)) {
      ref_match <- regmatches(value, regexec("\\$([A-Za-z_][A-Za-z0-9_]*)", value))[[1]]
      if (length(ref_match) < 2) break
      ref_key <- ref_match[2]
      ref_val <- if (!is.null(cfg[[ref_key]])) as.character(cfg[[ref_key]]) else ""
      value <- sub(paste0("\\$", ref_key), ref_val, value, fixed = FALSE)
    }

    # Auto-coerce types
    if (grepl("^-?[0-9]+$", value)) {
      cfg[[key]] <- as.integer(value)
    } else if (grepl("^-?[0-9]*\\.[0-9]+$", value)) {
      cfg[[key]] <- as.numeric(value)
    } else if (tolower(value) %in% c("true", "false")) {
      cfg[[key]] <- as.logical(toupper(value))
    } else {
      cfg[[key]] <- value
    }
  }

  return(cfg)
}
