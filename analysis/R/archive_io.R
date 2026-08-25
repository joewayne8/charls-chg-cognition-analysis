# Safe archive and Stata I/O helpers for the CHARLS preflight.
#
# Design constraints:
#   * only the requested DTA member is materialised;
#   * extraction occurs below a fresh temporary directory;
#   * temporary files are removed on success and error;
#   * metadata functions never return participant records;
#   * column reads require an explicit column list.

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0L) y else x
}

.charls_require_namespace <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop(
      sprintf("Package '%s' is required but is not installed.", package),
      call. = FALSE
    )
  }
}

.charls_scalar_path <- function(path, must_exist = TRUE) {
  if (length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop("'path' must be one non-empty path.", call. = FALSE)
  }
  path <- path.expand(path)
  if (must_exist && !file.exists(path)) {
    stop(sprintf("Archive does not exist: %s", path), call. = FALSE)
  }
  normalizePath(path, winslash = "/", mustWork = must_exist)
}

charls_archive_kind <- function(archive) {
  archive <- .charls_scalar_path(archive)
  extension <- tolower(tools::file_ext(archive))
  if (!extension %in% c("zip", "rar")) {
    stop("Only ZIP and RAR archives are supported.", call. = FALSE)
  }
  extension
}

.charls_find_rar_tool <- function() {
  candidates <- c("bsdtar", "tar", "7zz", "7z", "unrar")
  locations <- Sys.which(candidates)
  available <- which(nzchar(locations))
  if (!length(available)) {
    stop(
      paste(
        "Reading a RAR archive requires bsdtar/tar, 7-Zip, or unrar",
        "on PATH. No supported command was found."
      ),
      call. = FALSE
    )
  }
  key <- names(locations)[available[[1L]]]
  family <- if (key %in% c("bsdtar", "tar")) {
    "tar"
  } else if (key %in% c("7zz", "7z")) {
    "7z"
  } else {
    "unrar"
  }
  list(command = unname(locations[[available[[1L]]]]), family = family)
}

.charls_run_lines <- function(command, args) {
  stderr_file <- tempfile("charls-stderr-")
  on.exit(unlink(stderr_file, force = TRUE), add = TRUE)
  output <- suppressWarnings(
    system2(command, args = args, stdout = TRUE, stderr = stderr_file)
  )
  status <- attr(output, "status") %||% 0L
  if (!identical(as.integer(status), 0L)) {
    detail <- if (file.exists(stderr_file)) {
      paste(readLines(stderr_file, warn = FALSE), collapse = " ")
    } else {
      ""
    }
    stop(
      sprintf("Archive command failed (status %s). %s", status, detail),
      call. = FALSE
    )
  }
  sub("\r$", "", output)
}

.charls_run_binary <- function(command, args, output_file) {
  stderr_file <- tempfile("charls-stderr-")
  on.exit(unlink(stderr_file, force = TRUE), add = TRUE)
  status <- suppressWarnings(
    system2(command, args = args, stdout = output_file, stderr = stderr_file)
  )
  status <- status %||% 0L
  if (!identical(as.integer(status), 0L) ||
      !file.exists(output_file) || file.info(output_file)$size <= 0) {
    detail <- if (file.exists(stderr_file)) {
      paste(readLines(stderr_file, warn = FALSE), collapse = " ")
    } else {
      ""
    }
    stop(
      sprintf("Archive extraction failed (status %s). %s", status, detail),
      call. = FALSE
    )
  }
  invisible(output_file)
}

#' List archive members without extracting them.
#'
#' @return A data.frame containing member names and, where the archive tool
#'   exposes them reliably, uncompressed byte counts.
charls_archive_list <- function(archive) {
  archive <- .charls_scalar_path(archive)
  kind <- charls_archive_kind(archive)

  if (identical(kind, "zip")) {
    listing <- utils::unzip(archive, list = TRUE)
    members <- data.frame(
      member = as.character(listing$Name),
      bytes = as.numeric(listing$Length),
      stringsAsFactors = FALSE
    )
  } else {
    tool <- .charls_find_rar_tool()
    if (identical(tool$family, "tar")) {
      lines <- .charls_run_lines(
        tool$command,
        c("-tf", shQuote(archive))
      )
      members <- data.frame(
        member = lines[nzchar(lines)],
        bytes = NA_real_,
        stringsAsFactors = FALSE
      )
    } else if (identical(tool$family, "unrar")) {
      lines <- .charls_run_lines(
        tool$command,
        c("lb", shQuote(archive))
      )
      members <- data.frame(
        member = lines[nzchar(lines)],
        bytes = NA_real_,
        stringsAsFactors = FALSE
      )
    } else {
      lines <- .charls_run_lines(
        tool$command,
        c("l", "-slt", "-ba", shQuote(archive))
      )
      paths <- sub("^Path = ", "", grep("^Path = ", lines, value = TRUE))
      archive_candidates <- c(archive, basename(archive))
      paths <- paths[!tolower(paths) %in% tolower(archive_candidates)]
      members <- data.frame(
        member = paths[nzchar(paths)],
        bytes = NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }

  members$member <- gsub("\\\\", "/", members$member)
  members$is_directory <- grepl("/$", members$member)
  members$extension <- tolower(tools::file_ext(members$member))
  members$archive <- archive
  members[, c("archive", "member", "extension", "bytes", "is_directory")]
}

.charls_resolve_member <- function(archive, member, extension = "dta") {
  if (length(member) != 1L || is.na(member) || !nzchar(member)) {
    stop("'member' must be one non-empty archive member name.", call. = FALSE)
  }
  member <- gsub("\\\\", "/", member)
  unsafe <- grepl("(^|/)\\.\\.(/|$)|^/|^[A-Za-z]:", member)
  if (unsafe) {
    stop("Unsafe archive member path was rejected.", call. = FALSE)
  }

  listing <- charls_archive_list(archive)
  files <- listing[!listing$is_directory, , drop = FALSE]
  exact <- which(tolower(files$member) == tolower(member))
  if (!length(exact)) {
    exact <- which(tolower(basename(files$member)) == tolower(basename(member)))
  }
  if (!length(exact)) {
    stop(sprintf("Archive member was not found: %s", member), call. = FALSE)
  }
  if (length(exact) > 1L) {
    stop(
      sprintf("Archive member name is ambiguous: %s", member),
      call. = FALSE
    )
  }
  resolved <- files$member[[exact]]
  if (!is.null(extension) &&
      !identical(tolower(tools::file_ext(resolved)), tolower(extension))) {
    stop(sprintf("Requested member is not a .%s file.", extension), call. = FALSE)
  }
  resolved
}

.charls_extract_member <- function(archive, member, destination) {
  archive <- .charls_scalar_path(archive)
  kind <- charls_archive_kind(archive)
  member <- .charls_resolve_member(archive, member, extension = "dta")
  destination <- normalizePath(destination, winslash = "/", mustWork = TRUE)
  output_file <- file.path(destination, basename(member))

  if (identical(kind, "zip")) {
    utils::unzip(
      archive,
      files = member,
      exdir = destination,
      junkpaths = TRUE,
      overwrite = TRUE
    )
    if (!file.exists(output_file) || file.info(output_file)$size <= 0) {
      stop("ZIP extraction did not produce the requested DTA.", call. = FALSE)
    }
  } else {
    tool <- .charls_find_rar_tool()
    args <- if (identical(tool$family, "tar")) {
      c("-xOf", shQuote(archive), shQuote(member))
    } else if (identical(tool$family, "7z")) {
      c("e", "-so", "-y", shQuote(archive), shQuote(member))
    } else {
      c("p", "-inul", "-y", shQuote(archive), shQuote(member))
    }
    .charls_run_binary(tool$command, args, output_file)
  }

  normalizePath(output_file, winslash = "/", mustWork = TRUE)
}

#' Apply a function to one temporarily extracted DTA member.
#'
#' The path supplied to FUN is valid only during the call. It must not be
#' retained. Cleanup is guaranteed by on.exit(), including when FUN errors.
charls_with_dta <- function(archive, member, FUN, ...) {
  if (!is.function(FUN)) {
    stop("'FUN' must be a function.", call. = FALSE)
  }
  scratch <- tempfile("charls-dta-")
  dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(scratch, recursive = TRUE, force = TRUE), add = TRUE)
  dta_path <- .charls_extract_member(archive, member, scratch)
  FUN(dta_path, ...)
}

.charls_dta_metadata_from_path <- function(dta_path) {
  .charls_require_namespace("haven")
  header <- suppressWarnings(
    haven::read_dta(dta_path, n_max = 0L, .name_repair = "minimal")
  )
  variables <- names(header)
  if (!length(variables)) {
    return(data.frame(
      variable = character(), variable_label = character(),
      r_type = character(), r_class = character(),
      stata_format = character(), stringsAsFactors = FALSE
    ))
  }
  data.frame(
    variable = variables,
    variable_label = vapply(
      header,
      function(x) as.character(attr(x, "label") %||% ""),
      character(1L)
    ),
    r_type = vapply(header, typeof, character(1L)),
    r_class = vapply(
      header,
      function(x) paste(class(x), collapse = ";"),
      character(1L)
    ),
    stata_format = vapply(
      header,
      function(x) as.character(attr(x, "format.stata") %||% ""),
      character(1L)
    ),
    stringsAsFactors = FALSE
  )
}

#' Read variable metadata only; no participant rows are returned.
charls_dta_metadata <- function(archive, member) {
  charls_with_dta(
    archive,
    member,
    function(path) {
      result <- .charls_dta_metadata_from_path(path)
      result$archive <- .charls_scalar_path(archive)
      result$member <- .charls_resolve_member(archive, member, extension = "dta")
      result[, c(
        "archive", "member", "variable", "variable_label",
        "r_type", "r_class", "stata_format"
      )]
    }
  )
}

#' Read only explicitly requested columns from an archived DTA.
#'
#' @param columns Character vector of required column names. Matching is
#'   case-insensitive, while returned names preserve the DTA spelling.
#' @param strict If TRUE, error when any requested column is absent.
#' @param n_max Maximum number of rows to read; Inf reads all rows.
charls_read_dta_columns <- function(
    archive, member, columns, strict = TRUE, n_max = Inf) {
  .charls_require_namespace("haven")
  .charls_require_namespace("tidyselect")
  columns <- unique(as.character(columns))
  columns <- columns[!is.na(columns) & nzchar(columns)]
  if (!length(columns)) {
    stop("At least one DTA column must be requested.", call. = FALSE)
  }
  if (length(n_max) != 1L || is.na(n_max) || n_max < 0) {
    stop("'n_max' must be a non-negative scalar or Inf.", call. = FALSE)
  }

  charls_with_dta(
    archive,
    member,
    function(path) {
      metadata <- .charls_dta_metadata_from_path(path)
      index <- match(tolower(columns), tolower(metadata$variable))
      missing <- columns[is.na(index)]
      if (strict && length(missing)) {
        stop(
          sprintf(
            "%s requested column(s) are absent from %s.",
            length(missing), basename(member)
          ),
          call. = FALSE
        )
      }
      selected <- metadata$variable[index[!is.na(index)]]
      if (!length(selected)) {
        stop("None of the requested columns is present.", call. = FALSE)
      }
      suppressWarnings(
        haven::read_dta(
          path,
          col_select = tidyselect::all_of(selected),
          n_max = n_max,
          .name_repair = "minimal"
        )
      )
    }
  )
}

# Small compatibility adapter used by the cohort builders. Participant records
# are returned only in memory and only for the explicitly requested columns.
read_archive_columns <- function(archive_path, member, columns) {
  charls_read_dta_columns(
    archive = archive_path,
    member = member,
    columns = columns,
    strict = TRUE,
    n_max = Inf
  )
}

#' Obtain DTA row and variable counts plus variable metadata.
#'
#' Row count is obtained by reading only the first column, never the full
#' record width.
charls_dta_profile <- function(archive, member) {
  .charls_require_namespace("haven")
  .charls_require_namespace("tidyselect")
  charls_with_dta(
    archive,
    member,
    function(path) {
      metadata <- .charls_dta_metadata_from_path(path)
      nobs <- if (nrow(metadata)) {
        first_column <- metadata$variable[[1L]]
        one_column <- suppressWarnings(
          haven::read_dta(
            path,
            col_select = tidyselect::all_of(first_column),
            .name_repair = "minimal"
          )
        )
        nrow(one_column)
      } else {
        NA_integer_
      }
      list(
        nobs = as.integer(nobs),
        nvars = as.integer(nrow(metadata)),
        metadata = metadata
      )
    }
  )
}

#' Normalise a fixed-width numeric identifier without exposing values.
#'
#' A one-character shortfall is padded on the left to recover a leading zero
#' lost by numeric import. Other malformed values error in strict mode and are
#' set to NA otherwise.
charls_normalize_fixed_id <- function(x, width, strict = TRUE, name = "ID") {
  if (length(width) != 1L || is.na(width) || width < 1L || width != as.integer(width)) {
    stop("'width' must be a positive integer.", call. = FALSE)
  }
  width <- as.integer(width)
  original_names <- names(x)

  if (is.numeric(x)) {
    non_integer <- !is.na(x) & (!is.finite(x) | x != trunc(x))
    values <- format(x, scientific = FALSE, trim = TRUE, digits = 22)
  } else {
    non_integer <- rep(FALSE, length(x))
    values <- as.character(x)
  }
  values <- trimws(values)
  values[is.na(x) | values %in% c("", ".", "NA", "NaN")] <- NA_character_
  digit_only <- is.na(values) | grepl("^[0-9]+$", values)
  lengths <- nchar(values, type = "chars", allowNA = TRUE)
  recoverable <- !is.na(values) & digit_only & lengths == width - 1L
  values[recoverable] <- paste0("0", values[recoverable])
  lengths <- nchar(values, type = "chars", allowNA = TRUE)
  invalid <- non_integer | (!is.na(values) & (!digit_only | lengths != width))

  if (strict && any(invalid)) {
    stop(
      sprintf(
        "%s contains %s malformed value(s); expected %s digits.",
        name, sum(invalid), width
      ),
      call. = FALSE
    )
  }
  values[invalid] <- NA_character_
  names(values) <- original_names
  values
}

#' Convert Wave 1 household IDs to the Wave 2-and-later 10-digit structure.
charls_2011_household_id_to_panel <- function(household_id, strict = TRUE) {
  household_id <- charls_normalize_fixed_id(
    household_id, 9L, strict = strict, name = "2011 householdID"
  )
  result <- ifelse(is.na(household_id), NA_character_, paste0(household_id, "0"))
  names(result) <- names(household_id)
  result
}

#' Apply the official CHARLS Wave 1 to Wave 2 ID conversion.
#'
#' CHARLS Wave 2 Release Note rule:
#'   adjusted householdID = Wave 1 householdID + "0"
#'   adjusted ID = adjusted householdID + last two characters of Wave 1 ID
#' Source: https://charls.pku.edu.cn/sj/fabushuoming2013.pdf
#'
#' @return A data.frame with panel-compatible ID and householdID. No values are
#'   logged or written by this function.
charls_convert_2011_ids <- function(id, household_id = NULL, strict = TRUE) {
  id11 <- charls_normalize_fixed_id(id, 11L, strict = strict, name = "2011 ID")
  household_from_id <- ifelse(
    is.na(id11), NA_character_, substr(id11, 1L, 9L)
  )

  if (is.null(household_id)) {
    household9 <- household_from_id
  } else {
    if (length(household_id) != length(id)) {
      stop("'household_id' and 'id' must have equal lengths.", call. = FALSE)
    }
    household9 <- charls_normalize_fixed_id(
      household_id, 9L, strict = strict, name = "2011 householdID"
    )
    mismatch <- !is.na(household9) & !is.na(household_from_id) &
      household9 != household_from_id
    if (strict && any(mismatch)) {
      stop(
        sprintf(
          "2011 ID and householdID disagree in %s row(s).",
          sum(mismatch)
        ),
        call. = FALSE
      )
    }
    household9[mismatch] <- NA_character_
  }

  household10 <- charls_2011_household_id_to_panel(household9, strict = strict)
  person2 <- ifelse(is.na(id11), NA_character_, substr(id11, 10L, 11L))
  id12 <- ifelse(
    is.na(household10) | is.na(person2),
    NA_character_,
    paste0(household10, person2)
  )
  id12 <- charls_normalize_fixed_id(id12, 12L, strict = strict, name = "converted ID")

  data.frame(
    ID = unname(id12),
    householdID = unname(household10),
    stringsAsFactors = FALSE
  )
}

#' Vector shortcut returning only the converted individual ID.
charls_2011_id_to_panel <- function(id, household_id = NULL, strict = TRUE) {
  charls_convert_2011_ids(id, household_id, strict = strict)$ID
}
