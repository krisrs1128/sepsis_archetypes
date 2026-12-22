library(glue)
library(stringr)
library(jsonlite, include.only = c("read_json", "write_json"))

#' Substitute `{{result:<key>}}` placeholders with saved results.
#'
#' The report text is a character(1); results_json is the path to a JSON file of results.
#'
#' (character(1), character(1)) -> character(1)
render_report <- function(template, results_json) {
    results <- read_json(results_json, simplifyVector = TRUE)
    pattern <- "\\{\\{result:([^}]+)\\}\\}"
    hits <- str_extract_all(template, pattern)[[1]]
    for (hit in unique(hits)) {
        key <- str_replace(hit, pattern, "\\1")
        value <- lookup_result(results, key)
        template <- str_replace_all(template, fixed(hit), format_result(value))
    }
    template
}

#' Dotted keys walk nested JSON objects.
#'
#' (list, string) -> value
lookup_result <- function(results, key) {
    value <- results
    for (part in str_split(key, fixed("."))[[1]]) {
        if (!is.list(value) || !part %in% names(value)) {
            stop(glue("missing result key: {key}"), call. = FALSE)
        }
        value <- value[[part]]
    }
    if (length(value) != 1) {
        stop(glue("result key is not a single value: {key}"), call. = FALSE)
    }
    value
}

#' Format a value: numbers to 3 significant digits, anything else as text.
#'
#' (value) -> character
format_result <- function(value) {
    if (is.numeric(value)) format(signif(value, 3)) else as.character(value)
}
