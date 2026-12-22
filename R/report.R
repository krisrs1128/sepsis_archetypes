#' Substitute `{{result:<key>}}` placeholders with saved results.
#'
#' @param template character(1). Report text.
#' @param results_json character(1). Path to a JSON file of results.
#' @return character(1). The text with every placeholder replaced.
render_report <- function(template, results_json) {
    results <- jsonlite::read_json(results_json, simplifyVector = TRUE)
    pattern <- "\\{\\{result:([^}]+)\\}\\}"
    hits <- regmatches(template, gregexpr(pattern, template))[[1]]
    for (hit in unique(hits)) {
        key <- sub(pattern, "\\1", hit)
        value <- lookup_result(results, key)
        template <- gsub(hit, format_result(value), template, fixed = TRUE)
    }
    template
}

# Dotted keys walk nested JSON objects.
lookup_result <- function(results, key) {
    value <- results
    for (part in strsplit(key, ".", fixed = TRUE)[[1]]) {
        if (!is.list(value) || !part %in% names(value)) {
            stop("missing result key: ", key, call. = FALSE)
        }
        value <- value[[part]]
    }
    if (length(value) != 1) {
        stop("result key is not a single value: ", key, call. = FALSE)
    }
    value
}

format_result <- function(value) {
    if (is.numeric(value)) format(signif(value, 3)) else as.character(value)
}
