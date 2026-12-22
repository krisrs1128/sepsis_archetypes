# Writes data/results/summary.json and renders report/report.rendered.md (gitignored; real patient IDs).
# Run from the project root: Rscript report/build.R
suppressMessages(devtools::load_all("stepfactor", quiet = TRUE))
for (f in list.files("R", full.names = TRUE)) source(f)

summary_path <- "data/results/summary.json"
write_summary(build_summary("."), summary_path)

template <- paste(readLines("report/report.md"), collapse = "\n")
rendered <- render_report(template, summary_path)
left <- regmatches(rendered, gregexpr("\\{\\{result:[^}]*\\}\\}", rendered))[[1]]
if (length(left) > 0) stop("unresolved placeholders: ", paste(left, collapse = ", "))
writeLines(rendered, "report/report.rendered.md")
cat("wrote", summary_path, "and report/report.rendered.md\n")
