write_results <- function(json) {
    path <- tempfile(fileext = ".json")
    writeLines(json, path)
    path
}

test_that("placeholders are replaced by values", {
    res <- write_results('{"a": 0.94, "b": {"c": "x"}}')
    out <- render_report("r={{result:a}}, s={{result:b.c}}", res)
    expect_equal(out, "r=0.94, s=x")
})

test_that("text without placeholders is unchanged", {
    res <- write_results('{"a": 1}')
    expect_equal(render_report("plain {text}", res), "plain {text}")
})

test_that("a repeated placeholder is replaced everywhere", {
    res <- write_results('{"a": 2}')
    expect_equal(render_report("{{result:a}}/{{result:a}}", res), "2/2")
})

test_that("a missing key is an error that names the key", {
    res <- write_results('{"a": 1}')
    expect_error(render_report("{{result:zzz}}", res), "zzz")
})

test_that("a non-scalar value is an error", {
    res <- write_results('{"a": [1, 2]}')
    expect_error(render_report("{{result:a}}", res), "a")
})
