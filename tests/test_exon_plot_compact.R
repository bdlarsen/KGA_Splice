#!/usr/bin/env Rscript
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
base <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg[1L]), mustWork = TRUE)))
worker <- parse(file.path(base, "scripts", "exon_counts_worker.R"))
definition <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
                         identical(x[[2L]], as.name("compact_junction_bars")), worker)
stopifnot(length(definition) == 1L)
eval(definition[[1L]])
tmp <- tempfile("compact_exon_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
path <- file.path(tmp, "plot.svg")
grDevices::svg(path, width = 8, height = 6)
graphics::plot.new()
graphics::plot.window(xlim = c(0, 100), ylim = c(0, 10))
graphics::rect(10, 1, 80, 3, col = "darkred")
graphics::rect(20, 5, 90, 8, col = "darkred")
graphics::rect(10, 9, 20, 10, col = "black")
grDevices::dev.off()
original <- xml2::read_xml(path)
bar_query <- paste0(".//*[local-name()='path' and (translate(@fill,' ','')='rgb(54.509804%,0%,0%)' or ",
                    "contains(concat(';',translate(@style,' ',''),';'),';fill:rgb(54.509804%,0%,0%);'))]")
before <- xml2::xml_find_all(original, bar_query)
stopifnot(length(before) == 2L)
coordinates <- xml2::xml_attr(before, "d")
compact_junction_bars(path, 2L)
output <- xml2::read_xml(path)
bars <- xml2::xml_find_all(output, bar_query)
stopifnot(identical(xml2::xml_attr(bars, "d"), coordinates),
          all(grepl("scale\\(1 0\\.20000000\\)", xml2::xml_attr(bars, "transform"))))
for (i in seq_along(bars)) {
    nums <- as.numeric(regmatches(coordinates[i], gregexpr("-?[0-9]+(?:\\.[0-9]+)?", coordinates[i], perl = TRUE))[[1L]])
    transform <- as.numeric(regmatches(xml2::xml_attr(bars[i], "transform"),
                                      gregexpr("-?[0-9]+(?:\\.[0-9]+)?", xml2::xml_attr(bars[i], "transform"), perl = TRUE))[[1L]])
    original_height <- abs(nums[2L] - nums[6L])
    stopifnot(abs(transform[2L] - (nums[2L] + nums[6L]) / 2) < 1e-7,
              abs(original_height * transform[4L] - original_height * 0.2) < 1e-7,
              abs(transform[6L] + transform[2L]) < 1e-7)
}
expect_error <- function(expr) {
    error <- tryCatch({ force(expr); NULL }, error = identity)
    if (is.null(error)) stop("Expected an error.")
}
expect_error(compact_junction_bars(path, 1L))
expect_error(compact_junction_bars(path, 2L))
compact_junction_bars(path, 0L)
attribute_path <- file.path(tmp, "attribute.svg")
writeLines(c('<svg xmlns="http://www.w3.org/2000/svg">',
    '<path fill="rgb(54.509804%, 0%, 0%)" d="M 10 30 L 50 30 L 50 10 L 10 10 Z M 10 30 "/>',
    '</svg>'), attribute_path)
compact_junction_bars(attribute_path, 1L)
attribute_svg <- xml2::read_xml(attribute_path)
stopifnot(grepl("translate\\(0 20\\.00000000\\) scale\\(1 0\\.20000000\\)",
                xml2::xml_attr(xml2::xml_find_first(attribute_svg, ".//*[local-name()='path']"), "transform")))
invalid_path <- file.path(tmp, "invalid.svg")
writeLines(c('<svg xmlns="http://www.w3.org/2000/svg">',
    '<path fill="rgb(54.509804%, 0%, 0%)" d="M 10 30 L 50 30 L 50 10 Z"/>',
    '</svg>'), invalid_path)
expect_error(compact_junction_bars(invalid_path, 1L))
cat("Compact junction bar tests passed\n")
