# Build README.md by running the code in README.Rmd with the installed package.
# Rscript data-raw/readme.R
knitr::knit("README.Rmd", "README.md", quiet = TRUE)
lines <- readLines("README.md")
end <- which(lines == "---")[2L]
lines <- lines[-seq_len(end + 1L)]
writeLines(lines, "README.md")
