# From the package root: Rscript validation/free_data/fetch.R [local SwaptionCubeData.java]
args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args)) args[1] else tempfile(fileext = ".java")
if (!length(args)) {
  url <- "https://raw.githubusercontent.com/OpenGamma/Strata/171b1c3c9347e36534f014779064b1ff1bc19216/modules/pricer/src/test/java/com/opengamma/strata/pricer/swaption/SwaptionCubeData.java"
  download.file(url, src, mode = "wb")
}
# Byte-level reproducibility check against the pinned revision.
stopifnot(unname(tools::md5sum(src)) == "824b15ad8dedeb13199d9ef0c091b1b4")
java <- readLines(src)
start <- grep(" DATA_ARRAY_FULL = ", java)
lines <- java[start + seq_len(18)]
values <- as.numeric(unlist(strsplit(gsub("[{} ]", "", lines), ",", fixed = TRUE)))
grid <- expand.grid(moneyness = c(-200,-100,-50,-25,0,25,50,100,200)/10000,
                    expiry = c(1/12, 1/4, 1/2, 1, 2, 5), tenor = c(1,2,5))
stopifnot(length(values) == nrow(grid), all(is.finite(values)), all(values > 0),
          all(values < .05), values[5] == .001394, values[158] == .007016)
grid$vol <- values
write.csv(grid[c("expiry","tenor","moneyness","vol")],
          "validation/free_data/normal.csv", row.names = FALSE)
