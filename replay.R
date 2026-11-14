# Regenerate nine columns of the male-fetus sheet with R's default generator (base R only).
#
#   set.seed(123); z <- rnorm(7200)      # blocks of 400 draws, starting after the first 3600
#   sheet rows 683-1082, column k = z[3600 + 400*k + 1:400]
#     raw reads, aligned fraction, duplicate fraction, unique reads: mean(head) + sd(head) * z
#       (head = the same column in rows 1-682)
#     Z-values of chromosomes 13, 18, 21, X, Y: z itself
#   printed value = round(.., 0 or 9 decimals); unique reads = floor(..)
#
# Exits non-zero unless every claimed cell is reproduced at its printed precision.

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(sub("^--file=", "", args[grep("^--file=", args)]))
if (length(here) == 0 || here == "") here <- "."
csv <- list.files(here, pattern = "-nipt-male-fetus-records\\.csv$", full.names = TRUE)[1]
d <- read.csv(csv, fileEncoding = "UTF-8", check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character")

head_rows <- 1:682
tail_rows <- 683:1082
cols <- list(
  list("原始读段数", "head", 0, "round"),
  list("在参考基因组上比对的比例", "head", 9, "round"),
  list("重复读段的比例", "head", 9, "round"),
  list("唯一比对的读段数", "head", 0, "floor"),
  list("13号染色体的Z值", "z", 9, "round"),
  list("18号染色体的Z值", "z", 9, "round"),
  list("21号染色体的Z值", "z", 9, "round"),
  list("X染色体的Z值", "z", 9, "round"),
  list("Y染色体的Z值", "z", 9, "round")
)
# cells that the recipe does not reproduce (README, "Not explained"): 序号 of the row
not_claimed <- data.frame(col = "唯一比对的读段数", id = c(717, 901, 923, 1054))

set.seed(123)
stream <- rnorm(3600 + 400 * length(cols))
ok <- 0; n <- 0; nc <- 0
for (k in seq_along(cols)) {
  nm <- cols[[k]][[1]]; scale <- cols[[k]][[2]]; dec <- cols[[k]][[3]]; rule <- cols[[k]][[4]]
  z <- stream[3600 + 400 * (k - 1) + 1:400]
  txt <- d[[nm]][tail_rows]
  pub <- as.numeric(txt)
  if (scale == "z") gen <- z else {
    h <- as.numeric(d[[nm]][head_rows])
    gen <- mean(h) + sd(h) * z
  }
  # step of each printed cell; cells stored in scientific notation carry only their own digits
  u <- rep(10^-dec, 400)
  sci <- grepl("e", txt, ignore.case = TRUE)
  # e.g. -3.85e-05 -> step 1e-7
  u[sci] <- 10^(as.numeric(sub("^[^e]*e", "", txt[sci])) - nchar(sub("e.*$", "", sub("^-?[0-9]*\\.?", "", txt[sci]))))
  dd <- pub - gen
  hit <- if (rule == "round") abs(dd) <= u / 2 * (1 + 1e-9) else (dd > -u * (1 + 1e-9) & dd <= u * 1e-9)
  id <- as.numeric(d[["序号"]][tail_rows])
  excl <- id %in% not_claimed$id[not_claimed$col == nm]
  cat(sprintf("%s: %d of %d claimed cells reproduced%s\n", nm, sum(hit & !excl), sum(!excl),
              if (any(excl)) sprintf("; not claimed (see README): rows %s", paste(id[excl], collapse = ", ")) else ""))
  ok <- ok + sum(hit & !excl); n <- n + sum(!excl); nc <- nc + sum(excl)
}
cat(sprintf("\n%d of %d claimed cells reproduced in R (%d further cells listed under 'Not explained' do not match).\n", ok, n, nc))
quit(status = if (ok == n && n > 0) 0 else 1)
