source("validation/robust/es.R")
f <- rolling_es(1:7, 5, .7)
g <- rolling_es(c(1:5, -100, 50), 5, .7)
stopifnot(f$var[1] == 4, abs(f$es[1] - 14 / 3) < 1e-12,
          identical(f$es[1], g$es[1]), identical(f$var[1], g$var[1]),
          all(stress_es(f, 0)$robust_es == f$es),
          all(abs(stress_es(f, .3)$robust_es - f$es - 1) < 1e-12),
          inherits(try(stress_es(f, -.01), silent = TRUE), "try-error"))
