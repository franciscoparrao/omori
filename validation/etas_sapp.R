# Ajuste ETAS temporal con SAPP::etasap (código de Ogata) para el harness de
# paridad de omori. Uso: Rscript etas_sapp.R <catalogo.csv> <m0>
# Imprime mu/k/c/alpha/p y la log-verosimilitud en el óptimo.

args <- commandArgs(trailingOnly = TRUE)
csv <- args[1]
m0 <- as.numeric(args[2])

d <- read.csv(csv, comment.char = "#")
keep <- d$mag >= m0 - 0.05  # borde inferior del bin, como el CLI de omori
tt <- d$time[keep]
mag <- d$mag[keep]
o <- order(tt)
tt <- tt[o]
mag <- mag[o]
t0 <- min(tt)
t1 <- max(tt)

suppressMessages(library(SAPP))
init <- c(0.1, 0.01, 0.01, 1.0, 1.1)  # partida genérica, independiente de omori
res <- etasap(tt, mag, threshold = m0 - 0.05, reference = m0, parami = init,
              zts = t0, tstart = t0, zte = t1, approx = 0, plot = FALSE)

cat(sprintf("mu %.8f\n", res$param[1]))
cat(sprintf("k %.8f\n", res$param[2]))
cat(sprintf("c %.8f\n", res$param[3]))
cat(sprintf("alpha %.8f\n", res$param[4]))
cat(sprintf("p %.8f\n", res$param[5]))
cat(sprintf("negll %.6f\n", res$ngmle))
