args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2)
x <- read.table(args[1], header=FALSE, na.strings=c("NA", "."))
stopifnot(all(vapply(x, is.numeric, logical(1))))
x[] <- lapply(x, function(v) { v[is.na(v)] <- mean(v, na.rm=TRUE); v })
x <- x[, vapply(x, function(v) isTRUE(sd(v) > 0), logical(1)), drop=FALSE]
stopifnot(ncol(x) > 0)
fit <- prcomp(x, scale.=TRUE, rank.=50)
write.table(fit$x, args[2], sep="\t", quote=FALSE, col.names=FALSE, row.names=FALSE)
