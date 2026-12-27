library(vegsoup)
library(evc)

#	returns the message of an error or warning
msg <- function (x) {
	tryCatch({ x; "" }, error = conditionMessage, warning = conditionMessage)
}

#	median
stopifnot(all.equal(moeller(c(1, 2, 2, 3, 9)), 2.25))
stopifnot(all.equal(moeller(c(1, 2)), 1.5))
stopifnot(all.equal(moeller(c(1, 3)), 2))
stopifnot(is.na(moeller(c(NA, NA))))

#	special values and factors
stopifnot(identical(eivClean(c("3", "x", "-", "?", "n.a.", "")), c(3, rep(NA, 5))))
stopifnot(identical(eivClean(factor(c("9", "x", "5"))), c(9, NA, 5)))

#	arbitrary classes and indicator values
data(barmstein)
x <- barmstein
z <- taxonomy(taxonomy(x))
z$evc.class.code <- rep(c("FES", "SES+ASP", NA, "PUB"), length.out = nrow(z))
for (i in c("l", "t", "k", "f", "r", "n")) {
	z[[ paste0("eiv.", i) ]] <- rep(c("1", "4", "x", "7", "9"), length.out = nrow(z))
}
x@taxonomy <- taxonomy(z)
p <- rownames(x)[1]

#	indicator values
stopifnot(identical(dim(eivMedian(x, p)), c(1L, 6L)))
a <- eivThreshold(x, p, threshold = 4)
b <- eivThreshold(x, p, threshold = 4, summary = FALSE)
stopifnot(a$cov.threshold == sum(b$cov[ b$eiv.n %in% c("1", "4") ]))
stopifnot(a$cov.total == sum(b$cov))
stopifnot(grepl("not found in taxonomy", msg(eivThreshold(x, p, parameter = "foo"))))
stopifnot(grepl("length 1", msg(eivThreshold(x, rownames(x)[1:2]))))

#	classes, compare with a calculation by hand
r <- evcClass(x, p)
xi <- x[p, ]
m <- as.numeric(layers(xi, collapse = "ol"))
m <- setNames(m[1, ], decode(t(m), xi)$abbr)
k <- setNames(z$evc.class.code, z$abbr)[ names(m) ]
stopifnot(all.equal(sum(r$cover$FES), sum(m[ k %in% "FES" ])))
stopifnot(all.equal(sum(r$weighted.cover$SES), sum(m[ k %in% "SES+ASP" ]) / 2))

#	species contribute their full cover to each of their classes
s <- c("FES", "SES")
w <- evcMatrix(x, select = s)
stopifnot(all.equal(unname(unlist(w[p, ])),
	c(sum(m[ k %in% "FES" ]), sum(m[ k %in% "SES+ASP" ])) /
	sum(m[ k %in% c("FES", "SES+ASP") ])))
u <- evcMatrix(x, select = s, weighted = FALSE)
stopifnot(all.equal(unname(rowSums(u)), rep(1, nrow(x))))
stopifnot(all.equal(unname(rowSums(evcMatrix(x))), rep(1, nrow(x))))
stopifnot(all(evcMatrix(x, select = "ALN") == 0))
stopifnot(grepl("unknown", msg(evcMatrix(x, restrict = "foo"))))
stopifnot(grepl("not found in restrict", msg(evcMatrix(x, select = "MOL", restrict = "FES"))))

#	classes as species, plot names must not be changed
rownames(x) <- paste0("2010-", seq_len(nrow(x)))
v <- evc2vegsoup(x, select = s)
stopifnot(inherits(v, "Vegsoup"))
stopifnot(identical(rownames(v), rownames(x)))
m <- as.numeric(v)
stopifnot(all.equal(unname(rowSums(m)), rep(100, nrow(x))))
stopifnot(all.equal(unname(m[, 1]), unname(w[, 1]) * 100))
stopifnot(all(taxonomy(v)$taxon %in% evcLookup()$name))
stopifnot(grepl("no species", msg(suppressWarnings(evc2vegsoup(x, select = "ALN")))))

#	unknown codes and missing column
z$evc.class.code[1] <- "FES+foo"
x@taxonomy <- taxonomy(z)
stopifnot(grepl("unknown class code\\(s\\): foo", msg(evcMatrix(x))))
z$evc.class.code <- NULL
x@taxonomy <- taxonomy(z)
stopifnot(grepl("evc.class.code", msg(evcMatrix(x))))
