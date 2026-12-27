#	clean string
eivClean <- function (x) {
	#	factors must not be converted to their integer codes
	x <- trimws(as.character(x))
	x[ x %in% c("x", "-", "?", "n.a.", "") ] <- NA
	r <- as.numeric(x)
	return(r)
}

#	calculate median
eivMedian <- function (obj, plot) {
	# get plot
	xi <- as(obj[ plot, ], "Vegsoup")
	# discard decostand method
	decostand(xi) <- NULL

	# retrieve ecological indicator values (eiv)
	r <- taxonomy(taxonomy(xi))
	r <- r[, c(grep("abbr", names(r)), grep("taxon", names(r)), grep("eiv", names(r))) ]
	r <- data.frame(
			eiv.l.median = round(moeller(eivClean(r$eiv.l)), 2),
			eiv.t.median = round(moeller(eivClean(r$eiv.t)), 2),
			eiv.k.median = round(moeller(eivClean(r$eiv.k)), 2),			
			eiv.f.median = round(moeller(eivClean(r$eiv.f)), 2),
			eiv.r.median = round(moeller(eivClean(r$eiv.r)), 2),
			eiv.n.median = round(moeller(eivClean(r$eiv.n)), 2))
			
	return(r)
}

#	calculate threshold cover
eivThreshold <- function (obj, plot, threshold = 4, parameter = "eiv.n", greater = FALSE, summary = TRUE) {
	if (length(plot) != 1) {
		stop("argument plot must be of length 1", call. = FALSE)
	}
	if (!any(names(taxonomy(taxonomy(obj))) == parameter)) {
		stop("column \"", parameter, "\" not found in taxonomy of obj", call. = FALSE)
	}
	# get plot
	xi <- as(obj[ plot, ], "Vegsoup")
	# discard decostand method
	decostand(xi) <- NULL
	#	get percentage cover
	xx <- data.frame(t(as.numeric(xi)))
	names(xx) <- "cov"
	# scale cover to sum up to 100%
	xx$cov.scaled <- round(xx$cov / sum(xx$cov) * 100, 1)
	# get taxon names
	xx$abbr <- decode(xx, xi)$abbr

	# retrieve ecological indicator values (eiv)
	zz <- taxonomy(taxonomy(xi))
	zz <- zz[, c(grep("abbr", names(zz)), grep("taxon", names(zz)), grep("eiv", names(zz))) ]
	#	bind eiv with species list
	r <- cbind(xx, zz[ match(xx$abbr, zz$abbr), ])

	#	apply threshold
	if (greater) {
		r$threshold <- eivClean(r[[ parameter ]]) >= threshold
	} else {
		r$threshold <- eivClean(r[[ parameter ]]) <= threshold
	}

	# create summary
	if (summary) {
		r <- data.frame(
			plot = plot,
			cov.threshold = round(sum(r[ which(r$threshold == TRUE), ]$cov), 2),
			cov.scaled.threshold = round(sum(r[ which(r$threshold == TRUE), ]$cov.scaled), 2),
			cov.total = round(sum(r$cov), 2),
			eiv.n.median = round(moeller(eivClean(r$eiv.n)), 2),
			eiv.f.median = round(moeller(eivClean(r$eiv.f)), 2),
			eiv.r.median = round(moeller(eivClean(r$eiv.r)), 2),
			eiv.t.median = round(moeller(eivClean(r$eiv.t)), 2)
		)
	}
	return(r)
}

#	plot eiv
#plot.eiv <- function (obj, notch = TRUE) {
#	op <- par(mfrow = c(3,2)); on.exit(par(op))
#	hist(obj$richness[ obj$type == "pasture" ], main = "pasture", xlab = "richness", xlim = c(0, 80))
#
#	if (any(names(obj) != "richness")) {
#		message("calculate richness")
#		obj$richness <- richness(obj, "sample")
#	}
#	scatter.smooth(obj$cov.scaled.threshold, obj$richness,
#		xlab = "N cover threshold (scaled)", ylab = "richness")
#	abline(v = 50, lty = "dotted")
#	abline(v = 75, lty = "dotted")
#
#	plot(obj$eiv.n.median ~ obj$cov.scaled.threshold,
#		ylab = "N median", xlab = "N cover threshold (scaled)")
#	fit <- lm(obj$eiv.n.median ~ obj$cov.scaled.threshold)
#	abline(fit, col = 2)
#	abline(h = 4, lty = "dotted")
#	abline(v = 50, lty = "dotted")
#	abline(v = 75, lty = "dotted")
#
#	boxplot(obj$richness ~ obj$threshold.scaled, notch = notch,
#		xlab = "Threshold > 50", ylab = "richness")
#
#	boxplot(obj$richness ~ obj$threshold2.scaled, notch = notch,
#		xlab = "Threshold > 75", ylab = "richness")
#}
