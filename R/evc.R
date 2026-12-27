evcLookup <- function () {
	file <- system.file("extdata", "EuroVegChecklistClasses.csv",
                    package = "evc")
	r <- read.csv(file, colClasses = "character")
	return(r)	
}

evcCode <- function (obj) {
	x <- taxonomy(obj)$evc.class.code
	if (is.null(x)) {
		stop("column \"evc.class.code\" not found in taxonomy of obj", call. = FALSE)
	}
	#	species without class have an empty vector
	x <- as.character(x)
	x[ is.na(x) ] <- ""
	r <- lapply(strsplit(x, "+", fixed = TRUE), trimws)
	names(r) <- taxonomy(obj)$abbr
	return(r)
}

#	function to deparse evc class code string and cast to species by class matrix	
evcClass <- function (obj, plot) {
	labels <- evcLookup()$evc.class.code
	
	#	subset plot
	xi <- as(obj[ plot, ], "Vegsoup")
	decostand(xi) <- NULL
	
	#	decompose class membership string  
	ri <- evcCode(xi)
	test <- setdiff(unlist(ri), labels)
	if (length(test) > 0) {
		warning("ignored unknown class code(s): ", paste(test, collapse = ", "),
			call. = FALSE)
		ri <- lapply(ri, intersect, labels)
	}

	#	matrix of class membership	
	r <- matrix(nrow = length(ri), ncol = length(labels))
	dimnames(r) <- list(names(ri), labels)
	r <- as.data.frame(r)
	r1 <- r
	r1[ ] <- FALSE
	
	for (i in seq_along(ri)) {
		r1[ i, unique(ri[[ i ]]) ] <- TRUE
	}
	
	#	matrix of cover value
	ri <- t(as.numeric(layers(xi, collapse = "ol")))
	#	match by name, do not rely on the order of species
	ri <- ri[ match(rownames(r1), decode(ri, xi)$abbr), 1 ]
	r2 <- r1 * ri
		
	#	integer matrix of taxon in classes
	r3 <- r1 * as.integer(1)
	n <- rowSums(r3)
	r3 <- r3 * n
	
	#	weighted cover
	r4 <- r2 / r3
	r4[ t(apply(r4, 1, is.nan)) ] <- 0

	r <- list(weighted.cover = r4, cover = r2, membership = r1)
	
	return(r)
}	

#	function to cast class memberships to matrix
evcMatrix <- function (obj, select, restrict, weighted = TRUE) {
	labels <- evcLookup()$evc.class.code
	if (missing(restrict)) restrict <- labels
	if (missing(select)) select <- restrict
	
	test <- setdiff(restrict, labels)
	if (length(test) > 0) {
		stop("unknown class code(s) in restrict: ",
			paste(test, collapse = ", "), call. = FALSE)
	}
	test <- setdiff(select, restrict)
	if (length(test) > 0) {
		stop("class code(s) in select not found in restrict: ",
			paste(test, collapse = ", "), call. = FALSE)
	}
	
	#	weighted = TRUE means weighted by the cover of species, otherwise species
	#	are counted. This intentionally uses "cover" and not "weighted.cover" of
	#	evcClass: a species belonging to several classes contributes its full
	#	cover to each of them, cover is not split among classes.
	what <- ifelse(weighted, "cover", "membership")
	r <- sapply(rownames(obj), function (y) {
		colSums(evcClass(obj, y)[[ what ]])
		}, simplify = FALSE)
	r <- as.data.frame(do.call(rbind, r))[ select ]
	
	#	plots without any species of the selected classes have a sum of 0
	n <- rowSums(r)
	n[ n == 0 ] <- 1
	r <- r / n
	
	return(r)
}

#	function to transform evc classes to species and build Vegsoup object
evc2vegsoup <- function (obj, restrict, select) {
	labels <- evcLookup()
	
	#	shares sum up to 1, but we need percentage cover
	X <- as.matrix(evcMatrix(obj, weighted = TRUE,
			restrict = restrict,
			select = select)) * 100
	
	test <- rowSums(X) == 0
	if (any(test)) {
		warning("dropped plot(s) without species of the selected classes: ",
			paste(rownames(X)[ test ], collapse = ", "), call. = FALSE)
	}
	if (all(test)) {
		stop("no species of the selected classes found", call. = FALSE)
	}
	
	#	cast to long format, keep order of plots
	ij <- which(t(X) > 0, arr.ind = TRUE)
	X <- species(data.frame(
		plot = rownames(X)[ ij[, 2] ],
		abbr = colnames(X)[ ij[, 1] ],
		layer = "ol",
		cov = as.character(t(X)[ ij ]),
		stringsAsFactors = FALSE))
	
	Z <- labels[ match(unique(X$abbr), labels$evc.class.code), ]
	names(Z) <- c("abbr", "taxon")
	rownames(Z) <- Z$abbr
	
	Y <- sites(obj)
	Y$plot <- rownames(obj)
	Y$latitude <- coordinates(obj)[, 2]
	Y$longitude <- coordinates(obj)[, 1]
	Y <- stackSites(Y[ !test, ])
	
	XZ <- SpeciesTaxonomy(X, Z)
	
	r <- Vegsoup(XZ, Y, coverscale = "percentage")
	return(r)
}
