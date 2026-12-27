#	calculate median according to Möller 1992
moeller <- function (x) {
	x <- x[ !is.na(x) ]
	if (length(x) == 0) return(NA_real_) # too many NA species values
	x_M <- median(x)
	#	the median falls between two classes, there is no median class
	if (!any(x == x_M)) return(x_M)
	U <- x_M - 0.5
	b <- 1
	n <- length(x)
	B_u <- length(x[ x < x_M ])
	n_x <- length(x[ x == x_M ])	
	r <- U + b * ( (n/2-B_u) / n_x )
	return(r)
}

#	function to round values preserving a sum of 100%
.round.preserve.sum <- function(x, digits = 0) {
	u <- 10^digits
	x <- x * u
	y <- floor(x)
	i <- tail(order(x - y), round(sum(x)) - sum(y))
	y[ i ] <- y[ i ] + 1
	r <- y / u
	return(r)
}