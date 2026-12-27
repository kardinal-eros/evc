\encoding{UTF-8}

\name{moeller}
\alias{moeller}

\title{
Calculate Median of Ecological Indicator Values.
}

\description{
Calculate the median of ecological indicator values according to the method of Möller (1992)
}

\usage{
moeller(x)
}

\arguments{
  \item{ x }{
    numeric. In the typical case integer values.
}
}

\details{
The indicator values are treated as classes of width 1 and the median is
interpolated within the median class. If the number of values is even and
the median falls between two classes, there is no median class and the mean of the
two middle values is returned. Missing values are discarded.
}

\value{
A single \code{numeric} value, \code{NA} if there are no values.
}

\references{
Möller, H (1992). Zur Verwendung des Medians bei Zeigerwertberechnungen nach ELLENBERG. Tuexenia, 12:25-28
}

\author{
Roland Kaiser
}

\seealso{
\code{\link{eiv}}
}

\examples{
moeller(c(1, 2, 2, 3, 9))
# the median falls between two classes
moeller(c(1, 2))
}

\keyword{ univar }

