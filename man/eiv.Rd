\encoding{UTF-8}

\name{eiv}

\alias{Ellenberg ecological indicator values}
\alias{eiv}
\alias{eivClean}
\alias{eivMedian}
\alias{eivThreshold}

\title{
Work with Ecological Indicator Values.
}

\description{
Summarize species cover within defined threshold in order to identify nutrient poor or wet habitats.
}

\usage{
eivClean(x)
eivMedian(obj, plot)
eivThreshold(obj, plot, threshold = 4, parameter = "eiv.n", greater = FALSE, summary = TRUE)
}

\arguments{
  \item{ x }{
     \code{character}. A vector of strings to be cleaned.
  }
  \item{ obj }{
    A \code{Vegsoup*} object.
  }
  \item{ plot }{
    \code{character}. A rowname identifying a particular sample in a \code{Vegsoup*} object.
  }
  \item{ threshold }{
    \code{integer}. Threshold value of ecological indicator value.
  }
  \item{ parameter }{
    \code{character}. A column name identifying ecological indicator value (e.g. eiv.n or eiv.f).
  }
  \item{ greater }{
    \code{logical}. TRUE equals \verb{>=} and FALSE \verb{<=}.
  }
  \item{ summary }{
    \code{logical}. Report summary.
  }
}

\details{
The \code{taxonomy} of \code{obj} must have columns \code{"eiv.l"},
\code{"eiv.t"}, \code{"eiv.k"}, \code{"eiv.f"}, \code{"eiv.r"} and
\code{"eiv.n"}. \code{eivClean} turns the special values \code{"x"},
\code{"-"}, \code{"?"}, \code{"n.a."} and empty strings into \code{NA}.

Medians are calculated with \code{\link{moeller}}. Note, \code{eivMedian} uses
each taxon once, but \code{eivThreshold} uses a taxon once for each layer where it
occurs. Therefore, medians can differ if a taxon occurs in several layers.
}

\value{
\code{eivClean} returns a \code{numeric} vector, \code{eivMedian} a
\code{data.frame} with a single row. \code{eivThreshold} returns a \code{data.frame}
with a single row if \code{summary = TRUE}, otherwise a \code{data.frame} with a row for
each species.
}

\references{
Möller, H (1992). Zur Verwendung des Medians bei Zeigerwertberechnungen nach ELLENBERG. Tuexenia, 12:25-28
}

\author{
Roland Kaiser
}

\seealso{
\code{\link{moeller}}, \code{\link{evc}}
}

\examples{
eivClean(c("1", "x", "?", "9"))
}

\keyword{ manip }

