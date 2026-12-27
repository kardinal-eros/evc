\encoding{UTF-8}

\name{evc}

\alias{EuroVeg Checklist}
\alias{evc}

\alias{evcLookup}
\alias{evcCode}
\alias{evcClass}
\alias{evcMatrix}
\alias{evc2vegsoup}

\title{
EuroVegChecklist (EVC) and Diagnostic Species for Classes.
}

\description{
  This set of functions provides means to analyze diagnostic species of classes
  of the plant communities dominated by vascular plants (EVC1) as provided with
  Mucina et al. (2016) in Electronic Appendix S1 (EuroSpeciesList 1).
}

\usage{
evcLookup()
evcCode(obj)
evcClass(obj, plot)
evcMatrix(obj, select, restrict, weighted = TRUE)
evc2vegsoup(obj, restrict, select)
}

\arguments{
  \item{ obj }{
    A \code{Vegsoup*} object.
  }
  \item{ plot }{
    \code{character}. A row name identifying a particular sample in a
    \code{Vegsoup*} object.
  }
  \item{ select }{
    \code{character}. A vector of EVC class codes to be selected for output.
    Must be a subset of \code{restrict}. Defaults to \code{restrict}.
  }
  \item{ restrict }{
    \code{character}. A vector of EVC class codes to restrict the analysis.
    Defaults to all classes.
  }
  \item{ weighted }{
    \code{logical}. If \code{TRUE} weight species by cover. A species belonging to
    several classes contributes its full cover to each of them. If \code{FALSE}
    count species.
  }
}

\details{
  Given an object where species (taxa) are mapped to vegetation classes in the
  \code{taxonomy} in a single column named \code{"evc.class.code"}. Codes of
  species belonging to several classes are separated by \code{"+"}, for example
  \code{"FES+MOL"}. Unknown codes are ignored with a warning.

  \code{evcCode} returns a list with class assignments.
  \code{evcClass} expands the \code{"evc.class.code"} string and casts a
  species by class matrix for a given plot.
  \code{evcMatrix} returns the shares of the selected classes in each plot of the
  object. Shares sum up to 1, or are all 0 if a plot has no species of these classes.
  \code{evcLookup()} returns a lookup table of class codes as used in Mucina et
  al. (2016).
  \code{evc2vegsoup} aggregates species according to their class membership and
  uses these instead of the original species. Shares are given as percentage
  cover. Plots without species of the selected classes are dropped with a warning.
}

\value{
\code{evcLookup} and \code{evcMatrix} return a \code{data.frame}, \code{evcCode} a
\code{list} and \code{evcClass} a \code{list} of three species by class tables
(\code{weighted.cover}, \code{cover} and \code{membership}). \code{evc2vegsoup}
returns an object of class \code{Vegsoup}.
}

\references{
Mucina, L. et al. (2016). Vegetation of Europe: hierarchical floristic classification system of vascular plant, bryophyte, lichen, and algal communities. Applied Vegetation Science, 19:3-264
}

\author{
Roland Kaiser
}

\seealso{
\code{\link{eiv}}
}

\examples{
library(vegsoup)
data(barmstein)
x <- barmstein

# assign arbitrary classes for demonstration
z <- taxonomy(taxonomy(x))
z$evc.class.code <- rep(c("FES", "SES+ASP", "PUB"), length.out = nrow(z))
x@taxonomy <- taxonomy(z)

head(evcLookup())
evcMatrix(x, select = c("FES", "SES", "ASP"))
evc2vegsoup(x)
}

\keyword{ manip }

