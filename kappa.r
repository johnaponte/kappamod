#' Kappa from kappa2 function from irr package modified to report variance
#' DOI: 10.32614/CRAN.package.irr 
kappa_macra <- function (v1,v2, weight = c("unweighted", "equal", "squared"), 
          sort.levels = FALSE) 
{
  ratings <- cbind(v1,v2)
  ratings <- as.matrix(na.omit(ratings))
  if (is.character(weight)) 
    weight = match.arg(weight)
  ns <- nrow(ratings)
  nr <- ncol(ratings)
  if (nr > 2) {
    stop("Number of raters exeeds 2. Try kappam.fleiss or kappam.light.")
  }
  r1 <- ratings[, 1]
  r2 <- ratings[, 2]
  if ((is.numeric(r1)) | (is.numeric(r2))) 
    sort.levels <- TRUE
  if (!is.factor(r1)) 
    r1 <- factor(r1)
  if (!is.factor(r2)) 
    r2 <- factor(r2)
  if (length(levels(r1)) >= length(levels(r2))) {
    lev <- c(levels(r1), levels(r2))
  }
  else {
    lev <- c(levels(r2), levels(r1))
  }
  if (sort.levels) 
    lev <- sort(lev)
  lev <- lev[!duplicated(lev)]
  r1 <- factor(ratings[, 1], levels = lev)
  r2 <- factor(ratings[, 2], levels = lev)
  ttab <- table(r1, r2)
  nc <- ncol(ttab)
  if (is.numeric(weight)) 
    w <- 1 - (weight - min(weight))/(max(weight) - min(weight))
  else if (weight == "equal") 
    w <- (nc - 1):0/(nc - 1)
  else if (weight == "squared") 
    w <- 1 - (0:(nc - 1))^2/(nc - 1)^2
  else w <- c(1, rep(0, nc - 1))
  wvec <- c(sort(w, decreasing = FALSE), w[2:length(w)])
  nw <- length(w)
  weighttab <- matrix(0, nrow = nw, ncol = nw)
  for (i in 1:nw) {
    weighttab[i, ] <- wvec[(nw - (i - 1)):(2 * nw - i)]
  }
  agreeP <- sum(ttab * weighttab)/ns
  tm1 <- apply(ttab, 1, sum)
  tm2 <- apply(ttab, 2, sum)
  eij <- outer(tm1, tm2)/ns
  chanceP <- sum(eij * weighttab)/ns
  value <- (agreeP - chanceP)/(1 - chanceP)
  w.i <- apply(rep(tm2/ns, nc) * weighttab, 2, sum)
  w.j <- apply(rep(tm1/ns, each = nc) * weighttab, 1, sum)
  var.matrix <- (eij/ns) * (weighttab - outer(w.i, w.j, "+"))^2
  varkappa <- (sum(var.matrix) - chanceP^2)/(ns * (1 - chanceP)^2)
  varkappa2 <- agreeP*(1-agreeP)/(ns*(1-chanceP)^2)
  SEkappa <- sqrt(varkappa)
  u <- value/SEkappa
  p.value <- 2 * (1 - pnorm(abs(u)))
  rval <- structure(
    list(
      method = paste("Cohen's Kappa for 2 Raters (Weights: ", 
                      paste(weight, collapse = ","), ")", sep = ""), 
      subjects = ns, 
                         
      raters = nr, irr.name = "Kappa", 
      value = value, 
      variance_orig= varkappa,
      variance_cohen = varkappa2,
      stat.name = "z", 
      statistic = u, 
      p.value = p.value), 
    class = "irrlist_macra")
  return(rval)
}

print.irrlist_macra <- function (x, ...) 
{
  cat(" ", x$method, "\n\n", sep = "")
  cat(paste(" Subjects =", x$subjects, "\n"))
  cat(paste("   Raters =", x$raters, "\n"))
  results <- paste(formatC(x$irr.name, width = 9, flag = "+"), 
                   "=", format(x$value, digits = 3), "\n")
  cat(results)
  variance_o <- paste(formatC("Variance original", width = 9, flag = "+"), 
                    "=", format(x$variance_orig, digits = 3), "\n")
  cat(variance_o)
  variance_c <- paste(formatC("Variance cohen", width = 9, flag = "+"), 
                   "=", format(x$variance_cohen, digits = 3), "\n")
  cat(variance_c)
  if (!is.null(x$statistic)) {
    statistic <- paste(formatC(x$stat.name, width = 9, flag = "+"), 
                       "=", format(x$statistic, digits = 3), "\n")
    cat("\n", statistic, sep = "")
    cat(paste("  p-value =", format(x$p.value, digits = 3), 
              "\n"))
  }
  if (!is.null(x$detail)) {
    cat("\n")
    if (is.table(x$detail)) 
      print(x$detail)
    else cat(x$detail, "\n")
  }
  if (!is.null(x$error)) 
    cat("\n ", x$error, "\n", sep = "")
}

#' Function to classify x
#' 
#' @param x value to be converted
#' @return classification as character
#' @importFrom dplyr case_when
#' @return a vector with the string classification
classify_kappa <- function(x) {
  case_when(
    x >=0    & x < 0.21 ~ "Slight",
    x >=0.21 & x < 0.41 ~ "Fair",
    x >=0.41 & x < 0.61 ~ "Moderate",
    x >=0.61 & x < 0.81 ~ "Substantial",
    x >=0.81 ~ "Near perfect")
}

#' Convert a kappa string to a factor
#' 
#' @x vector of string classification
kappa_as_factor <- function(x) {
  factor(x, 
         levels = 
           c(
             "Near perfect", 
             "Substantial", 
             "Moderate",
             "Fair",
             "Slight"), 
         ordered = T)
}

