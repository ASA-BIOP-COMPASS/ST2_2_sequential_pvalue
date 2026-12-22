# seqP
# Jiangtao Gou
# 2025-01-10
# License: GNU General Public License v3.0
# require R package ldbounds
#
seqP <- function (tvec, pvec, phi) {
  numP <- length(pvec) 
  if (numP > length(tvec)) {
    stop("Error: More p-values than the number of stages.")
  }
  targetSeqP <- function (alpha, tvec, pvl, idx, phi) {
    ldbrslt <- ldbounds::ldBounds(t = tvec, 
                                  iuse = 4, 
                                  alpha = alpha, 
                                  phi = phi,
                                  side = 1)
    critP <- ldbrslt$nom.alpha[idx]
    return (critP - pvl)
  }
  #
  seqPvlraw <- rep(NA, times = numP)
  #
  for (iii in 1:numP) {
    unrtResult <- uniroot(f = targetSeqP, 
                          interval = c(1e-6, 1 - 1e-3), 
                          tol = .Machine$double.eps^0.8,
                          tvec = tvec, 
                          pvl = pvec[iii], 
                          idx = iii, 
                          phi = phi)
    seqPvlraw[iii] <- unrtResult$root
  }
  #
  seqPvl <- rep(1, times = numP)
  for (jjj in 1:length(tvec)) {
    if (jjj == 1) {
      seqPvl[jjj] <- seqPvlraw[jjj]
    } else if (jjj <= numP) {
      if (seqPvlraw[jjj] < seqPvl[jjj - 1]) {
        seqPvl[jjj] <- seqPvlraw[jjj]
      } else {
        seqPvl[jjj] <- seqPvl[jjj - 1]
      }
    } else {
      seqPvl[jjj] <- seqPvl[numP]
    }
  }
  return (list(seqPvl = seqPvl, seqPvlraw = seqPvlraw))
}
