#' Participation coefficient
#' @param g igraph object
#' @param memb vertex membership to community
#' @importFrom igraph is_igraph as_adj
#' @export
# This is a modified version of the function part_coeff() available in brainGraph R package, https://github.com/cwatson/brainGraph

part_coeff <- function (g=NULL, memb=NULL) {
  
    stopifnot(is_igraph(g))
  
    A <- as_adj(g, sparse = FALSE, names = FALSE)

    Ki <- colSums(A)
    N <- max(memb)
    Kis <- t(rowsum(A, memb))
    
    ans <- 1 - ((1 / Ki^2) * rowSums(Kis^2))
    
    return(ans)
  
}
