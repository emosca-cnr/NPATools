#' Score a network by vertex weights
#' The functions calculate the ration between the sum of vertex weights and the sum of the top n weights, where n is network size. If the network contains the top n weights the output is 1.
#' @param ig igraph object
#' @param X0_vector named vector with scores; names must be the same type in V(ig)$name
#' @returns The ratio between the sum of vertex weights and the sum of the top n weights, where n is network size.
#' @importFrom igraph V vcount
#' 
score_by_X0 <- function(ig=NULL, X0_vector=NULL){
	
	X0_vector_cumsum <- cumsum(sort(X0_vector, decreasing = T))
	
	ans <- 0
	num <- sum(X0_vector[names(X0_vector) %in% V(ig)$name])
	if(num>0){
		denom <- X0_vector_cumsum[vcount(ig)]
		if(denom>0){
			ans <- num / denom
		}
	}
	return(ans)
}
