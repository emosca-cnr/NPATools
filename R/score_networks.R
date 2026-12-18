#' Score the networks composed of a ranked list of genes
#' 
#' @description
#' The networks are scored by:
#' 
#' * modularity;
#' * network components;
#' * omega z-score peaks;
#' * presence of linkers.
#' 
#' @param g_CC_LCC list of CC and LCC as produced by means of calc_CC_LCC()
#' @param NRsummary NRsummary element of the output of function NR()
#' @param X0 the X0 matrix
#' @param X0_column the column of X0 that will be considered
#' @param commMethods community method(s) that will be considered
#' @param BPPARAM optional BBPARAM

#' @returns
#' A data frame with the following quantities for CC and LCC:
#' 
#' * `X0_`: sum of the X0 values in the network divided by the sum of the n genes with the highest X0 values, where n network size (CC or LCC);
#' * `linkers`: fraction of linkers, that is, genes with X0(i) equal to 0;
#' * `omega`: NR omega value;
#' * `z`: omega z-score;
#' * `p_val`: omega p_val;
#' * `n_V_`: number of vertices;
#' * `n_E_`: number of links;
#' * `a_`: algorithm used to find the communities;
#' * `Q_`: modularity;
#' * `n_comm_`: number of communities.
#' @importFrom igraph V vcount
#' @importFrom BiocParallel SerialParam
#' @importFrom stats setNames
#' @export

score_networks <- function(g_CC_LCC = NULL, X0=NULL, X0_column=1, NRsummary=NULL, commMethods="fastgreedy", BPPARAM=NULL) {
	
	stopifnot(!is.null(g_CC_LCC) | !is.null(NRsummary) | !is.null(X0))
	stopifnot(identical(names(g_CC_LCC$g_CC), names(g_CC_LCC$g_LCC)))
	
	if (is.null(BPPARAM)) {
		BPPARAM <- SerialParam()
	}
	
	cat("Quantyfing the X0 enrichment...\n")
	cat("\tX0_column =", X0_column, ",", colnames(X0)[X0_column], "...\n")
	X0_vector <- setNames(X0[, X0_column], rownames(X0))
	
	#scores CC/LCC relative the maximum score that can be achieved by the same number of vertices
	X0_sum_CC <- unlist(lapply(g_CC_LCC$g_CC, score_by_X0,  X0_vector=X0_vector)) 
	X0_sum_LCC <- unlist(lapply(g_CC_LCC$g_LCC, score_by_X0, X0_vector=X0_vector))
	
	cat("Qauntifying the presence of linkers...\n")
	linkers <- unlist(lapply(g_CC_LCC$g_CC, function(x) as.numeric(sum(X0_vector[names(X0_vector) %in% V(x)$name]==0) / vcount(x))))
	linkers[!is.finite(linkers)] <- 0
	
	cat("Assessing modularity...\n")
	mod_res <- assess_modularity(g_CC_LCC = g_CC_LCC, commMethods = commMethods, BPPARAM = BPPARAM)
	
	cat("Assembling output table...\n")
	ans <- data.frame(rank=names(g_CC_LCC$g_CC), X0_CC=as.numeric(X0_sum_CC), X0_LCC=as.numeric(X0_sum_LCC), linkers=linkers)
	
	#merge with NR
	ans <- merge(ans, NRsummary[, c("rank", "omega", "z", "p_val")], by="rank", sort=F)

	#Omega change by rank
	ans$dOmega <- c(0, (ans$omega[2:nrow(ans)] - ans$omega[1:c(nrow(ans)-1)]) / (as.numeric(ans$rank[2:nrow(ans)]) - as.numeric(ans$rank[1:c(nrow(ans)-1)])))

	#modularity
	ans <- merge(ans, mod_res[, !grepl("algorithm", colnames(mod_res))], by="rank", sort=F)
	
	ans <- ans[order(as.numeric(ans$rank)), ]
	
	return(ans)
	
}

