#' Functional clustering
#' @description
#' Given a gene set list, this function calculates the similarity (Simpson measure) among gene sets. Then, it creates a graph of gene set similarity and finds the clusters of similar pathways.
#' @returns A list with:
#' * clust_res, data.frame with the results of clustering
#' * min_sim, selected minimum value of the ovcelap coefficient
#' * em, list with igraph object (pathway similarity graph), modularity, number of communities, average community size, number of communities with less than 2 pathways
#' * MP, data frame with gene_id, pathway and MP (meta-pathway)
#' 
#' @param gene_set_list named list of gene sets; e.g. names are pathway.
#' @param max_clusters maximum number of clusters of pathways.
#' @param simil_method method to define the similary of pathways; see ?calc_gs_sim()
#' @importFrom stats setNames
#' @export

functional_clustering <- function(gene_set_list=NULL, max_clusters=20, simil_method="Simpson"){
	

	### gene set similarity
	gene_set_sim <- calc_gs_sim(gsl = gene_set_list, method = simil_method)
	
	pathway_scores <- setNames(rep(1, length(names(gene_set_list))), names(gene_set_list))

	### functional clustering
	gs_size <- setNames(lengths(gene_set_list), names(gene_set_list))
	min_sim=seq(0, 1, by=.1)
	em_res <- lapply(min_sim, function(x) enrichment_map(gs_scores=pathway_scores, gene_set_sim=gene_set_sim, gs_size=gs_size, min_sim = x, verbose = F))
	
	clust_res_df <- data.frame(min_sim=seq(0, 1, by=.1), Q=unlist(lapply(em_res, function(x) x$Q)), N=unlist(lapply(em_res, function(x) x$N)), avg_size=unlist(lapply(em_res, function(x) x$avg_size)), comp_lt2=unlist(lapply(em_res, function(x) x$comp_lt2)))
	
	cat("Communities of pathways by minimum similarity:\n")
	print(clust_res_df)
	
	clust_res_df_filt <- clust_res_df[clust_res_df$N <= max_clusters, ]
	if(nrow(clust_res_df_filt) > 0){
		min_sim <- clust_res_df_filt$min_sim[which.max(clust_res_df_filt$Q)]
	}else{
		min_sim <- clust_res_df$min_sim[1]
	}
	cat("Selected min_sim:", min_sim, "\n")
	em_res <- enrichment_map(gs_scores=pathway_scores, gene_set_sim=gene_set_sim, gs_size=gs_size, min_sim = min_sim, verbose = F)
	cat("#communities:", length(unique(V(em_res$ig)$comm_id)), "\n")
	
	ans <- list(
		clust_res=clust_res_df,
		min_sim=min_sim,
		em=em_res,
		MP=data.frame(gene_id=unlist(gene_set_list), pathway=rep(names(gene_set_list), lengths(gene_set_list)))
	)

	ans$MP$MP <- V(em_res$ig)$comm_id[match(ans$MP$pathway, V(em_res$ig)$name)]
	
	return(ans)
	
}