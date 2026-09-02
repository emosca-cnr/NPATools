#' Define the enrichment matrix
#' @description
#' Given the results obtained from ora() or gsea(), this function creates a gene sets-by-tests matrix
#' @param enrichment_res lists obtained using ora() or gsea()
#' @param stat the value that will be used to define the matrix
#' @param row.names the value that will be used as row.names of the matrix
#' @param row.subset subset of rows
#' @export
#' 
enrichment_matrix <- function(enrichment_res=NULL, stat=NULL, row.names=NULL, row.subset=NULL){
  
  if(length(enrichment_res)<2){
    stop("enrichment_res must contain at least 2 element.\n")
  }
  stopifnot(!is.null(stat))
  stopifnot(!is.null(row.names))
  stopifnot(stat %in% colnames(enrichment_res[[1]]))
  stopifnot(row.names %in% colnames(enrichment_res[[1]]))
  

  X_matrix <- merge(enrichment_res[[1]][, c(row.names, stat)], enrichment_res[[2]][, c(row.names, stat)], by=1, all=T, sort=F)
  colnames(X_matrix)[2:3] <- names(enrichment_res)[1:2]
  
  if(length(enrichment_res)>2){
    for(i in 3:length(enrichment_res)){
      X_matrix <- merge(X_matrix, enrichment_res[[i]][, c(row.names, stat)], by=1, all = T, sort=F)
      colnames(X_matrix)[i+1] <- names(enrichment_res)[i]
    }
  }
  
  rownames(X_matrix) <- X_matrix[, row.names]
  X_matrix[, row.names] <- NULL

  #subset rows
  if(!is.null(row.subset)){
    X_matrix <- X_matrix[row.subset,]
  }
  
  return(X_matrix)
  
}
