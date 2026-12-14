cci_lrscore <- function( exp , meta.data , sample , celltype , LR.ref, lr.database , detect_exp ,threads, pb = T ){
  
  suppressMessages({library(data.table)})
  #
  samples <-  meta.data[[sample]] %>% unique() %>% as.character()
  celltypes <- meta.data[[celltype]] %>% unique() %>% as.character()
  #
  all_group <- lapply( celltypes , function(x){
    temp <- lapply(celltypes, function(y){
      op <- data.table(   source  = x ,
                          target = y,
                          ligand = lr.database$ligand,
                          receptor = lr.database$receptor
                          
      )
      return(op)
    }) %>% rbindlist()
  }  ) %>% rbindlist() %>% data.frame()
  
  all_group$st <- paste( all_group$source, all_group$target , sep = '_'  )
  all_group$st2 <- paste( all_group$source, all_group$target , sep =  rawToChar(as.raw(c(0xE2, 0x86, 0x92)))  )
  all_group$lr <- paste( all_group$ligand, all_group$receptor , sep = '_'  )
  all_group$CCC.ID <- paste( all_group$st , all_group$lr , sep = '.' )
  #
  all_group <- setDT( all_group  )
  ag <- as.data.table(all_group)[, .(CCC.ID, source, target, ligand, receptor)]
  
  ## 1
  genes <- intersect(unique(c(ag$ligand, ag$receptor)), colnames(exp))
  
  ## 2
  idx  <- match(rownames(exp), rownames(meta.data))
  keep <- which(!is.na(idx)) 
  grp  <- factor(paste(meta.data$orig.ident[idx[keep]],
                       meta.data$celltype[idx[keep]], sep = "|"))
  
  ## 3
  G <- sparseMatrix(i = as.integer(grp), j = seq_along(grp), x = 1,
                    dims = c(nlevels(grp), length(grp)),
                    dimnames = list(levels(grp), NULL))
  
  ## 4
  X <- exp[keep, genes, drop = FALSE]
  if (is.data.frame(X)) X <- as.matrix(X) 
  mean_mat <- as.matrix(G %*% X) / Matrix::rowSums(G)
  rm(X, G); invisible(gc())
  
  ## 5
  keyY <- as.data.table(detect_exp)[reserved == "Y",
                                    paste(sample, celltype, gene, sep = "|")]
  
  ## 6
  res <- ag[, .(CCC.ID)]
  gcol_l <- match(ag$ligand,   colnames(mean_mat))
  gcol_r <- match(ag$receptor, colnames(mean_mat))
  
  if( pb ){
    #
    mypb <- pbmcapply::progressBar(min = 0 , max = length(samples) , initial = 0, style = "ETA"  )
    
    for ( i in 1:length(samples) ){
      utils::setTxtProgressBar(mypb, i )
      
      #
      sam = samples[i]
      
      ok <- paste(sam, ag$source, ag$ligand,   sep = "|") %chin% keyY &
        paste(sam, ag$target, ag$receptor, sep = "|") %chin% keyY
      
      row_l <- match(paste(sam, ag$source, sep = "|"), rownames(mean_mat))
      row_r <- match(paste(sam, ag$target, sep = "|"), rownames(mean_mat))
      
      C_ligand   <- mean_mat[cbind(row_l, gcol_l)]
      C_receptor <- mean_mat[cbind(row_r, gcol_r)]
      
      C_score <- C_ligand * C_receptor / (C_ligand + C_receptor)
      C_score[!ok] <- 0
      
      #
      C_score[is.nan(C_score)] <- 0
      
      set(res, j = sam, value = C_score)
      #
    }
    base::close(mypb)
    #
  }else{
    #
    for (sam in samples){
      ok <- paste(sam, ag$source, ag$ligand,   sep = "|") %chin% keyY &
        paste(sam, ag$target, ag$receptor, sep = "|") %chin% keyY
      
      row_l <- match(paste(sam, ag$source, sep = "|"), rownames(mean_mat))
      row_r <- match(paste(sam, ag$target, sep = "|"), rownames(mean_mat))
      
      C_ligand   <- mean_mat[cbind(row_l, gcol_l)]
      C_receptor <- mean_mat[cbind(row_r, gcol_r)]
      
      C_score <- C_ligand * C_receptor / (C_ligand + C_receptor)
      C_score[!ok] <- 0
      #
      C_score[is.nan(C_score)] <- 0
      
      set(res, j = sam, value = C_score)
    }
    #
  }
  score <- res[ , -1 ] %>% setDF()
  
  #
  rownames(score) <- all_group$CCC.ID
  colnames(score) <- samples
  score[ is.na(score)  ] <- 0
  #
  return(  list( CCC.info = all_group , LRscore = score , LR.ref = LR.ref  )  )
  
}
