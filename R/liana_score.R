liana_lrscore <- function( exp,meta.data,sample,celltype, lr.database ,LR.species,LR.method,LR.ref,
                            min.cell  , min.prob , threads , liana_threads = NULL, pb = T  ){
  #
  if( is.null(threads) ){  liana_threads <- parallel::detectCores()-1  }else{  liana_threads <- threads  }
  #
  suppressWarnings(
    suppressMessages({
      sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = t(as.matrix(exp))),
        metadata = meta.data
      )
      sce$celltype <- meta.data[[ celltype ]] %>% as.character()
      sce@assays@data@listData[["logcounts"]] <- sce@assays@data@listData[["counts"]]
      #
      if( LR.species == 'human' ){
        resource <- lr.database
        lr.database <- liana::select_resource( resource  ) %>% as.data.frame()
        lr.database <- data.frame( ligand = lr.database[, grepl("source_genesymbol", colnames(lr.database) ) ],
                                   receptor = lr.database[, grepl("target_genesymbol", colnames(lr.database) ) ]
        )
      }else if( LR.species == 'mouse' ){
        resource <- 'MouseConsensus'
        lr.database <- liana::select_resource( resource  ) %>% as.data.frame()
        lr.database <- data.frame( ligand = lr.database$MouseConsensus.source_genesymbol,
                                   receptor = lr.database$MouseConsensus.target_genesymbol
        )
      }
    }
    )
  )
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
  LRscore <- w.pblapply(samples, function(x){
    sce_sub <- sce[, meta.data[[sample]] == x ]
    
    myres <- rep(  0 , length( all_group$CCC.ID   ) )
    names(myres) <- all_group$CCC.ID
    
    ###1.SingleCellSignalR
    if (  LR.method == 'SingleCellSignalR'   ){
      iserror <-tryCatch({
        suppressMessages(
          suppressWarnings(
            liana_res <- liana::liana_wrap( sce_sub,
                                            idents_col = "celltype",
                                            method = c( "sca"),
                                            resource = resource,
                                            min_cells = min.cell,
                                            expr_prop = min.prob,
                                            assay = 'logcounts',
                                            assay.type= 'logcounts',
                                            parallelize =T,  workers = liana_threads, verbose = F
            )
          )
        )
      },error = function(e){
        NULL
      }
      )
      #
      if ( "NULL" %in% class( iserror ) ){  stop( simpleError( paste0( "Failed to evaluate the LR score for the -- ", x , " -- sample using the -- ", LR.method , " -- algorithm. Consider reducing the min.cell, min.exp, and min.prob thresholds." )  ) )  }
      
      liana_res <- iserror
      liana_res$st <- paste( liana_res$source, liana_res$target , sep = '_'  )
      liana_res$lr <- paste( liana_res$ligand, liana_res$receptor , sep = '_'  )
      liana_res$CCC.ID <- paste( liana_res$st , liana_res$lr , sep = '.' )
      #
      raw_score <- as.numeric( liana_res$LRscore)
      names(raw_score) <- liana_res$CCC.ID
      
      idx <- intersect(names(myres), names(raw_score) )
      myres[idx] <- as.numeric( raw_score[idx] )
      names( myres ) <- NULL
    }
    
    
    ###2.connectome
    if (  LR.method == 'connectome'   ){
      iserror <-tryCatch({
        suppressMessages(
          suppressWarnings(
            liana_res <- liana::liana_wrap( sce_sub,
                                            idents_col = "celltype",
                                            method = c( "connectome") ,
                                            resource = resource,
                                            min_cells = min.cell,
                                            expr_prop = min.prob,
                                            assay = 'logcounts',
                                            assay.type= 'logcounts',
                                            parallelize =T,  workers = liana_threads,verbose = F
            )
          )
        )
      },error = function(e){
        NULL
      }
      )
      #
      if ( "NULL" %in% class( iserror ) ){  stop( simpleError( paste0( "Failed to evaluate the LR score for the -- ", x , " -- sample using the -- ", LR.method , " -- algorithm. Consider reducing the min.cell, min.exp, and min.prob thresholds." )  ) )  }
      
      liana_res <- iserror
      liana_res$st <- paste( liana_res$source, liana_res$target , sep = '_'  )
      liana_res$lr <- paste( liana_res$ligand, liana_res$receptor , sep = '_'  )
      liana_res$CCC.ID <- paste( liana_res$st , liana_res$lr , sep = '.' )
      #
      raw_score <- as.numeric( liana_res$weight_sc )
      names(raw_score) <- liana_res$CCC.ID
      
      idx <- intersect(names(myres), names(raw_score) )
      myres[idx] <- as.numeric( raw_score[idx] )
      names( myres ) <- NULL
    }
    
    
    ###3.iTALK
    if (  LR.method == 'iTALK'   ){
      iserror <-tryCatch({
        suppressMessages(
          suppressWarnings(
            liana_res <- liana::liana_wrap( sce_sub,
                                            idents_col = "celltype",
                                            method = c( "logfc") ,
                                            resource = resource,
                                            min_cells = min.cell,
                                            expr_prop = min.prob,
                                            assay = 'logcounts',
                                            assay.type= 'logcounts',
                                            parallelize =T,  workers = liana_threads, verbose = F
            )
          )
        )
      },error = function(e){
        NULL
      }
      )
      #
      if ( "NULL" %in% class( iserror ) ){  stop( simpleError( paste0( "Failed to evaluate the LR score for the -- ", x , " -- sample using the -- ", LR.method , " -- algorithm. Consider reducing the min.cell, min.exp, and min.prob thresholds." )  ) )  }
      
      liana_res <- iserror
      liana_res$st <- paste( liana_res$source, liana_res$target , sep = '_'  )
      liana_res$lr <- paste( liana_res$ligand, liana_res$receptor , sep = '_'  )
      liana_res$CCC.ID <- paste( liana_res$st , liana_res$lr , sep = '.' )
      #
      raw_score <- as.numeric( liana_res$logfc_comb )
      names(raw_score) <- liana_res$CCC.ID
      
      idx <- intersect(names(myres), names(raw_score) )
      myres[idx] <- as.numeric( raw_score[idx] )
      names( myres ) <- NULL
    }
    
    
    ###4.NATMI
    if (  LR.method == 'NATMI'   ){
      iserror <-tryCatch({
        suppressMessages(
          suppressWarnings(
            liana_res <- liana::liana_wrap( sce_sub,
                                            idents_col = "celltype",
                                            method = c( "natmi") ,
                                            resource = resource,
                                            min_cells = min.cell,
                                            expr_prop = min.prob,
                                            assay = 'logcounts',
                                            assay.type= 'logcounts',
                                            parallelize =T,  workers = liana_threads , verbose = F
            )
          )
        )
      },error = function(e){
        NULL
      }
      )
      #
      if ( "NULL" %in% class( iserror ) ){  stop( simpleError( paste0( "Failed to evaluate the LR score for the -- ", x , " -- sample using the -- ", LR.method , " -- algorithm. Consider reducing the min.cell, min.exp, and min.prob thresholds." )  ) )  }
      
      liana_res <- iserror
      liana_res$st <- paste( liana_res$source, liana_res$target , sep = '_'  )
      liana_res$lr <- paste( liana_res$ligand, liana_res$receptor , sep = '_'  )
      liana_res$CCC.ID <- paste( liana_res$st , liana_res$lr , sep = '.' )
      
      #
      raw_score <- as.numeric( liana_res$prod_weight)
      names(raw_score) <- liana_res$CCC.ID
      
      idx <- intersect(names(myres), names(raw_score) )
      myres[idx] <- as.numeric( raw_score[idx] )
      names( myres ) <- NULL
      
    }
    
    
    ###5.CytoTalk
    if (  LR.method == 'CytoTalk'   ){
      iserror <-tryCatch({
        suppressMessages(
          suppressWarnings(
            liana_res <- liana::liana_wrap( sce_sub,
                                            idents_col = "celltype",
                                            method = c( "cytotalk") ,
                                            resource = resource,
                                            min_cells = min.cell,
                                            expr_prop = min.prob,
                                            assay = 'logcounts',
                                            assay.type= 'logcounts',
                                            parallelize = T,  workers = liana_threads, verbose = F
            )
          )
        )
      },error = function(e){
        NULL
      }
      )
      #
      if ( "NULL" %in% class( iserror ) ){  stop( simpleError( paste0( "Failed to evaluate the LR score for the -- ", x , " -- sample using the -- ", LR.method , " -- algorithm. Consider reducing the min.cell, min.exp, and min.prob thresholds." )  ) )  }
      
      liana_res <- iserror
      liana_res$st <- paste( liana_res$source, liana_res$target , sep = '_'  )
      liana_res$lr <- paste( liana_res$ligand, liana_res$receptor , sep = '_'  )
      liana_res$CCC.ID <- paste( liana_res$st , liana_res$lr , sep = '.' )
      
      #
      raw_score <- as.numeric( liana_res$crosstalk_score )
      names(raw_score) <- liana_res$CCC.ID
      
      idx <- intersect(names(myres), names(raw_score) )
      myres[idx] <- as.numeric( raw_score[idx] )
      names( myres ) <- NULL
    }
    
    
    ###6.cellchat
    if (  LR.method == 'cellchat'   ){
      
      iserror <-tryCatch({
        suppressMessages(
          suppressWarnings(
            #
            liana_res <- liana::liana_wrap( sce_sub,
                                            idents_col = "celltype",
                                            method = c( "call_cellchat") ,
                                            resource = resource,
                                            min_cells = min.cell,
                                            expr_prop = min.prob,
                                            assay = 'logcounts',
                                            assay.type= 'logcounts',
                                            parallelize = F,  workers = liana_threads,verbose = F,
                                            cellchat.params = list(  organism = LR.species ,
                                                                     de_thresh = 2 ,
                                                                     nboot = 500 ,
                                                                     ligand.pvalues = 2 ,
                                                                     receptor.pvalues = 2
                                            )
            )
            #
          )
        )
      },error = function(e){
        NULL
      }
      )
      #
      if ( "NULL" %in% class( iserror ) ){  stop( simpleError( paste0( "Failed to evaluate the LR score for the -- ", x , " -- sample using the -- ", LR.method , " -- algorithm. Consider reducing the min.cell, min.exp, and min.prob thresholds." )  ) )  }
      
      liana_res <- iserror
      liana_res$st <- paste( liana_res$source, liana_res$target , sep = '_'  )
      liana_res$lr <- paste( liana_res$ligand, liana_res$receptor , sep = '_'  )
      liana_res$CCC.ID <- paste( liana_res$st , liana_res$lr , sep = '.' )
      
      #
      raw_score <- as.numeric( liana_res$prob )
      names(raw_score) <- liana_res$CCC.ID
      
      idx <- intersect(names(myres), names(raw_score) )
      myres[idx] <- as.numeric( raw_score[idx] )
      names( myres ) <- NULL
      
    }
    
    
    ###7.cellphoneDB
    if (  LR.method == 'cellphoneDB'   ){
      
      iserror <-tryCatch({
        suppressMessages(
          suppressWarnings(
            #
            liana_res <- liana::liana_wrap( sce_sub,
                                            idents_col = "celltype",
                                            method = c( "cellphonedb") ,
                                            resource = resource,
                                            min_cells = min.cell,
                                            expr_prop = min.prob,
                                            assay = 'logcounts',
                                            assay.type= 'logcounts',
                                            parallelize = F,  workers = liana_threads, verbose = F,
                                            cellphonedb.params = list(  score_col = 'LRscore' , parallelize = F , verbose = F  )
            )
            #
          )
        )
      },error = function(e){
        NULL
      }
      )
      #
      if ( "NULL" %in% class( iserror ) ){  stop( simpleError( paste0( "Failed to evaluate the LR score for the -- ", x , " -- sample using the -- ", LR.method , " -- algorithm. Consider reducing the min.cell, min.exp, and min.prob thresholds." )  ) )  }
      
      liana_res <- iserror
      liana_res$st <- paste( liana_res$source, liana_res$target , sep = '_'  )
      liana_res$lr <- paste( liana_res$ligand, liana_res$receptor , sep = '_'  )
      liana_res$CCC.ID <- paste( liana_res$st , liana_res$lr , sep = '.' )
      
      #
      raw_score <- as.numeric( liana_res$lr.mean )
      names(raw_score) <- liana_res$CCC.ID
      
      idx <- intersect(names(myres), names(raw_score) )
      myres[idx] <- as.numeric( raw_score[idx] )
      names( myres ) <- NULL
      
    }
    
    ############
    return( as.numeric(myres ) )
    
  } , pb = pb ) %>%  transpose() %>% as.data.table() %>%  transpose() %>%  setDF()
  
  #########################################################
  colnames(LRscore) <- samples
  rownames(LRscore) <- all_group$CCC.ID
  #
  return(  list( CCC.info = all_group , LRscore = LRscore ,  LR.ref = LR.ref  )  )
  
}


