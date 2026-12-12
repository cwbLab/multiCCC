do_rank <- function(
    res, data.used = 'filtered.result',fill = 'p.adj', threshold =  0.05 ,
    ligand = NULL, receptor = NULL, sender = NULL, receiver = NULL ,CCC.ID = NULL,
    title = NULL,plot.title = 14,
    stat.by = NULL , reverse = F,
    line.size , line.color, dot.size ,  dot.color,
    label , label.format ,
    label.color , label.size,segment.colour , segment.size
){
  #
  suppressMessages({
    library( ggplot2 )
    library( dplyr  )
    library( data.table )
    library( stringr )
    library( reshape2  )
    library( sjPlot  )
    library( aplot )
    library( plotthis )
  })
  
  #
  ccc.res <- res
  if(  data.used == 'filtered.result'  ){  ccc.res$result <- ccc.res$filtered.result  }
  ccc.res$result <- ccc.res$result[ !is.na( ccc.res$result$p ) , ]
  
  #filter1
  filter_res1 <- ccc.res$result
  if ( fill == 'p'  ){
    filter_res1 <- filter_res1[ filter_res1$p <  threshold , ]
  }else{
    filter_res1 <- filter_res1[ filter_res1$p.adj <  threshold , ]
  }
  
  #filter2
  filter_res2 <- ccc.res$parameters$data$CCC.info
  if( !is.null(ligand) ){  filter_res2 <- filter_res2[   filter_res2$ligand %in% ligand ,  ]    }
  if( !is.null(receptor) ){  filter_res2 <- filter_res2[   filter_res2$receptor %in% receptor ,  ]    }
  if( !is.null(sender) ){  filter_res2 <- filter_res2[   filter_res2$source %in% sender ,  ]   }
  if( !is.null(receiver) ){  filter_res2 <- filter_res2[   filter_res2$target %in% receiver ,  ]    }
  if( !is.null(CCC.ID) ){  filter_res2 <- filter_res2[   filter_res2$CCC.ID %in% CCC.ID ,  ]    }
  
  #final data
  final_res <- filter_res1[ filter_res1$CCC.ID %in% filter_res2$CCC.ID  ,  ]
  if( nrow( final_res ) == 0  ){ stop(simpleError( 'No data were retained. Please adjust the filtering thresholds.' )  )    }
  
  #
  if( is.null(title ) ){ 
    max.group <- ccc.res[["parameters"]][["g1"]]
    title =  paste0( max.group , ' vs Others'  ) 
  }
  
  #
  if( stat.by %in% c(  'CCC.ID' , "source" , "target" , "ligand" , "receptor" , "st" , "lr" ) ){
    plot_data <- table( final_res[ , stat.by  ]  ) %>% as.data.frame()
  }else if(  stat.by %in% c( "LRwFC" , "log2FC" , "p" , "p.adj"  ) ){
    plot_data <- final_res[ , c( 'CCC.ID' , stat.by  ) ] %>% as.data.frame()
  }
  colnames(plot_data) <- c(  'a1' , 'a2' )
  
  #
  if(  stat.by %in% c(  'CCC.ID' , "source" , "target" , "ligand" , "receptor" , "st" , "lr" )  ){
    plot_data$label <- plot_data$a1
  }else{
    final_res$st <- paste( final_res$source, final_res$target , sep =  rawToChar(as.raw(c(0xE2, 0x86, 0x92)))  )
    final_res$CCC.ID <- paste( final_res$st, final_res$lr , sep = ' : '  )
    plot_data$label <- final_res[ , label.format ]
  }
  
  #
  plot_data <- plot_data[  order( plot_data$a2 , decreasing = reverse )  , ]
  plot_data$Rank <- 1:nrow( plot_data )
  
  #
  if(  stat.by %in% c( "LRwFC" , "log2FC" , "p" , "p.adj"  )  ){
    xlab = stat.by
  }else{
    xlab = 'Frequency'
  }
  
  #
  p1 <- ggplot( plot_data ,aes(x=a2, y=Rank)) +
    geom_line( size = line.size , color = line.color ) +
    geom_point( size = dot.size  , color = dot.color ) +
    labs( x = xlab , title = title  ) + theme_bw() + 
    theme( plot.title = element_text( size = plot.title , hjust = 0.5  )   )
  
  #label
  if(  is.numeric( label )  ){
    label <- min(  round( label , 0 ) , nrow(plot_data)   )
    label <- tail(  plot_data$a1 , label )
  }
  p2 <- p1 + ggrepel::geom_text_repel( data =  plot_data[ plot_data$a1 %in% label , ] , 
                                       mapping =  aes(label = label ) ,
                                       color = label.color ,size = label.size,
                                       segment.colour = segment.colour, 
                                       segment.size=segment.size
                                       ,force = 2 , show.legend = F ,
                                       min.segment.length = 1 
  )
  
  print( p2 )
  return( p2 )
  #
}


#' Rank plot
#' 
#' @description
#' Plot a rank curve for the results of a binary variable.
#'
#' @param res The object returned by the filterCCC function.
#' @param data.used The data used for plotting. Options are result or filtered.result.
#' @param padj.threshold The threshold for p.adj.
#' @param p.threshold Similar to padj.threshold, this parameter specifies the p-value threshold. When provided, padj.threshold will be ignored.
#' @param stat.by Ranking strategy:
#' 
#' 1. When one of the following variables is provided: "CCC.ID", "source", "target", "ligand", "receptor", "st", or "lr", the occurrence frequency of each element is first calculated, and ranks are then assigned based on these frequencies.
#' 
#' 2. When one of the following variables is provided: "LRwFC", "log2FC", "p", or "p.adj", ranks are assigned directly based on the values of the specified variable.
#' @param reverse Default: FALSE. Larger values receive higher ranks.
#' @param line.size Width of the line.
#' @param line.color Color of the line.
#' @param dot.size Size of the dots.
#' @param dot.color Color of the dots.
#' @param label Labels to display:
#' 
#' 1. If an integer is provided, labels are displayed for the top n points.
#' 
#' 2. A character vector can be provided to specify the labels to display, corresponding to the values of stat.by. However, when stat.by is set to "LRwFC", "log2FC", "p", or "p.adj", only CCC.ID vector can be provided to select the labels to display.
#' @param label.format Label display format. Options include CCC.ID, st, or lr. This parameter is only applicable when `stat.by` is set to "LRwFC", "log2FC", "p", or "p.adj".
#' @param label.color Color of the label.
#' @param label.size Size of the label border.
#' @param segment.color Color of the segment.
#' @param segment.size Width of the segment.
#' @param ligand Character vector for filtering CCC.
#' @param receptor Character vector for filtering CCC.
#' @param sender Character vector for filtering CCC.
#' @param receiver Character vector for filtering CCC.
#' @param CCC.ID Character vector for filtering CCC.
#' @param title Plot title.
#' @param plot.title The font size of the plot title.
#'
#' @returns
#' A ggplot2 object.
#' 
#' @export
#'
#' @examples
#' data( "CCC.test.data" )
#'
#' #1.scoreLR
#' LRscore <- scoreLR( exp = t( CCC.test.data$exp ) ,
#'                  meta.data = CCC.test.data$meta ,
#'                  LR.species = 'human' ,
#'                  sample = 'orig.ident' ,
#'                  celltype = 'celltype' )
#'
#' #2.multiCCC
#' ccc.binary <- multiCCC( data = LRscore , binary.params = list( group = 'Group' , g1 = 'O' , g2 = 'Y'  ) )
#'
#' #3.filterCCC
#' filter.binary <- filterCCC(ccc.binary)
#' 
#' #4.rank
#' plot_rank(res = filter.binary$binary.res, padj.threshold = 1 )
#' 
#' 
plot_rank <- function(
    res, data.used = 'filtered.result',padj.threshold =  0.05 , p.threshold =  NULL,
    stat.by = 'LRwFC' , reverse = F,
    line.size = 1, line.color = '#F39B7F' , 
    dot.size = 2, dot.color = '#E64B35',
    label = 5 , label.format = 'CCC.ID' ,
    label.color = 'black', label.size = 3,
    segment.color = '#8491B4' , segment.size = 1,
    ligand = NULL, receptor = NULL, sender = NULL, receiver = NULL ,CCC.ID = NULL,
    title = NULL, plot.title = 14
){
  #
  #
  fill = 'p.adj' ; threshold = padj.threshold
  if( !is.null( p.threshold  )  ){   fill = 'p' ; threshold = p.threshold    }
  
  #
  p <- do_rank(
    res = res, data.used = data.used, fill = fill, threshold =  threshold ,
    ligand = ligand, receptor = receptor, sender = sender, receiver = receiver ,CCC.ID = CCC.ID,
    title = title ,plot.title = plot.title,
    stat.by =  stat.by , reverse = reverse,
    line.size  = line.size , line.color =line.color, dot.size = dot.size,  dot.color = dot.color,
    label  = label , label.format = label.format ,
    label.color = label.color , label.size = label.size ,
    segment.colour = segment.color , segment.size = segment.size
    
  )
  
  return(p)
}
