# multiCCC
`multiCCC` is an R package designed to test the association between cell–cell communication (CCC) and phenotypes across multiple contexts.

<p align="center">
  <img width="500"  src="https://github.com/cwbLab/multiCCC/blob/main/data/pipeline.png">
</p>


## Install
    devtools::install_github("cwbLab/multiCCC")


## Quick Start
`multiCCC` currently supports scRNA-seq data from both human and mouse. 
Recommended input: 

 (1) A library-size-normalized expression matrix in which the total library size is consistent across individual cells, such as CPM or TPM.
 
 (2) A metadata matrix should contain at least three columns: a sample ID column, a cell type column, and a grouping information column. The row names of the metadata matrix should correspond to those of the expression matrix.

### 1. Evaluate cell–cell communication scores (LRscore)
	
	library(multiCCC)
	data( "CCC.test.data" )
	
	LRscore <- scoreLR( exp = t( CCC.test.data$exp ) ,
					  meta.data = CCC.test.data$meta ,
					  LR.species = 'human' ,
					  sample = 'orig.ident' ,
					  celltype = 'celltype' )

### 2. Assess the relationship between cell–cell communication events and phenotypes
Note: The multiCCC function supports the simultaneous use of the binary.params, anova.column, glm.column, and time.course.params parameters, and analyses will be performed automatically for each application scenario.

	ccc.binary <- multiCCC( data = LRscore , binary.params = list( group = 'Group' , g1 = 'O' , g2 = 'Y'  ) )
	ccc.anova <- multiCCC( data = LRscore , anova.column = 'batch' )
	ccc.glm <- multiCCC( data = LRscore , glm.column = 'weight' )
	ccc.time <- multiCCC( data = LRscore , time.course.params = list( time  = 'time' , replicate  = 'replicate'  ) )
	
	#One-step execution for all scenarios
	ccc.all <- multiCCC( data = LRscore , 
                     binary.params = list( group = 'Group' , g1 = 'O' , g2 = 'Y'  ),
                     anova.column = 'batch',
                     glm.column = 'weight',
                     time.course.params = list( time  = 'time' , replicate  = 'replicate'  )
                     )
	

### 3. Filter CCC events based on marker genes
Note: The filterCCC function simultaneously applies filtering to all analysis results, without requiring separate filtering for different application scenarios.

	filter.binary <- filterCCC(ccc.binary)
	filter.anova <- filterCCC(ccc.anova)
	filter.glm <- filterCCC(ccc.glm )
	filter.time <- filterCCC(ccc.time)
	
	#One-step execution for all scenarios
	filter.all <- filterCCC(ccc.all)
	

### 4. Visualize

#### 4.1 Circos plot
	plot_circos( res = filter.binary$binary.res , p.threshold = 1 ,LR =T  )

<p align="center">
  <img width="200"  src="https://github.com/cwbLab/multiCCC/blob/main/data/test_circos.png">
</p>

#### 4.2 Heatmap plot
	plot_heatmap_cell( res = filter.binary$binary.res , 
					   max.group = "O" , merge = F ,trend = "Up",
					   p.threshold = 1 ,x.title = 8, y.title = 8 )
	plot_heatmap_cell( res = filter.binary$binary.res , 
					   max.group = "O" , merge = F ,trend = "Down",
					   p.threshold = 1 ,x.title = 8, y.title = 8)

<p align="center">
  <img width="500"  src="https://github.com/cwbLab/multiCCC/blob/main/data/test_heatmap_cell.png">
</p>


	plot_heatmap_lr( res = filter.binary$binary.res , 
					 max.group = "O" , merge = T , 
					 p.threshold = 1 ,aspect.ratio = 0.6 )
<p align="center">
  <img width="300"  src="https://github.com/cwbLab/multiCCC/blob/main/data/test_heatmap_lr.png">
</p>


#### 4.3 Network plot
	plot_network( res = filter.binary$binary.res , p.threshold = 1 , merge = F ,
				  node.fill = "#FFFF3E",link.color = c("#E61A33", "#1AB2FF"),
				  link.alpha = 0.5 )
<p align="center">
  <img width="400"  src="https://github.com/cwbLab/multiCCC/blob/main/data/test_network.png">
</p>

#### 4.4 Dot plot
	plot_dot( res = filter.anova$anova.res ,
          threshold =  1 ,strip.text = 12 ,dot.max = 7 , legend.position = "right",
          x.text = 12,y.text = 12 )
<p align="center">
  <img width="500"  src="https://github.com/cwbLab/multiCCC/blob/main/data/test_dot.png">
</p>

#### 4.5 Line plot
	ccc.glm <- multiCCC( data = LRscore , glm.column = 'time' )
	filter.glm <- filterCCC(ccc.glm ,ligand.filter = NULL,receptor.filter = NULL )
	plot_line( res = filter.glm$glm.res,
			   CCC.ID = "cell3_cell2.THBS1_CD47" , p.adj = F )
<p align="center">
  <img width="200"  src="https://github.com/cwbLab/multiCCC/blob/main/data/test_line.png">
</p>

#### 4.6 Rank plot
	plot_rank(res = filter.binary$binary.res, padj.threshold = 1 )
<p align="center">
  <img width="200"  src="https://github.com/cwbLab/multiCCC/blob/main/data/test_rank.png">
</p>



## Comparison of Computational Efficiency

The computationally intensive step was the initial evaluation of cell–cell communication (CCC) strength using the `scoreLR` function. We evaluated the runtime and peak memory usage of eight algorithms across two datasets.

All benchmarks were performed on a server equipped with DDR5 5600 MHz memory and two AMD EPYC 9224 CPUs (base clock speed: 2.5 GHz). All methods were configured to use 30 threads. Runtime and peak memory usage were measured using the `time -v` command on Ubuntu, with each algorithm benchmarked 10 times.

Detailed evaluation results are presented below:

(1) Dataset 1

Total number of cells: ~120,000

Number of samples: 20

Number of cell types: 10

|Method            | Mean Runtime (Minute)| Mean Peak Memory (MB)|
|:-----------------|---------------------:|---------------------:|
|CCI               |              1.880633|              42.04570|
|cellchat          |              5.737300|              42.25234|
|SingleCellSignalR |              7.843617|              42.38398|
|CytoTalk          |              8.109850|              42.21719|
|NATMI             |              8.552267|              41.86094|
|connectome        |              8.622767|              42.10234|
|iTALK             |              9.259400|              41.79258|
|cellphoneDB       |             54.308617|              41.83945|


(2) Dataset 2

Total number of cells: ~250,000

Number of samples: 64

Number of cell types: 10

|Method            | Mean Runtime (Minute)| Mean Peak Memory (MB)|
|:-----------------|---------------------:|---------------------:|
|CCI               |              9.062533|              4900.904|
|cellchat          |              9.521667|              4901.298|
|iTALK             |             15.304667|              4896.283|
|NATMI             |             15.463767|              4899.215|
|connectome        |             15.465867|              4890.901|
|CytoTalk          |             16.612100|              4900.811|
|SingleCellSignalR |             23.226000|              4899.579|
|cellphoneDB       |            128.108167|              4900.435|



Performance evaluation:
<p align="center">
  <img width="800"  src="https://github.com/cwbLab/multiCCC/blob/main/data/test_evaluation.png">
</p>


Overall, **CCI (compareCCI) achieved the shortest runtime, whereas CellPhoneDB required the longest runtime.** No substantial differences in peak memory usage were observed among the methods. These results are provided for reference only, as computational performance may vary depending on hardware and software configurations.



## Contact
For any technical questions, please contact Wenbo Chen (wenbo_chen@bjmu.edu.cn).
