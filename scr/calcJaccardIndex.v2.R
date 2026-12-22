library(tidyverse)
library(GenomicFeatures)
library(reshape2)

source("lib/TEabundance.R")
source("lib/TEcorrelations.R")
source("lib/base-complement.R")

# input
args = commandArgs(trailingOnly=TRUE)
tableFile=args[1]
lstFile=as.character(args[2])
txdb=loadDb(args[3])

# params
TEorientationAware=args[4]
summarizingLevel=args[5]
TEordersToKeep=strsplit(as.character(args[6]),",") %>% unlist
label=as.character(args[7])
universe=as.character(args[8])

# threads and output
cores=as.numeric(args[9])

outfile=args[10]



# Load results for DE analysis and make them binary
txsLst=read.table(lstFile) %>% pull(V1)

if(universe=="all"){
	txs=transcripts(txdb)$tx_name %>% unique
}else{
	txs=read.table(as.character(universe)) %>% pull(V1) %>% unique
}
txs.v=rep(0,length(txs))
summary(txs.v)
names(txs.v)=txs
txs.v[txsLst]=1
summary(txs.v)


# Build binary matrix from TEtable
TEtable=loadRData(tableFile)
if(!any(TEorientationAware)){
	TEabundanceMatrix=table2TEabundanceMatrix(TEtable,txdb,summarizingLevel=summarizingLevel,TEordersToKeep=TEordersToKeep)
	TEabundanceMatrix.binary=lapply(TEabundanceMatrix, function(x) if(is.numeric(x)){ifelse(x>=1, 1, 0)}else{x} ) %>% as_tibble

	# Calculate Jaccard Indexes
	print("calculating Jaccard indexes for both sense and antisense insertions together")
	j=getJaccardForVector(TEabundanceMatrix.binary,txs.v,cores=cores)
	TEtable$jaccardIndex=j[TEtable$TEfam]

}else{
	TEtable.sense=TEtable %>% filter(teOrientation=="sense")
	TEabundanceMatrix=table2TEabundanceMatrix(TEtable.sense,txdb,summarizingLevel=summarizingLevel,TEordersToKeep=TEordersToKeep)
	TEabundanceMatrix.binary=lapply(TEabundanceMatrix, function(x) if(is.numeric(x)){ifelse(x>=1, 1, 0)}else{x} ) %>% as_tibble

	# Calculating Jaccard Indexes for sense insertions
	print("calculating Jaccard indexes for sense insertions")
	j=getJaccardForVector(TEabundanceMatrix.binary,txs.v,cores=cores)
	TEtable.sense$jaccardIndex=j[TEtable.sense$TEfam]

	rm(TEabundanceMatrix.binary, TEabundanceMatrix, j)
	gc()


	TEtable.antisense=TEtable %>% filter(teOrientation=="antisense")
	TEabundanceMatrix=table2TEabundanceMatrix(TEtable.antisense,txdb,summarizingLevel=summarizingLevel,TEordersToKeep=TEordersToKeep)
	TEabundanceMatrix.binary=lapply(TEabundanceMatrix, function(x) if(is.numeric(x)){ifelse(x>=1, 1, 0)}else{x} ) %>% as_tibble

	# Calculating Jaccard Indexes for antisense insertions
	print("calculating Jaccard indexes for antisense insertions")
	j=getJaccardForVector(TEabundanceMatrix.binary,txs.v,cores=cores)
	TEtable.antisense$jaccardIndex=j[TEtable.antisense$TEfam]

	rm(TEabundanceMatrix.binary, TEabundanceMatrix, j)
	gc()

	TEtable=rbind(TEtable.sense,TEtable.antisense)
}

TEtable$OriginOfTxsLstForJaccard=label

save(TEtable,file=outfile)

