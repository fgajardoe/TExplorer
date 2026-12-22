source("lib/TEcorrelations.R")
source("lib/base-complement.R")
library(GenomicFeatures)
library(reshape2)

txdb=loadDb("data/TxDb_allgenes")
allTxNames=transcripts(txdb)$tx_name %>% unique

DEfile="hypoxiaCtrl-DEgenes-result-2.w-transcript-id.tab"
de=read.table(DEfile)
colnames(de)=c("transcriptName","geneName","logFC","logCPM","F","PValue","FDR")
rownames(de)=de$transcriptName
DElogFC=de$logFC
names(DElogFC)=rownames(de)
DElogFC.binary=ifelse(DElogFC > 0,1,0)
names(DElogFC.binary)=names(DElogFC)
DElogFC=DElogFC.binary



load("TEtable.upstream-regions.flank-1000bp.RData")
m= TEabundanceTable %>% filter(teOrientation=="antisense") %>% count(TEsuperfam,tx_name) %>% complete(TEsuperfam,tx_name=allTxNames,fill=list(n=0)) %>% dcast(tx_name~TEsuperfam,value.var="n",fill=0) %>% tibble
TEabundanceMatrix.binary=lapply(m, function(x) if(is.numeric(x)){ifelse(x>=1, 1, 0)}else{x} ) %>% as_tibble
corrTable.raw=getJaccardForVector(TEabundanceMatrix.binary,DElogFC,cores=4)
