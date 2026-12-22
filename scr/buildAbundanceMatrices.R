library(GenomicFeatures)
library(tidyverse)
library(reshape2)

source("lib/TEabundance.R")
source("lib/base-complement.R")

## COMMAND-LINE ARGUMENTS ##

args = commandArgs(trailingOnly=TRUE)

# sense/antisense or any insertion

TEtable=loadRData(as.character(args[1]))
txdb=loadDb(as.character(args[2]))
whichTEs=as.character(args[3])
outfile=as.character(args[4])

if(whichTEs!="any"){
	TEtable=TEtable %>% filter(teOrientation==whichTEs)
}

TEabundanceMatrix=table2TEabundanceMatrix(TEtable,txdb)
save(TEabundanceMatrix,file=outfile)
rm(TEabundanceMatrix)
gc()

