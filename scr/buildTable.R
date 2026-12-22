library(GenomicFeatures)
library(tidyverse)

source("lib/TEabundance.R")
source("lib/base-complement.R")

## COMMAND-LINE ARGUMENTS ##

usage="Rscript buildTable.R <TxDBfile> <RepeatsGRange.RData> <onlyConsiderOverlappingTEs: T|F> <whichTEinsertions: sense|antisense|any> <whichRegions> <flankSize> <numThreads>"

args = commandArgs(trailingOnly=TRUE)

# TxDB
txdbFile=args[1]
txdb=loadDb(txdbFile)

# RMGR
RMGR=args[2]
rm.gr=loadRData(RMGR)



# regions are either of: transcripts, exons,introns,upstream,downstream
whichRegions=as.character(args[3])
flankSizeStr=as.character(args[4])

# Number of Cores
core=as.numeric(args[5])

# Output filename
outfile=args[6]

## END ARGUMENTS ##

## MAIN ##

if(whichRegions=="transcripts"){
	flankSize=as.numeric(flankSizeStr)
	txs=transcripts(txdb,use.names=T)
}
if(whichRegions=="exons"){
	flankSize=as.numeric(flankSizeStr)
	txs=exonsBy(txdb,by="tx",use.names=T) %>% unlist
}
if(whichRegions=="introns"){
	flankSize=as.numeric(flankSizeStr)
	txs=intronsByTranscript(txdb,use.name=T) %>% unlist
}
if(whichRegions=="upstream"){
	flankSize=as.numeric(flankSizeStr)
	txs=transcripts(txdb,use.names=T)
	txs=flank(txs,flankSize,start=TRUE)
}
if(whichRegions=="downstream"){
	flankSize=as.numeric(flankSizeStr)
	txs=transcripts(txdb,use.names=T)
	txs=flank(txs,flankSize,start=FALSE)
}
if(whichRegions=="promoters"){
	flankSize=strsplit(as.character(flankSizeStr),"_") %>% unlist

	if(length(flankSize)!=2){
		error("For promoters regions, flank parameter must be a underscore separated list of length 2. The first number corresponds to the size of the region upstream the TSS; and the second number corresponds to the size of the region downstream of the TSS")
	}

	upFlank=as.numeric(flankSize[1])
	downFlank=as.numeric(flankSize[2])

	txs=transcripts(txdb,use.names=T)
	txs=promoters(txs, upstream=upFlank, downstream=downFlank, use.names=TRUE)
}
tags=list(teInsertionRegion=whichRegions,flankSizeRegion=flankSizeStr)
TEabundanceTable=calcTEtable(rm.gr,txs,additionalTags=tags,ignore.strand=T,cores=core)
save(TEabundanceTable,file=as.character(outfile))

