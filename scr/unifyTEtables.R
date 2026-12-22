library(tidyverse)
source("lib/base-complement.R")
args = commandArgs(trailingOnly=TRUE)
args.files=args[2:length(args)]
outPrefix=as.character(args[1])

tibbles=vector(mode="list",length=length(args.files))
names(tibbles)=args.files
for(file in args.files){
	t=loadRData(file)
	tibbles[[file]]=t
}
u=do.call("rbind",tibbles)
save(u,file=paste0(outPrefix,".UnifiedTEtable.RData"))
