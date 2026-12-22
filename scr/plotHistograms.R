library(tidyverse)
load("UnifiedTEtable.RData")
args = commandArgs(trailingOnly=TRUE)
outprefix=args[1]


p.upstream.sense.UpRegulated=u %>% filter(teInsertionRegion=="upstream",teOrientation=="sense",OriginOfTxsLstForJaccard=="UpRegulated") %>% ggplot(aes(x=jaccardIndex))+geom_histogram()+ggtitle("upstream sense UpRegulated")+ylim(0,8000)+xlim(0,0.0225)
p.upstream.sense.DownRegulated=u %>% filter(teInsertionRegion=="upstream",teOrientation=="sense",OriginOfTxsLstForJaccard=="DownRegulated") %>% ggplot(aes(x=jaccardIndex))+geom_histogram()+ggtitle("upstream sense DownRegulated")+ylim(0,8000)+xlim(0,0.0225)
p.upstream.antisense.UpRegulated=u %>% filter(teInsertionRegion=="upstream",teOrientation=="antisense",OriginOfTxsLstForJaccard=="UpRegulated") %>% ggplot(aes(x=jaccardIndex))+geom_histogram()+ggtitle("upstream antisense UpRegulated")+ylim(0,8000)+xlim(0,0.0225)
p.upstream.antisense.DownRegulated=u %>% filter(teInsertionRegion=="upstream",teOrientation=="antisense",OriginOfTxsLstForJaccard=="DownRegulated") %>% ggplot(aes(x=jaccardIndex))+geom_histogram()+ggtitle("upstream antisense DownRegulated")+ylim(0,8000)+xlim(0,0.0225)
p.downstream.sense.UpRegulated=u %>% filter(teInsertionRegion=="downstream",teOrientation=="sense",OriginOfTxsLstForJaccard=="UpRegulated") %>% ggplot(aes(x=jaccardIndex))+geom_histogram()+ggtitle("downstream sense UpRegulated")+ylim(0,8000)+xlim(0,0.0225)
p.downstream.sense.DownRegulated=u %>% filter(teInsertionRegion=="downstream",teOrientation=="sense",OriginOfTxsLstForJaccard=="DownRegulated") %>% ggplot(aes(x=jaccardIndex))+geom_histogram()+ggtitle("downstream sense DownRegulated")+ylim(0,8000)+xlim(0,0.0225)
p.downstream.antisense.UpRegulated=u %>% filter(teInsertionRegion=="downstream",teOrientation=="antisense",OriginOfTxsLstForJaccard=="UpRegulated") %>% ggplot(aes(x=jaccardIndex))+geom_histogram()+ggtitle("downstream antisense UpRegulated")+ylim(0,8000)+xlim(0,0.0225)
p.downstream.antisense.DownRegulated=u %>% filter(teInsertionRegion=="downstream",teOrientation=="antisense",OriginOfTxsLstForJaccard=="DownRegulated") %>% ggplot(aes(x=jaccardIndex))+geom_histogram()+ggtitle("downstream antisense DownRegulated")+ylim(0,8000)+xlim(0,0.0225)

library(grid)
library(gridExtra)
pdf(paste0(outprefix,".jaccardHistograms.pdf"),width=14,height=4)
grid.arrange(p.upstream.sense.UpRegulated,p.upstream.sense.DownRegulated,p.upstream.antisense.UpRegulated,p.upstream.antisense.DownRegulated,p.downstream.sense.UpRegulated,p.downstream.sense.DownRegulated,p.downstream.antisense.UpRegulated,p.downstream.antisense.DownRegulated,ncol=4)
dev.off()
