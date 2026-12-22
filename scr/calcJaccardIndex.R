library(tidyverse)
library(GenomicFeatures)

source("lib/TEabundance.R")
source("lib/TEcorrelations.R")
source("lib/base-complement.R")

args = commandArgs(trailingOnly=TRUE)
matrixFile=args[1]
DEfile=args[2] #hypoxiaCtrl-DEgenes-result-2.w-transcript-id.tab
TEclassEQfile=args[3]
cores=args[4]
outprefix=args[5]


# Load matrix and make it binary
TEabundanceMatrix=loadRData(matrixFile)
TEabundanceMatrix.binary=lapply(TEabundanceMatrix, function(x) if(is.numeric(x)){ifelse(x>=1, 1, 0)}else{x} ) %>% as_tibble

# Load results for DE analysis and make them binary
de=read.table(DEfile)
colnames(de)=c("transcriptName","geneName","logFC","logCPM","F","PValue","FDR")
rownames(de)=de$transcriptName
DElogFC=de$logFC
names(DElogFC)=rownames(de)

# LogFC binary vectors
DElogFC.binary.evaluatesUpregulation=ifelse(DElogFC > 0,1,0)
DElogFC.binary.evaluatesDownregulation=ifelse(DElogFC < 0,1,0)

names(DElogFC.binary.evaluatesUpregulation)=names(DElogFC)
names(DElogFC.binary.evaluatesDownregulation)=names(DElogFC)

# Calculate Jaccard Indexes
print("calculating Jaccard indexes")
j.upreg=getJaccardForVector(TEabundanceMatrix.binary,DElogFC.binary.evaluatesUpregulation,cores=4)
j.downreg=getJaccardForVector(TEabundanceMatrix.binary,DElogFC.binary.evaluatesDownregulation,cores=4)

j.upreg.tibble=j.upreg %>% .[order(abs(.),decreasing=T)] %>% tibble(TEfam=names(.),jaccardIndex=.,row.names=NULL) 
j.downreg.tibble=j.downreg %>% .[order(abs(.),decreasing=T)] %>% tibble(TEfam=names(.),jaccardIndex=.,row.names=NULL) 

# Get TE classification to complement the table/tibble
TEclassEQ=loadRData(TEclassEQfile)
TEsuperfam.v=TEclassEQ %>% pull(TEsuperfam,TEfam)
TEorder.v=TEclassEQ %>% pull(TEorder,TEfam)
TEorderPerTEsuperfam.v=TEclassEQ %>% pull(TEorder,TEsuperfam)

j.upreg.tibble$TEsuperfam=TEsuperfam.v[j.upreg.tibble$TEfam]
j.upreg.tibble$TEorder=TEorder.v[j.upreg.tibble$TEfam]
j.downreg.tibble$TEsuperfam=TEsuperfam.v[j.downreg.tibble$TEfam]
j.downreg.tibble$TEorder=TEorder.v[j.downreg.tibble$TEfam]

save(j.upreg.tibble,j.downreg.tibble,file=paste(outprefix,".RData",sep=""))

pdf(paste(outprefix,".pdf",sep=""),width=15,height=10)

nTop=50
# Plot tables
j.upreg.tibble.LINE=j.upreg.tibble %>% filter(TEorder=="LINE") %>% head(n=as.numeric(nTop))
j.upreg.tibble.SINE=j.upreg.tibble %>% filter(TEorder=="SINE") %>% head(n=as.numeric(nTop))
j.upreg.tibble.LTR=j.upreg.tibble %>% filter(TEorder=="LTR") %>% head(n=as.numeric(nTop))
j.upreg.tibble.DNA=j.upreg.tibble %>% filter(TEorder=="DNA") %>% head(n=as.numeric(nTop))

j.downreg.tibble.LINE=j.downreg.tibble %>% filter(TEorder=="LINE") %>% head(n=as.numeric(nTop))
j.downreg.tibble.SINE=j.downreg.tibble %>% filter(TEorder=="SINE") %>% head(n=as.numeric(nTop))
j.downreg.tibble.LTR=j.downreg.tibble %>% filter(TEorder=="LTR") %>% head(n=as.numeric(nTop))
j.downreg.tibble.DNA=j.downreg.tibble %>% filter(TEorder=="DNA") %>% head(n=as.numeric(nTop))

dataframeToPDF(j.upreg.tibble.LINE,title=paste("Top ",nTop," LINE families and their Jaccard indexes\nBinary LogFC vector accounts(1) for up-regulated genes",sep=""))
dataframeToPDF(j.upreg.tibble.SINE,title=paste("Top ",nTop," SINE families and their Jaccard indexes\nBinary LogFC vector accounts(1) for up-regulated genes",sep=""))
dataframeToPDF(j.upreg.tibble.LTR,title=paste("Top ",nTop," LTR families and their Jaccard indexes\nBinary LogFC vector accounts(1) for up-regulated genes",sep=""))
dataframeToPDF(j.upreg.tibble.DNA,title=paste("Top ",nTop," DNA families and their Jaccard indexes\nBinary LogFC vector accounts(1) for up-regulated genes",sep=""))
dataframeToPDF(j.downreg.tibble.LINE,title=paste("Top ",nTop," LINE families and their Jaccard indexes\nBinary LogFC vector accounts(1) for down-regulated genes",sep=""))
dataframeToPDF(j.downreg.tibble.SINE,title=paste("Top ",nTop," SINE families and their Jaccard indexes\nBinary LogFC vector accounts(1) for down-regulated genes",sep=""))
dataframeToPDF(j.downreg.tibble.LTR,title=paste("Top ",nTop," LTR families and their Jaccard indexes\nBinary LogFC vector accounts(1) for down-regulated genes",sep=""))
dataframeToPDF(j.downreg.tibble.DNA,title=paste("Top ",nTop," DNA families and their Jaccard indexes\nBinary LogFC vector accounts(1) for down-regulated genes",sep=""))

dev.off()




# Big/raw functions: #############################################




plotQuantiles=function(df.raw){
	s.TEorder.raw=percOverQuantileDF(df.raw,TElevel="TEorder")
	s.TEsuperfam.raw=percOverQuantileDF(df.raw,TElevel="TEsuperfam")


	q75color="purple"

	library(ggplot2)


	# Quantile coloring
	overQuantile=90
	overQuantileStr=paste(as.character(overQuantile),"%",sep="")
	q.over75=quantile(df.raw$jaccardIndex,na.rm=T,probs=seq(0,1,0.05))[overQuantileStr]

	my_hist=corrTable.raw %>% .[order(.,decreasing=T)] %>% hist(breaks=50,plot=F)
	my_color= ifelse (my_hist$breaks >q.over75, q75color, rgb(0.2,0.2,0.2,0.2) )
	plot(my_hist,col=my_color,border=F , xlab="Jaccard coefficient", main="Jaccard coefficient distribution\n (Gene DElogFC and raw TEabundance Matrix)")

	# Quantile list
	isOverQ=rep(FALSE, length(unique(TEclassEQ$TEfam)))
	names(isOverQ)=unique(TEclassEQ$TEfam)
	TEfamsOverQ=df.raw %>% filter(jaccardIndex > q.over75) %>% pull(TEfam)
	isOverQ[TEfamsOverQ]=TRUE
	#save(isOverQ,file=paste("TEfamsOverQuantile.",as.character(overQuantile),".RData",sep=""))

	# Plot Ggplots
	t=s.TEorder.raw %>% as.matrix %>% as.table %>% as.data.frame %>% filter(Var2 != "TElevel", Freq != "NA")
	colnames(t)=c("TEorder","x","percTEfamsOverX")
	t$percTEfamsOverX=as.numeric(t$percTEfamsOverX)
	last_perc.TEorder=getLastPercForTEorder(t)
	p.TEorder=ggplot(t,aes(colour=TEorder,x=x,y=log2(percTEfamsOverX)))+geom_point()+geom_line(aes(group=TEorder))+theme_bw()+xlab("Quantile")+ylab("Log2(Percentage of TE families)")+geom_text(aes(label=ifelse(as.character(x)==last_perc.TEorder[as.character(TEorder)],as.character(TEorder),'')),hjust=-0.2,vjust=0.2)+theme(legend.position = "none")+ylim(0,7)
	p.TEorder
	t.TEorder=t

	t=s.TEsuperfam.raw %>% as.matrix %>% as.table %>% as.data.frame %>% filter(Var2 != "TElevel", Freq != "NA")
	colnames(t)=c("TEsuperfam","x","percTEfamsOverX")
	t$TEorder=TEorderPerTEsuperfam[as.character(t$TEsuperfam)]
	t=t %>% filter(TEorder == "LINE")
	t$percTEfamsOverX=as.numeric(t$percTEfamsOverX)
	last_perc.LINE=getLastPercForTEsuperfam(t)
	p.LINE=ggplot(t,aes(colour=TEsuperfam,x=x,y=log2(percTEfamsOverX)))+geom_point()+geom_line(aes(group=TEsuperfam))+theme_bw()+xlab("Quantile")+ylab("Log2(Percentage of TE families)")+geom_text(aes(label=ifelse(as.character(x)==last_perc.LINE[as.character(TEsuperfam)],as.character(TEsuperfam),'')),hjust=-0.2,vjust=0.2)+theme(legend.position = "none")+ylim(0,7)
	p.LINE
	t.LINE=t

	t=s.TEsuperfam.raw %>% as.matrix %>% as.table %>% as.data.frame %>% filter(Var2 != "TElevel", Freq != "NA")
	colnames(t)=c("TEsuperfam","x","percTEfamsOverX")
	t$TEorder=TEorderPerTEsuperfam[as.character(t$TEsuperfam)]
	t=t %>% filter(TEorder == "SINE")
	t$percTEfamsOverX=as.numeric(t$percTEfamsOverX)
	last_perc.SINE=getLastPercForTEsuperfam(t)
	p.SINE=ggplot(t,aes(colour=TEsuperfam,x=x,y=log2(percTEfamsOverX)))+geom_point()+geom_line(aes(group=TEsuperfam))+theme_bw()+xlab("Quantile")+ylab("Log2(Percentage of TE families)")+geom_text(aes(label=ifelse(as.character(x)==last_perc.SINE[as.character(TEsuperfam)],as.character(TEsuperfam),'')),hjust=-0.2,vjust=0.2)+theme(legend.position = "none")+ylim(0,7)
	p.SINE
	t.SINE=t

	t=s.TEsuperfam.raw %>% as.matrix %>% as.table %>% as.data.frame %>% filter(Var2 != "TElevel", Freq != "NA")
	colnames(t)=c("TEsuperfam","x","percTEfamsOverX")
	t$TEorder=TEorderPerTEsuperfam[as.character(t$TEsuperfam)]
	t=t %>% filter(TEorder == "LTR")
	t$percTEfamsOverX=as.numeric(t$percTEfamsOverX)
	last_perc.LTR=getLastPercForTEsuperfam(t)
	p.LTR=ggplot(t,aes(colour=TEsuperfam,x=x,y=log2(percTEfamsOverX)))+geom_point()+geom_line(aes(group=TEsuperfam))+theme_bw()+xlab("Quantile")+ylab("Log2(Percentage of TE families)")+geom_text(aes(label=ifelse(as.character(x)==last_perc.LTR[as.character(TEsuperfam)],as.character(TEsuperfam),'')),hjust=-0.2,vjust=0.2)+theme(legend.position = "none")+ylim(0,7)
	p.LTR
	t.LTR=t

	t=s.TEsuperfam.raw %>% as.matrix %>% as.table %>% as.data.frame %>% filter(Var2 != "TElevel", Freq != "NA")
	colnames(t)=c("TEsuperfam","x","percTEfamsOverX")
	t$TEorder=TEorderPerTEsuperfam[as.character(t$TEsuperfam)]
	t=t %>% filter(TEorder == "DNA")
	t$percTEfamsOverX=as.numeric(t$percTEfamsOverX)
	last_perc.DNA=getLastPercForTEsuperfam(t)
	p.DNA=ggplot(t,aes(colour=TEsuperfam,x=x,y=log2(percTEfamsOverX)))+geom_point()+geom_line(aes(group=TEsuperfam))+theme_bw()+xlab("Quantile")+ylab("Log2(Percentage of TE families)")+geom_text(aes(label=ifelse(as.character(x)==last_perc.DNA[as.character(TEsuperfam)],as.character(TEsuperfam),'')),hjust=-0.2,vjust=0.2)+theme(legend.position = "none")+ylim(0,7)
	p.DNA
	t.DNA=t

}

