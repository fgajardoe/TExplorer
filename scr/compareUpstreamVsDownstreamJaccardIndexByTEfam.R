library(tidyverse)
library(grid)
library(gridExtra)


# functions

ks.test=function(a,b,nboots=2000){
	library(twosamples)
	ks=ks_test(a,b,nboots=nboots)
	r=data.frame(d.stat=ks[1],p.value=ks[2])
	return(r)
}

getComparisons=function(obj,states,sep="_"){
	d=crossing(obj=obj,state=states)
	l=vector(mode="list",length=length(obj))
	names(l)=obj
	for(o in unique(d$obj)){
		d.o=d %>% filter(d$obj == o)
		d.o$paste=paste(d.o$obj,d.o$state,sep=sep)
		l[[o]]=d.o$paste
	}
	return(l)
}

plotTEsuperfamRegionCompBoxplot=function(both,TEo,pal=c("#a6bddb","#fee8c8"),excludeTEsuperfam=NULL){
	TEsuperfams.TEo=both %>% filter(TEorder == TEo) %>% pull(TEsuperfam)%>% unique
	comp.TEo=getComparisons(TEsuperfams.TEo,c("upstream","downstream"))

	if(!is.null(excludeTEsuperfam)){
		comp.TEo=comp.TEo[names(comp.TEo)!=as.character(excludeTEsuperfam)]
	}

	title=paste(TEo," Jaccard index distributions grouped by region",sep="")

	ymaxLimit=0.1
	#ymaxLimit=both %>% filter(TEorder == TEo) %>% pull(jaccardIndex) %>% max
	#ymaxLimit=ymaxLimit+0.01

	p.TEsuperfam.regionComp.TEo=both %>% filter(TEorder == TEo) %>% ggplot(aes(Label4,jaccardIndex))+geom_boxplot(aes(fill=region),varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+ylim(0,ymaxLimit)+theme_bw()+theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))+ggtitle(title)+theme(legend.position="right",axis.title.x=element_blank())+scale_fill_manual(values=pal)+geom_signif(comparisons=comp.TEo,map_signif_level=TRUE,textsize=4,test="ks.test")
	return(p.TEsuperfam.regionComp.TEo)
}

plotTEsuperfamOrientationCompBoxplot=function(both,TEo,pal=c("#7fbf7b","#af8dc3"),excludeTEsuperfam=NULL){
	TEsuperfams.TEo=both %>% filter(TEorder == TEo) %>% pull(TEsuperfam)%>% unique
	comp.TEo=getComparisons(TEsuperfams.TEo,c("sense","antisense"))


	if(!is.null(excludeTEsuperfam)){
		comp.TEo=comp.TEo[names(comp.TEo)!=as.character(excludeTEsuperfam)]
	}

	title=paste(TEo," Jaccard index distributions grouped by orientation",sep="")
	#ymaxLimit=both %>% filter(TEorder == TEo) %>% pull(jaccardIndex) %>% max
	#ymaxLimit=ymaxLimit+0.01

	ymaxLimit=0.1

	p.TEsuperfam.orientationComp.TEo=both %>% filter(TEorder == TEo) %>% ggplot(aes(Label2,jaccardIndex))+geom_boxplot(aes(fill=orientation),varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+ylim(0,ymaxLimit)+theme_bw()+theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))+ggtitle(title)+theme(legend.position="right",axis.title.x=element_blank())+scale_fill_manual(values=pal)+geom_signif(comparisons=comp.TEo,map_signif_level=TRUE,textsize=4,test="ks.test")
	return(p.TEsuperfam.orientationComp.TEo)
}


# main

source("lib/base-complement.R")


TEordersToKeep=c("LINE","SINE","DNA","LTR")
pal.region=c("#a6611a","#dfc27d")
pal.orientation=c("#018571","#80cdc1")




args = commandArgs(trailingOnly=TRUE)

d.sense.downstream=loadRData(args[1])
d.antisense.downstream=loadRData(args[2])
d.sense.upstream=loadRData(args[3])
d.antisense.upstream=loadRData(args[4])

outfileTEorder=args[5]
outfileTEsuperfam=args[6]

# boxplot matrices separately by TEorder

p.sense.upstream=d.sense.upstream %>% filter(TEorder %in% c("LINE","SINE","DNA","LTR")) %>% ggplot(aes(TEorder,jaccardIndex))+geom_boxplot(varwidth = TRUE,outlier.colour = "red", outlier.shape = 1)+ylim(0,0.5)
p.antisense.upstream=d.antisense.upstream %>% filter(TEorder %in% c("LINE","SINE","DNA","LTR")) %>% ggplot(aes(TEorder,jaccardIndex))+geom_boxplot(varwidth = TRUE,outlier.colour = "red", outlier.shape = 1)+ylim(0,0.5)
p.sense.downstream=d.sense.downstream %>% filter(TEorder %in% c("LINE","SINE","DNA","LTR")) %>% ggplot(aes(TEorder,jaccardIndex))+geom_boxplot(varwidth = TRUE,outlier.colour = "red", outlier.shape = 1)+ylim(0,0.5)
p.antisense.downstream=d.antisense.downstream %>% filter(TEorder %in% c("LINE","SINE","DNA","LTR")) %>% ggplot(aes(TEorder,jaccardIndex))+geom_boxplot(varwidth = TRUE,outlier.colour = "red", outlier.shape = 1)+ylim(0,0.5)

d.sense.downstream$orientation="sense"
d.sense.downstream$region="downstream"

d.antisense.downstream$orientation="antisense"
d.antisense.downstream$region="downstream"

d.sense.upstream$orientation="sense"
d.sense.upstream$region="upstream"

d.antisense.upstream$orientation="antisense"
d.antisense.upstream$region="upstream"

down=rbind(d.sense.downstream,d.antisense.downstream)
up=rbind(d.sense.upstream,d.antisense.upstream)
both=rbind(up,down)

TEsuperfams=both %>% pull(TEsuperfam) %>% as.character %>% unique
TEsuperfams=c(TEsuperfams,"SINE-L2")

TEsuperfams.simpleClass=c("Satellite","hAT","tRNA-V","CMC-EnSpm","Helitron","hAT","Unknown","DNA","hAT","Kolobok-T2","TcMar","TcMar","Simple_repeat","L2","hAT","Low_complexity","TcMar","hAT","CMC-EnSpm","PIF-Harbinger","Dada","Kolobok-T2","PiggyBac","MULE-MuDR","5S-Deu-L2","PIF-ISL2EU","RTE-X","hAT","Sola","hAT","Maverick","I","PiggyBac","Rex-Babar","Ngaro","LTR","Gypsy","DIRS","RTE","TcMar","ERV1","Satellite","L1","tRNA","hAT","P","P","hAT","Gypsy","PIF-Harbinger","Pao","TcMar","L1-Tx1","ERV-Foamy","hAT","TcMar","TcMar","DNA","Copia","rRNA","snRNA","tRNA-Deu-L2","R2-Hero","RTE-BovB","SINE-L2")

up$TEsuperfam=up$TEsuperfam %>% as.character()
down$TEsuperfam=down$TEsuperfam %>% as.character()
both$TEsuperfam=both$TEsuperfam %>% as.character()

up$TEsuperfam=ifelse(up$TEorder == "SINE" & up$TEsuperfam=="L2","SINE-L2",up$TEsuperfam)
down$TEsuperfam=ifelse(down$TEorder == "SINE" & down$TEsuperfam=="L2","SINE-L2",down$TEsuperfam)
both$TEsuperfam=ifelse(both$TEorder == "SINE" & both$TEsuperfam=="L2","SINE-L2",both$TEsuperfam)

simpleClasses.v=TEsuperfams.simpleClass
names(simpleClasses.v)=TEsuperfams


# replace TEsuperfam for simpleClass
#up$TEsuperfam=simpleClasses.v[up$TEsuperfam]
#down$TEsuperfam=simpleClasses.v[down$TEsuperfam]
#both$TEsuperfam=simpleClasses.v[both$TEsuperfam]

# generating Label
up$Label=paste(up$TEorder,up$orientation,sep="_")
down$Label=paste(down$TEorder,down$orientation,sep="_")
both$Label=paste(both$TEorder,both$orientation,sep="_")

# Setting up Label2
up$Label2=paste(up$TEsuperfam,up$orientation,sep="_")
down$Label2=paste(down$TEsuperfam,down$orientation,sep="_")
both$Label2=paste(both$TEsuperfam,both$orientation,sep="_")


# Plotting TE order boxplot
both$region=factor(both$region,levels=c("upstream","downstream"),ordered=TRUE)
both$orientation=factor(both$orientation,levels=c("sense","antisense"),ordered=TRUE)
both$Label3=paste(both$TEorder,both$region,sep="_")
both$Label4=paste(both$TEsuperfam,both$region,sep="_")


save(both,file="JaccardMatrix.RData")

# Plotting TE superfam boxplot

library(ggsignif)

ymaxLimit=0.02
p.TEorder.regionComp=both %>% filter(TEorder %in% TEordersToKeep) %>% ggplot(aes(Label3,jaccardIndex))+geom_boxplot(aes(fill=region),varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+ylim(0,ymaxLimit)+theme_bw()+theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))+ggtitle("Jaccard index distributions grouped by region")+theme(legend.position="right",axis.title.x=element_blank())+scale_fill_manual(values=pal.region)+geom_signif(comparisons=list(c("DNA_upstream","DNA_downstream"),c("LINE_upstream","LINE_downstream"),c("LTR_upstream","LTR_downstream"),c("SINE_upstream","SINE_downstream")),map_signif_level=TRUE,textsize=4,test="ks.test")
p.TEorder.orientationComp=both %>% filter(TEorder %in% TEordersToKeep) %>% ggplot(aes(Label,jaccardIndex))+geom_boxplot(aes(fill=orientation),varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+ylim(0,ymaxLimit)+theme_bw()+theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))+ggtitle("Jaccard index distributions grouped by orientation")+theme(legend.position="right",axis.title.x=element_blank())+scale_fill_manual(values=pal.orientation)+geom_signif(comparisons=list(c("DNA_sense","DNA_antisense"),c("LINE_sense","LINE_antisense"),c("LTR_sense","LTR_antisense"),c("SINE_sense","SINE_antisense")),map_signif_level=TRUE,textsize=4,test="ks.test")

p.TEsuperfam.regionComp.LINE=plotTEsuperfamRegionCompBoxplot(both,"LINE",pal=pal.region,excludeTEsuperfam="RTE-BovB")
p.TEsuperfam.regionComp.SINE=plotTEsuperfamRegionCompBoxplot(both,"SINE",pal=pal.region)
p.TEsuperfam.regionComp.LTR=plotTEsuperfamRegionCompBoxplot(both,"LTR",pal=pal.region)
p.TEsuperfam.regionComp.DNA=plotTEsuperfamRegionCompBoxplot(both,"DNA",pal=pal.region)


p.TEsuperfam.orientationComp.LINE=plotTEsuperfamOrientationCompBoxplot(both,"LINE",pal=pal.orientation)
p.TEsuperfam.orientationComp.SINE=plotTEsuperfamOrientationCompBoxplot(both,"SINE",pal=pal.orientation)
p.TEsuperfam.orientationComp.LTR=plotTEsuperfamOrientationCompBoxplot(both,"LTR",pal=pal.orientation)
p.TEsuperfam.orientationComp.DNA=plotTEsuperfamOrientationCompBoxplot(both,"DNA",pal=pal.orientation)




pdf(outfileTEorder,width=15,height=5)
#grid.arrange(p.sense.upstream,p.antisense.upstream,p.sense.downstream,p.antisense.downstream,ncol=4)
#grid.arrange(p.upstream,p.downstream,nrow=1)
grid.arrange(p.TEorder.regionComp,p.TEorder.orientationComp,nrow=1)
dev.off()

# arreglo regions and orientation lado a lado
pdf(outfileTEsuperfam,width=15,height=10)
grid.arrange(p.TEsuperfam.orientationComp.LINE,p.TEsuperfam.regionComp.LINE,ncol=1)
grid.arrange(p.TEsuperfam.orientationComp.LTR,p.TEsuperfam.regionComp.LTR,ncol=1)
grid.arrange(p.TEsuperfam.orientationComp.SINE,p.TEsuperfam.regionComp.SINE,ncol=1)
grid.arrange(p.TEsuperfam.orientationComp.DNA,p.TEsuperfam.regionComp.DNA,ncol=1)
dev.off()


# KS test # # # # #
library(twosamples)

#both=rbind(up,down)



# TEsuperfam
allTEsuperfams=both$TEsuperfam %>% unique
allTEsuperfams.dstat=vector(mode="list",length=length(allTEsuperfams))
allTEsuperfams.pval=vector(mode="list",length=length(allTEsuperfams))
names(allTEsuperfams.dstat)=allTEsuperfams
names(allTEsuperfams.pval)=allTEsuperfams

reg="upstream"
for(TEsf in allTEsuperfams){
	s=both %>% filter(TEsuperfam == TEsf & orientation=="sense" & region==reg ) %>% pull(jaccardIndex)
	as=both %>% filter(TEsuperfam == TEsf & orientation=="antisense" & region==reg) %>% pull(jaccardIndex)
	ks=ks_test(s,as)
	pval=ks[2]
	dstat=ks[1]
	names(pval)=NULL
	names(dstat)=NULL
	allTEsuperfams.dstat[[TEsf]]=dstat
	allTEsuperfams.pval[[TEsf]]=pval
}

allTEsuperfams.dstat=allTEsuperfams.dstat %>% unlist
allTEsuperfams.pval=allTEsuperfams.pval %>% unlist

ks.up=tibble(TEsuperfam=names(allTEsuperfams.dstat),Dstat=allTEsuperfams.dstat,Pvalue=allTEsuperfams.pval)
ks.up=ks.up %>% .[order(.$Pvalue,decreasing=F),]




reg="downstream"
for(TEsf in allTEsuperfams){
	s=both %>% filter(TEsuperfam == TEsf & orientation=="sense" & region==reg ) %>% pull(jaccardIndex)
	as=both %>% filter(TEsuperfam == TEsf & orientation=="antisense" & region==reg) %>% pull(jaccardIndex)
	ks=ks_test(s,as)
	pval=ks[2]
	dstat=ks[1]
	names(pval)=NULL
	names(dstat)=NULL
	allTEsuperfams.dstat[[TEsf]]=dstat
	allTEsuperfams.pval[[TEsf]]=pval
}

allTEsuperfams.dstat=allTEsuperfams.dstat %>% unlist
allTEsuperfams.pval=allTEsuperfams.pval %>% unlist

ks.down=tibble(TEsuperfam=names(allTEsuperfams.dstat),Dstat=allTEsuperfams.dstat,Pvalue=allTEsuperfams.pval)
ks.down=ks.down %>% .[order(.$Pvalue,decreasing=F),]

#KS.TEorderComparison=crossing(TEorder=both$TEorder,orientation=both$orientation) %>% filter(TEorder %in% c("LINE","SINE","LTR","DNA"))
#KS.TEsuperfamComparison=crossing(TEsuperfam=both$TEsuperfam,orientation=both$orientation)
#for(seq(1,length(KS.TEsuperfamComparison)))






# TEorder
allTEorders=both$TEorder %>% unique
allTEorders.dstat=vector(mode="list",length=length(allTEorders))
allTEorders.pval=vector(mode="list",length=length(allTEorders))
names(allTEorders.dstat)=allTEorders
names(allTEorders.pval)=allTEorders

reg="upstream"
for(TEor in allTEorders){
	s=both %>% filter(TEorder == TEor & orientation=="sense" & region==reg ) %>% pull(jaccardIndex)
	as=both %>% filter(TEorder == TEor & orientation=="antisense" & region==reg) %>% pull(jaccardIndex)
	ks=ks_test(s,as)
	pval=ks[2]
	dstat=ks[1]
	names(pval)=NULL
	names(dstat)=NULL
	allTEorders.dstat[[TEor]]=dstat
	allTEorders.pval[[TEor]]=pval
}

allTEorders.dstat=allTEorders.dstat %>% unlist
allTEorders.pval=allTEorders.pval %>% unlist

ks.up.TEor=tibble(TEorder=names(allTEorders.dstat),Dstat=allTEorders.dstat,Pvalue=allTEorders.pval)
ks.up.TEor=ks.up.TEor %>% .[order(.$Pvalue,decreasing=F),]




reg="downstream"
for(TEor in allTEorders){
	s=both %>% filter(TEorder == TEor & orientation=="sense" & region==reg ) %>% pull(jaccardIndex)
	as=both %>% filter(TEorder == TEor & orientation=="antisense" & region==reg) %>% pull(jaccardIndex)
	ks=ks_test(s,as)
	pval=ks[2]
	dstat=ks[1]
	names(pval)=NULL
	names(dstat)=NULL
	allTEorders.dstat[[TEor]]=dstat
	allTEorders.pval[[TEor]]=pval
}

allTEorders.dstat=allTEorders.dstat %>% unlist
allTEorders.pval=allTEorders.pval %>% unlist

ks.down.TEor=tibble(TEorder=names(allTEorders.dstat),Dstat=allTEorders.dstat,Pvalue=allTEorders.pval)
ks.down.TEor=ks.down.TEor %>% .[order(.$Pvalue,decreasing=F),]

save(both,ks.up,ks.down,ks.up.TEor,ks.down.TEor,file="compareUpstreamVsDownstreamJaccardIndexByTEfam.KS.RData")
