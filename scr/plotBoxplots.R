library(tidyverse)
library(grid)
library(gridExtra)
library(ggsignif)
library(reshape2)

`%notin%` <<- Negate(`%in%`)

args = commandArgs(trailingOnly=TRUE)
prefix=args[1]
load(paste0(as.character(prefix),".UnifiedTEtable.RData"))

outfile=paste0(prefix,".jaccardBoxplots.pdf")
TEordersToKeep=c("LINE","SINE","DNA","LTR")
test.nboots=2000
sampleSize=100
pal.teOrientation=c("#018571","#80cdc1")
pal.teInsertionRegion=c("#a6611a","#dfc27d")
pal.regulation=c("#3182bd","#de2d26")
asterixInsteadOfPvalue=T

iterative.test=function(a,b,nboots=1000,fun="wilcox.test",alternative="two.sided",sampleSize=1000,seed=12345){
	nboots=as.numeric(nboots)
	sampleSize=as.numeric(sampleSize)
	pvs=vector(mode="list",length=nboots)
	allSeeds=seq(seed,seed+nboots-1)
	for(i in seq(1,nboots)){
		test.r=test.sample(a,b,fun=fun,alternative=alternative,sampleSize=sampleSize,seed=as.numeric(allSeeds[i]))
		pvalue=test.r["p.value"]
		pvs[i]=pvalue
	}
	pvs=unlist(pvs)
	r=data.frame(p.value=as.numeric(mean(pvs)))
	return(r)
}

test.sample=function(a,b,fun="wilcox.test",alternative="two.sided",sampleSize=1000,seed=12345){
	set.seed(seed)
	a_sample=sample(a,sampleSize)
	set.seed(seed)
	b_sample=sample(b,sampleSize)
	
	cmd=paste(fun,"(a_sample,b_sample,alternative=alternative)",sep="")
	r=eval(parse(text=cmd),environment())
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


# Boxplot TEorders
sigBars=c(0.02,0.0255,0.028,0.02,0.02,0.0225)+0.002
sigComp=list(c("SINE","LTR"),c("SINE","LINE"),c("SINE","DNA"),c("LTR","LINE"),c("LINE","DNA"),c("LTR","DNA"))

p.TEorder.UpRegulated=u %>% filter(OriginOfTxsLstForJaccard=="UpRegulated",TEorder %in% TEordersToKeep) %>% ggplot(aes(TEorder,jaccardIndex))+geom_boxplot(varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+theme_grey()+ylim(0,max(sigBars)+0.002)+theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),axis.title=element_blank())+geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="iterative.test",test.args=c(test.nboots,"wilcox.test","two.sided",sampleSize),y_position=sigBars)+ggtitle("Distribution of Jaccard indexes for up-regulated genes")
p.TEorder.DownRegulated=u %>% filter(OriginOfTxsLstForJaccard=="DownRegulated",TEorder %in% TEordersToKeep) %>% ggplot(aes(TEorder,jaccardIndex))+geom_boxplot(varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+theme_grey()+ylim(0,max(sigBars)+0.002)+theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),axis.title=element_blank())+geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="iterative.test",test.args=c(test.nboots,"wilcox.test","two.sided",sampleSize),y_position=sigBars)+ggtitle("Distribution of Jaccard indexes for down-regulated genes")
p.TEorder.general=grid.arrange(p.TEorder.UpRegulated,p.TEorder.DownRegulated,ncol=2)


# Boxplot TEorders comparing TE orientation

states=u %>% filter(OriginOfTxsLstForJaccard=="UpRegulated",TEorder %in% TEordersToKeep)%>% pull(teOrientation) %>% unique
orders=u %>% filter(OriginOfTxsLstForJaccard=="UpRegulated",TEorder %in% TEordersToKeep) %>% pull(TEorder) %>% unique
sigComp=getComparisons(orders,states,sep=" ")
sigBards=0.0225
p.TEorder.UpRegulated.teOrientationPlot=u %>% filter(OriginOfTxsLstForJaccard=="UpRegulated",TEorder %in% TEordersToKeep) %>% mutate(Label=paste(TEorder,teOrientation,sep=" "))%>% ggplot(aes(Label,jaccardIndex))+geom_boxplot(aes(fill=teOrientation),varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+theme_grey()+ylim(0,max(sigBars)+0.002)+theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),axis.title=element_blank())+geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="iterative.test",test.args=c(test.nboots,"wilcox.test","two.sided",sampleSize))+ggtitle("TE orientation / Up-regulated genes")+theme(legend.position="none")+scale_fill_manual(values=pal.teOrientation)

states=u %>% filter(OriginOfTxsLstForJaccard=="DownRegulated",TEorder %in% TEordersToKeep)%>% pull(teOrientation) %>% unique
orders=u %>% filter(OriginOfTxsLstForJaccard=="DownRegulated",TEorder %in% TEordersToKeep) %>% pull(TEorder) %>% unique
sigComp=getComparisons(orders,states,sep=" ")
sigBards=0.0225
p.TEorder.DownRegulated.teOrientationPlot=u %>% filter(OriginOfTxsLstForJaccard=="DownRegulated",TEorder %in% TEordersToKeep) %>% mutate(Label=paste(TEorder,teOrientation,sep=" "))%>% ggplot(aes(Label,jaccardIndex))+geom_boxplot(aes(fill=teOrientation),varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+theme_grey()+ylim(0,max(sigBars)+0.002)+theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),axis.title=element_blank())+geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="iterative.test",test.args=c(test.nboots,"wilcox.test","two.sided",sampleSize))+ggtitle("TE orientation / Down-regulated genes")+theme(legend.position="none")+scale_fill_manual(values=pal.teOrientation)

p.TEorder.general.teOrientation=grid.arrange(p.TEorder.UpRegulated.teOrientationPlot,p.TEorder.DownRegulated.teOrientationPlot,ncol=2)

# Boxplot TEorders comparing TE insertion region
states=u %>% filter(OriginOfTxsLstForJaccard=="UpRegulated",TEorder %in% TEordersToKeep)%>% pull(teInsertionRegion) %>% unique
orders=u %>% filter(OriginOfTxsLstForJaccard=="UpRegulated",TEorder %in% TEordersToKeep) %>% pull(TEorder) %>% unique
sigComp=getComparisons(orders,states,sep=" ")
sigBards=0.0225
p.TEorder.UpRegulated.teInsertionRegion=u %>% filter(OriginOfTxsLstForJaccard=="UpRegulated",TEorder %in% TEordersToKeep) %>% mutate(Label=paste(TEorder,teInsertionRegion,sep=" "))%>% ggplot(aes(Label,jaccardIndex))+geom_boxplot(aes(fill=teInsertionRegion),varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+theme_grey()+ylim(0,max(sigBars)+0.002)+theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),axis.title=element_blank())+geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="iterative.test",test.args=c(test.nboots,"wilcox.test","two.sided",sampleSize))+ggtitle("TE insertion region / Up-regulated genes")+theme(legend.position="none")+scale_fill_manual(values=pal.teInsertionRegion)

states=u %>% filter(OriginOfTxsLstForJaccard=="DownRegulated",TEorder %in% TEordersToKeep)%>% pull(teInsertionRegion) %>% unique
orders=u %>% filter(OriginOfTxsLstForJaccard=="DownRegulated",TEorder %in% TEordersToKeep) %>% pull(TEorder) %>% unique
sigComp=getComparisons(orders,states,sep=" ")
sigBards=0.0225
p.TEorder.DownRegulated.teInsertionRegion=u %>% filter(OriginOfTxsLstForJaccard=="DownRegulated",TEorder %in% TEordersToKeep) %>% mutate(Label=paste(TEorder,teInsertionRegion,sep=" "))%>% ggplot(aes(Label,jaccardIndex))+geom_boxplot(aes(fill=teInsertionRegion),varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+theme_grey()+ylim(0,max(sigBars)+0.002)+theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),axis.title=element_blank())+geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="iterative.test",test.args=c(test.nboots,"wilcox.test","two.sided",sampleSize))+ggtitle("TE insertion region / Down-regulated genes")+theme(legend.position="none")+scale_fill_manual(values=pal.teInsertionRegion)

p.TEorder.general.teInsertionRegion=grid.arrange(p.TEorder.UpRegulated.teInsertionRegion,p.TEorder.DownRegulated.teInsertionRegion,ncol=2)

# TEsuperfams

# Plot superfams SINEs
thisOrder="SINE"
excludedSuperfams.SINE=c("tRNA-Deu-L2")

## Orientation

thisRegulation="UpRegulated"
states=u %>% filter(OriginOfTxsLstForJaccard==thisRegulation,TEorder == thisOrder)%>% pull(teOrientation) %>% unique
superfams=u %>% filter(OriginOfTxsLstForJaccard==thisRegulation,TEorder == thisOrder) %>% pull(TEsuperfam) %>% unique %>%
	.[. %notin% excludedSuperfams.SINE]
sigComp=getComparisons(superfams,states,sep=" ")
sigBards=0.0225

p.TEsuperfam.UpRegulated.SINE.teOrientation=u %>% filter(OriginOfTxsLstForJaccard==thisRegulation,TEorder==thisOrder,  TEsuperfam %notin% excludedSuperfams.SINE) %>%
	mutate(Label=paste(TEsuperfam,teOrientation,sep=" ")) %>%
	ggplot(aes(Label,jaccardIndex))+
	geom_boxplot(aes(fill=teOrientation),varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+
	theme_grey()+
	ylim(0,max(sigBars)+0.002)+
	theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),axis.title=element_blank())+
	#geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="wilcox.test")+
        geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="iterative.test",test.args=c(test.nboots,"wilcox.test","two.sided",sampleSize))+
	ggtitle(paste(thisOrder," / TE orientation / ",thisRegulation," genes",sep=""))+
	theme(legend.position="none")+
	scale_fill_manual(values=pal.teOrientation)

thisRegulation="DownRegulated"
states=u %>% filter(OriginOfTxsLstForJaccard==thisRegulation,TEorder == thisOrder)%>% pull(teOrientation) %>% unique
superfams=u %>% filter(OriginOfTxsLstForJaccard==thisRegulation,TEorder == thisOrder) %>% pull(TEsuperfam) %>% unique %>%
	.[. %notin% excludedSuperfams.SINE]
sigComp=getComparisons(superfams,states,sep=" ")
sigBards=0.0225

p.TEsuperfam.DownRegulated.SINE.teOrientation=u %>% filter(OriginOfTxsLstForJaccard==thisRegulation,TEorder==thisOrder,  TEsuperfam %notin% excludedSuperfams.SINE) %>%
	mutate(Label=paste(TEsuperfam,teOrientation,sep=" ")) %>%
	ggplot(aes(Label,jaccardIndex))+
	geom_boxplot(aes(fill=teOrientation),varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+
	theme_grey()+
	ylim(0,max(sigBars)+0.002)+
	theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),axis.title=element_blank())+
	#geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="wilcox.test")+
        geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="iterative.test",test.args=c(test.nboots,"wilcox.test","two.sided",sampleSize))+
	ggtitle(paste(thisOrder," / TE orientation / ",thisRegulation," genes",sep=""))+
	theme(legend.position="none")+
	scale_fill_manual(values=pal.teOrientation)


## Insertion region

thisRegulation="UpRegulated"
states=u %>% filter(OriginOfTxsLstForJaccard==thisRegulation,TEorder == thisOrder)%>% pull(teInsertionRegion) %>% unique
superfams=u %>% filter(OriginOfTxsLstForJaccard==thisRegulation,TEorder == thisOrder) %>% pull(TEsuperfam) %>% unique %>%
	.[. %notin% excludedSuperfams.SINE]
sigComp=getComparisons(superfams,states,sep=" ")
sigBards=0.0225
p.TEsuperfam.UpRegulated.SINE.teInsertionRegion=u %>% filter(OriginOfTxsLstForJaccard==thisRegulation,TEorder==thisOrder,TEsuperfam %notin% excludedSuperfams.SINE) %>%
	mutate(Label=paste(TEsuperfam,teInsertionRegion,sep=" ")) %>%
	ggplot(aes(Label,jaccardIndex))+
	geom_boxplot(aes(fill=teInsertionRegion),varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+
	theme_grey()+
	ylim(0,max(sigBars)+0.002)+
	theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),axis.title=element_blank())+
	#geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="wilcox.test")+
        geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="iterative.test",test.args=c(test.nboots,"wilcox.test","two.sided",sampleSize))+
	ggtitle(paste(thisOrder," / TE insertion region / ",thisRegulation," genes",sep=""))+
	theme(legend.position="none")+
	scale_fill_manual(values=pal.teInsertionRegion)


thisRegulation="DownRegulated"
states=u %>% filter(OriginOfTxsLstForJaccard==thisRegulation,TEorder == thisOrder)%>% pull(teInsertionRegion) %>% unique
superfams=u %>% filter(OriginOfTxsLstForJaccard==thisRegulation,TEorder == thisOrder) %>% pull(TEsuperfam) %>% unique %>%
	.[. %notin% excludedSuperfams.SINE]
sigComp=getComparisons(superfams,states,sep=" ")
sigBards=0.0225

p.TEsuperfam.DownRegulated.SINE.teInsertionRegion=u %>% filter(OriginOfTxsLstForJaccard==thisRegulation,TEorder==thisOrder, TEsuperfam %notin% excludedSuperfams.SINE) %>%
	mutate(Label=paste(TEsuperfam,teInsertionRegion,sep=" ")) %>%
	ggplot(aes(Label,jaccardIndex))+
	geom_boxplot(aes(fill=teInsertionRegion),varwidth = TRUE,outlier.colour = "grey", outlier.shape = 1)+
	theme_grey()+
	ylim(0,max(sigBars)+0.002)+
	theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1),axis.title=element_blank())+
	#geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="wilcox.test")+
        geom_signif(comparisons=sigComp,map_signif_level=asterixInsteadOfPvalue,textsize=4,test="iterative.test",test.args=c(test.nboots,"wilcox.test","two.sided",sampleSize))+
	ggtitle(paste(thisOrder," / TE insertion region / ",thisRegulation," genes",sep=""))+
	theme(legend.position="none")+
	scale_fill_manual(values=pal.teInsertionRegion)

# TEfamily Lolipops

#el primero en funcionar. tiene todo junto
p.TEfam.all=u %>% filter(TEorder=="SINE", TEsuperfam %notin% excludedSuperfams.SINE) %>% mutate(Label=paste(TEfam,teOrientation,teInsertionRegion))%>% select(TEfam,jaccardIndex,Label,OriginOfTxsLstForJaccard) %>% distinct() %>% arrange(Label) %>% dcast(Label~OriginOfTxsLstForJaccard,value.var="jaccardIndex") %>% ggplot()+geom_segment(aes(x=UpRegulated,xend=DownRegulated,y=Label, yend=Label))+geom_point(aes(x=UpRegulated,y=Label,colour="UpRegulated"),size=3)+geom_point(aes(x=DownRegulated,y=Label,colour="DownRegulated"),size=3)+xlab("Jaccard Index")+theme_minimal()+scale_color_manual(values=pal.regulation)+ggtitle("Difference between Jaccard indexes for all sets of SINE families")

TEsuperfams=u %>% filter(TEorder=="SINE", TEsuperfam %notin% excludedSuperfams.SINE) %>% pull(TEsuperfam) %>% unique
plots.v=vector(mode="list",length(TEsuperfams))
names(plots.v)=TEsuperfams

flag=0
for(TEsf in TEsuperfams){
	if(flag==0){
		legend="bottom"
		flag=1
	} else{
		legend="none"
	}
	plots.v[[TEsf]]=u %>% filter(TEorder=="SINE",TEsuperfam==TEsf) %>% mutate(Label=paste(TEfam,teOrientation,teInsertionRegion))%>% select(TEfam,jaccardIndex,Label,OriginOfTxsLstForJaccard) %>% distinct() %>% arrange(Label) %>% dcast(Label~OriginOfTxsLstForJaccard,value.var="jaccardIndex") %>% ggplot()+geom_segment(aes(x=UpRegulated,xend=DownRegulated,y=Label, yend=Label))+geom_point(aes(x=UpRegulated,y=Label,colour="UpRegulated"),size=3)+geom_point(aes(x=DownRegulated,y=Label,colour="DownRegulated"),size=3)+xlab("Jaccard Index")+theme_minimal()+scale_color_manual(values=pal.regulation)+ggtitle(as.character(TEsf))+xlim(0,0.0225)+theme(legend.position=legend,legend.title=element_blank(),axis.title.y=element_blank())
}

#p.TEsuperfam.SINE=do.call("grid.arrange",c(plots.v,ncol=1))

# este es como los de abajo, pero con triangulos y triangulos invertidos para simbolizar up y downregulated
#u %>% filter(TEorder=="SINE", TEsuperfam %notin% excludedSuperfams.SINE) %>% mutate(Label=paste(TEfam,OriginOfTxsLstForJaccard))%>% select(TEfam,jaccardIndex,Label,teInsertionRegion,OriginOfTxsLstForJaccard) %>% distinct() %>% arrange(Label) %>% dcast(Label+TEfam+OriginOfTxsLstForJaccard~teInsertionRegion,value.var="jaccardIndex",fun.aggregate=mean) %>% ggplot()+geom_segment(aes(x=upstream,xend=downstream,y=Label, yend=Label))+geom_point(aes(x=upstream,y=Label,fill="Upstream",shape=OriginOfTxsLstForJaccard),size=3)+geom_point(aes(x=downstream,y=Label,fill="Downstream",shape=OriginOfTxsLstForJaccard),size=3)+xlab("Jaccard Index")+theme_minimal()+scale_shape_manual(values=c(25,24))+scale_fill_manual(values=pal.teInsertionRegion)+theme(legend.position="bottom",legend.title=element_blank(),axis.title.y=element_blank())+ggtitle("SINE families / TE insertion region")+xlim(0,0.0225)

# TE insertion region
p.TEfam.teInsertionRegion=u %>% filter(TEorder=="SINE", TEsuperfam %notin% excludedSuperfams.SINE) %>% mutate(Label=paste(TEfam,OriginOfTxsLstForJaccard))%>% select(TEfam,jaccardIndex,Label,teInsertionRegion) %>% distinct() %>% arrange(Label) %>% dcast(Label~teInsertionRegion,value.var="jaccardIndex",fun.aggregate=mean) %>% ggplot()+geom_segment(aes(x=upstream,xend=downstream,y=Label, yend=Label))+geom_point(aes(x=upstream,y=Label,colour="Upstream"),size=2)+geom_point(aes(x=downstream,y=Label,colour="Downstream"),size=2)+xlab("Jaccard Index")+theme_minimal()+scale_color_manual(values=pal.teInsertionRegion)+theme(legend.position="bottom",legend.title=element_blank(),axis.title.y=element_blank())+ggtitle("SINE families / TE insertion region")+xlim(0,0.0225)

# TE orientation
p.TEfam.teOrientation=u %>% filter(TEorder=="SINE", TEsuperfam %notin% excludedSuperfams.SINE) %>% mutate(Label=paste(TEfam,OriginOfTxsLstForJaccard))%>% select(TEfam,jaccardIndex,Label,teOrientation) %>% distinct() %>% arrange(Label) %>% dcast(Label~teOrientation,value.var="jaccardIndex",fun.aggregate=mean) %>% ggplot()+geom_segment(aes(x=sense,xend=antisense,y=Label, yend=Label))+geom_point(aes(x=sense,y=Label,colour="Sense"),size=2)+geom_point(aes(x=antisense,y=Label,colour="Antisense"),size=2)+xlab("Jaccard Index")+theme_minimal()+scale_color_manual(values=pal.teOrientation)+theme(legend.position="bottom",legend.title=element_blank(),axis.title.y=element_blank())+ggtitle("SINE families / TE orientation")+xlim(0,0.0225)

p.TEfam=grid.arrange(p.TEfam.teOrientation,p.TEfam.teInsertionRegion,ncol=2)
# plot all of them
pdf(outfile,width=10,height=12)
grid.arrange(p.TEorder.general,p.TEorder.general.teOrientation,p.TEorder.general.teInsertionRegion,nrow=3)
grid.arrange(p.TEsuperfam.UpRegulated.SINE.teOrientation,p.TEsuperfam.DownRegulated.SINE.teOrientation,p.TEsuperfam.UpRegulated.SINE.teInsertionRegion,p.TEsuperfam.DownRegulated.SINE.teInsertionRegion,p.TEfam.teOrientation,p.TEfam.teInsertionRegion,nrow=3)
grid.arrange(grobs=plots.v[c(2,3,4,1)],ncol=1,heights=c(5,5,8,16))
dev.off()
