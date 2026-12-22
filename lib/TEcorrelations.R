# flattenCorrMatrix
# ++++++++++++++++++++++++++++
# cormat : matrix of the correlation coefficients
# pmat : matrix of the correlation p-values
flattenCorrMatrix <- function(cormat, pmat,half.matrix=FALSE) {

  l=length(rownames(cormat)) # for filling the whole matrix
  ut=matrix(nrow=l,ncol=l)
  ut[1:l,]=TRUE
  
  if(any(half.matrix)){
	  ut=NULL
  	  ut <- upper.tri(cormat)  # for filling only upper triangle of the matrix
  }
  data.frame(
    row = rownames(cormat)[row(cormat)[ut]],
    column = rownames(cormat)[col(cormat)[ut]],
    cor  =(cormat)[ut],
    p = pmat[ut]
    )
}

calcCorrelation=function(m,method="spearman",excludeDiagonal=TRUE,onlySignificant=TRUE,pvalue=0.05,sortBy="cor",excludeReciprocal=TRUE){

	library("Hmisc")

	library(data.table)
	c=rcorr(m,type=method)
	c.table=flattenCorrMatrix(c$r,c$P)

	c.table=data.frame(c.table)
	if(any(excludeDiagonal)){
		c.table = c.table %>% filter(row != column)
	}
	if(any(excludeReciprocal)){
			c.table=c.table[!duplicated(t(apply(c.table[1:2],1L,sort))),]
	}

	if(any(onlySignificant)){
		c.table = c.table %>% filter(p<pvalue)
	}

	if(sortBy == "cor"){
		c.table=c.table[rev(order(abs(c.table$cor))),]
	}

	if(sortBy == "p"){
		c.table=c.table[order(c.table$p),]
	}
	return(c.table)
}

plotCorrelation=function(matrix,method="spearman",use.log2Pvalue=TRUE,half.matrix=FALSE,title=NULL,size=8){
	library(ggplot2)
	c.table=calcCorrelation(matrix,method=method,excludeDiagonal=FALSE,onlySignificant=FALSE,excludeReciprocal=FALSE)


	if(use.log2Pvalue){
		c.table$log2Pvalue=log2(c.table$p)
		pval.heat=ggplot(c.table,aes(x=row,y=column,fill=log2Pvalue))+geom_tile()+scale_fill_distiller(palette = "YlGn",direction="horizontal")+theme(axis.text = element_text(size = size))
	}
	else{
		pval.heat=ggplot(c.table,aes(x=row,y=column,fill=p))+geom_tile()+scale_fill_distiller(palette = "YlGn",direction="horizontal")+theme(axis.text = element_text(size = size))
	}
	limit <- max(abs(c.table$cor)) * c(-1, 1)
	cor.heat=ggplot(c.table,aes(x=row,y=column,fill=cor))+geom_tile()+scale_fill_distiller(palette = "RdYlBu",limit=limit)+theme(axis.text = element_text(size = size))
	#+scale_fill_distiller(palette = "YlGnBu")
	library(gridExtra)
	if(is.null(title)){
		grid.arrange(cor.heat,pval.heat,ncol=2)
	} else {
		grid.arrange(cor.heat,pval.heat,ncol=2,top=as.character(title))
	}
	#return(c.table)
}


splitDataframe=function(df,rowsPerGroup=30){

	nrows=dim(df)[1]
	nGroups=nrows/rowsPerGroup
	nGroups=ceiling(nGroups)

	groups=rep(1:nGroups, rowsPerGroup)
	groups=groups[order(groups)]
	r=split(df,groups)
	return(r)
}

dataframeToPDF=function(df,linesPerPage=30,title=NULL,file=NULL){
	library(grid)
	library(gridExtra)
	chunks=splitDataframe(df,rowsPerGroup=linesPerPage)

	if(!is.null(file)){
		pdf(as.character(file))
	}
	for(page in chunks){
		if(is.null(title)){ 	# este if se lo agregue a grid.newpage
					# porque tengo la sensacion que
					# hace nuevas paginas cuando le
					# agrego titulo, y no sin titulo
			grid.newpage()
		}
		if(!is.null(title)){
			title.grob=textGrob(as.character(title),gp=gpar(fontsize=14,font=3))
			table.grob=tableGrob(page, rows = NULL,theme=ttheme_minimal())
			grid.arrange(table.grob,nrow=1,top=title.grob)
		} else {

			t=tableGrob(page, rows = NULL,theme=ttheme_minimal())
			grid.draw(t)
		}

	}

	if(!is.null(file)){
		dev.off()
	}
}

getCorrelationForVector0=function(percAntisenseMatrix, namedVector, label=NULL){
	# Provide antisense matrices with an extra column having logFC values obtained by DE analysis
	percAntisenseMatrix.extraCols=percAntisenseMatrix[rownames(percAntisenseMatrix) %in% names(namedVector),]
	percAntisenseMatrix.extraCols=cbind(percAntisenseMatrix.extraCols,namedVector=namedVector[rownames(percAntisenseMatrix.extraCols)])

	if(!is.null(label)){
		columnNames=colnames(percAntisenseMatrix.extraCols)
		columnNames[columnNames == "namedVector"]=as.character(label)
		colnames(percAntisenseMatrix.extraCols)=columnNames
	}else{
		label="namedVector"
	}

	# Calc correlation
	corrTable=calcCorrelation(percAntisenseMatrix.extraCols)
	corrTable.sig=corrTable[order(corrTable$p),] %>% filter(p < 0.05)
	corrTable.sig=corrTable.sig %>% filter(row == as.character(label))
	return(corrTable.sig)
}


getCorrelationForVector_single_core=function(m,namedVector){
	m.lst=lapply(seq_len(ncol(m)), function(i) m[,i])
	names(m.lst)=colnames(m)
	i=1
	nCols=length(m.lst)
	r=vector(mode="list",length=nCols)
	names(r)=names(m.lst)
	for(colname in names(m.lst)){
		print(paste(i,"/",nCols,sep=""))
		col=m.lst[[colname]]
		r[[colname]]=cor(namedVector,col,method="spearman")
		i=i+1
	}
	r=unlist(r)
	return(r)
}



getCorrelationForVector=function(m,namedVector,cores=1){
	library(doParallel)
	library(foreach)
	registerDoParallel(cores)
	m.lst=lapply(seq_len(ncol(m)), function(i) m[,i])
	names(m.lst)=colnames(m)
	chunks=splitList(m.lst,cores)
	
	r.lst=foreach(idx=names(chunks), .combine="c") %dopar% {
		m.chunk=chunks[[idx]]
		TE.i=1
		nCols=length(m.chunk)
		r=vector(mode="list",length=nCols)
		names(r)=names(m.chunk)
		for(colname in names(m.chunk)){
			print(paste("chunk ",idx,": ",TE.i,"/",nCols,sep=""))
			col=m.chunk[[colname]]
			r[colname]=cor(namedVector,col,method="spearman")
			TE.i=TE.i+1
		}
		unlist(r)
	}
	return(r.lst)
}

getJaccardForVector0=function(m,namedVector,cores=1){
	for(TEfam in colnames(m)){
		m %>% pull(TEfam,Transcript)
	}

}
getJaccardForVector=function(m,namedVector,cores=1,verbosity=T){
	library(doParallel)
	library(foreach)
	library(jaccard)
	registerDoParallel(cores)


	print(paste0("original matrix size: ",NROW(m),"x",NCOL(m)))
	print(paste0("vector size: ",length(namedVector)))
	# Filter TEabundanceMatrix to keep only transcripts from DE genes
	namedVector.f=names(namedVector) %in% m$tx_name %>% namedVector[.]
	if(length(namedVector.f) < length(namedVector)){
		missing=length(namedVector)-length(namedVector.f)
		namedVector=namedVector.f
		rm(namedVector.f)
		warning(paste(missing," DE genes were ommited since they wasn't found on the matrix"))
	}
	m.filtered=m[m$tx_name %in% names(namedVector),]
	print(paste0("filtered matrix size: ",NROW(m.filtered),"x",NCOL(m.filtered)))

	print("Number of 1's and 0's in vector:")
	namedVector %>% tibble %>% count(as.character(.))

	# Split matrix columns in chunks to run them on parallel
	m.lst=lapply(seq_len(ncol(m.filtered)), function(i) m.filtered[,i])
	names(m.lst)=colnames(m.filtered)
	chunks=splitList(m.lst,cores)
	
	# Run in parallel
	r.lst=foreach(idx=names(chunks), .combine="c") %dopar% {
		m.chunk=chunks[[idx]]
		TE.i=1
		nCols=length(m.chunk)
		r=vector(mode="list",length=nCols)
		names(r)=names(m.chunk)
		for(colname in names(m.chunk)){
			if(!any(verbosity)){
				print(paste("chunk ",idx,": ",TE.i,"/",nCols,sep=""))
			}
			col=m.chunk[[colname]] %>% unlist
			if(is.numeric(col)){
				r[colname]=jaccard(as.numeric(namedVector),as.numeric(col))
				TE.i=TE.i+1
			}
		}
		unlist(r)
	}
	return(r.lst)
}


#count over 75% quantile

percOverQuantileTEorderCount=function(df,q){
        c.over=df %>% .[.$jaccardIndex>q,] %>% count(TEorder) %>% .[order(.$n, decreasing=T),] %>% pull(n,TEorder)

        #count all
        c.all=df %>% count(TEorder) %>% .[order(.$n, decreasing=T),] %>% pull(n,TEorder)

        p=rep(0,length(c.all))
        names(p)=sort(names(c.all))
        p[names(p)]=c.over[names(p)]*100/c.all[names(p)]
        return(p)
}

percOverQuantileTEsuperfamCount=function(df,q){
        c.over=df %>% .[.$jaccardIndex>q,] %>% count(TEsuperfam) %>% .[order(.$n, decreasing=T),] %>% pull(n,TEsuperfam)

        #count all
        c.all=df %>% count(TEsuperfam) %>% .[order(.$n, decreasing=T),] %>% pull(n,TEsuperfam)

        p=rep(0,length(c.all))
        names(p)=sort(names(c.all))
        p[names(p)]=c.over[names(p)]*100/c.all[names(p)]
        return(p)
}

percOverQuantileDF=function(df,TElevel="TEorder", probs=seq(0,1,0.05),nQuantiles=5){

        qs=quantile(df$jaccardIndex,na.rm=T,probs=probs)


        overCount=vector(mode="list",length=length(probs))
        names(overCount)=names(qs)

        for(prob in names(qs)){
                #prob.name=paste(prob,"%",sep="")
                prob.name=prob
                q=qs[prob.name]
                if(TElevel=="TEorder"){
                        percOver75=percOverQuantileTEorderCount(df,q)
                }
                if(TElevel=="TEsuperfam"){

                        percOver75=percOverQuantileTEsuperfamCount(df,q)
                }
                overCount[[prob.name]]=percOver75
        }

        s=do.call("cbind",overCount)
#       return(s)

        s=data.frame(s)
        colnames(s)=names(overCount)
        #s=data.frame(percOver75=percOver75[names(percOver75)], percOver80=percOver80[names(percOver75)], percOver85=percOver85[names(percOver75)], percOver90=percOver90[names(percOver75)], percOver95=percOver95[names(percOver75)])
        s=round(s,2)
#       s$TElevel=names(percOver75)
        s$TElevel=rownames(s)
        #s=s %>% dplyr::select(TElevel,percOver75, percOver80, percOver85, percOver90, percOver95)
#       s=s[order(s$"95%",decreasing=T),]
        return(s)
}

# get last percentage for TE orders
getLastPercForTEorder=function(t){
        last_perc=vector(mode="list", length=length(unique(t$TEorder)))
        names(last_perc)=unique(t$TEorder)
        for(o in unique(t$TEorder)){
                last_perc[[o]]=t %>% filter(TEorder==o) %>% .[as.numeric(.$x)==max(as.numeric(.$x)),"x"] %>% unique
        }
        last_perc=unlist(last_perc)
        return(last_perc)
}
getLastPercForTEsuperfam=function(t){
        last_perc=vector(mode="list", length=length(unique(t$TEsuperfam)))
        names(last_perc)=unique(t$TEsuperfam)
        for(o in unique(t$TEsuperfam)){
                last_perc[[o]]=t %>% filter(TEsuperfam==o) %>% .[as.numeric(.$x)==max(as.numeric(.$x)),"x"] %>% unique
        }
        last_perc=unlist(last_perc)
        return(last_perc)
}

