calcTEAbundanceMatrix=function(rm.gr,txdb,ignore.strand=T){

	txs=transcripts(txdb,use.names=T)
	txs=txs[1:10]
	r=vector(mode="list",length=length(txs))
	names(r)=names(txs)

	TEfams.nr=rm.gr$TEfam %>% unique
	row.v=rep(0,length(TEfams.nr))
	names(row.v)=TEfams.nr
	
	for(tx in names(txs)){
		print(tx)
# cuenta N de transcritos que sobrelapan cada TE. como estamos restringidos solo a un transcrito, siempre el conteo sera max 1.
		c=countOverlaps(rm.gr,txs[tx],ignore.strand=ignore.strand) %>% .[.>0] %>% names %>% rm.gr[.] %>% data.frame %>% count(TEfam) %>% pull(n,TEfam)
		row.v[names(c)]=c[names(c)]
		r[[tx]]=row.v
	}
	m=do.call("rbind",r)
	return(m)

}


splitList=function(l,parts){
	partSize=ceiling(length(l)/parts)
	i=1
	j=partSize
	chunks=vector(mode="list",length=parts)
	names(chunks)=seq(1,parts)

	for(p in names(chunks)){
		p=as.numeric(p)
                if(p==parts){
                        j=length(l)
                }

                chunks[[p]]=l[i:j]
                i=(partSize*p)+1
                j=partSize*(p+1)
        }

	return(chunks)


}

# ok, estas matrices estan malas.
calcTEAbundanceMatrix_prefiltering_parallel_sense=function(rm.gr,region.gr,ignore.strand=T,ignore.non.overlapping.TEfams=T,cores=1,whichInsertions="antisense"){

	txs.complete=region.gr
	#txs.complete=transcripts(txdb,use.names=T)

	# split transcript GRanges into `cores` quantity of chunks.
	chunks=splitList(txs.complete,cores)

	m.lst=vector(mode="list",length=cores)
	names(m.lst)=names(chunks)


	TEoverlaps=countOverlaps(rm.gr,txs.complete,ignore.strand=ignore.strand) %>% .[.>0] %>% names %>% rm.gr[.] 
	TEcounts=TEoverlaps %>% data.frame %>% count(TEfam) %>% pull(n,TEfam)
	print("1st general TE-transcript overlapping metrics")
	print(summary(TEcounts))

	if(any(ignore.non.overlapping.TEfams)){
		TEfams.nr=TEoverlaps$TEfam %>% unique
	}
	else {
		TEfams.nr=rm.gr$TEfam %>% unique
	}
	row.v=rep(0,length(TEfams.nr))
	names(row.v)=TEfams.nr

	library(foreach)
	library(doParallel)
	registerDoParallel(cores)
	m.lst=foreach(idx=names(chunks), .combine=rbind) %dopar% {
		txs=chunks[[idx]]

		r=vector(mode="list",length=length(txs))
		names(r)=names(txs)

		print("Calculating overlapping with individual transcripts")
		t=length(txs)
		i=1
		for(tx in names(txs)){
			print(paste("chunk ",idx,": ",i,"/",t," ",tx,sep=""))


			overlaps=findOverlapPairs(TEoverlaps,txs[tx],type="any",ignore.strand=ignore.strand)
			overlapsAtTEs=overlaps@first
			overlapsAtTranscripts=overlaps@second

			#sense.boolean=overlapsAtTEs@strand==overlapsAtTranscripts@strand
			sense.boolean=as.character(overlapsAtTEs@strand)==as.character(overlapsAtTranscripts@strand)
			TEorientation=data.frame(TEinsertion=names(overlapsAtTEs),isSense=sense.boolean)
			#TEsense$TEinsertion=factor(TEsense$TEinsertion,levels=unique(TEsense$TEinsertion))


			if(whichInsertions=="sense"){
				TEinsertions=TEorientation %>% filter(isSense==TRUE) %>% pull(TEinsertion)
			}
			if(whichInsertions=="antisense"){
				TEinsertions=TEorientation %>% filter(isSense==FALSE) %>% pull(TEinsertion)
			}
			if(whichInsertions=="any"){
				TEinsertions=TEorientation %>% pull(TEinsertion)
			}

			c=overlapsAtTEs[TEinsertions] %>% data.frame %>% count(TEfam) %>% pull(n,TEfam)

			# cuenta N de transcritos que sobrelapan cada TE. como estamos restringidos solo a un transcrito(x iteracion), siempre el conteo sera max 1.
			#c=countOverlaps(TEoverlaps,txs[tx],ignore.strand=ignore.strand) %>% .[.>0] %>% names %>% TEoverlaps[.] %>% data.frame %>% count(TEfam) %>% pull(n,TEfam)
			row.v[names(c)]=c[names(c)]
			r[[tx]]=row.v
			i=i+1
		}
		do.call("rbind",r)
	}
	return(m.lst)

}

calcTEtable=function(rm.gr,region.gr,additionalTags=NULL,ignore.strand=T,cores=1){

	txs.complete=region.gr

	# split transcript GRanges into `cores` quantity of chunks.
	chunks=splitList(txs.complete,cores)

	m.lst=vector(mode="list",length=cores)
	names(m.lst)=names(chunks)

	TEoverlaps=countOverlaps(rm.gr,txs.complete,ignore.strand=ignore.strand,type="any") %>% .[.>0] %>% names %>% rm.gr[.] 

	library(foreach)
	library(doParallel)
	registerDoParallel(cores)
	m.lst=foreach(idx=names(chunks), .combine=rbind) %dopar% {
		txs=chunks[[idx]]
		overlaps=findOverlapPairs(TEoverlaps,txs,type="any",ignore.strand=ignore.strand)
		overlapsAtTEs=overlaps@first
		overlapsAtTranscripts=overlaps@second

		TEmetadata=TEoverlaps[names(overlapsAtTEs)] %>% as_tibble
		sense.boolean=ifelse(as.character(overlapsAtTEs@strand)==as.character(overlapsAtTranscripts@strand),"sense","antisense")
		TEmetadata$teOrientation=sense.boolean
		colnames(TEmetadata)=c("teSeqnames","teStart","teEnd","teWidth","teStrand","TEfam","TEorder","TEsuperfam","teOrientation")
		TXmetadata=as_tibble(overlapsAtTranscripts)
		colnames(TXmetadata)=c("txSeqnames","txStart","txEnd","txWidth","txStrand","tx_id","tx_name")
		cbind(TEmetadata,TXmetadata)

	}
	m.lst=m.lst %>% as_tibble
	if(!is.null(additionalTags)){
		cnames=names(additionalTags)
		for(n in cnames){
			v=additionalTags[[n]]
			cmd=paste("m.lst$",n,"=\"",v,"\"",sep="")
			eval(parse(text=cmd),environment())
		}
	}
	#all factors to characters
	m.lst=m.lst %>% mutate_if(is.factor,as.character)
	return(m.lst)

}

table2countTable=function(t){
	t %>% add_count(TEfam,tx_name,name="numFragments")%>% distinct(TEfam,TEsuperfam,TEorder,tx_name,numFragments)
}

table2TEabundanceMatrix=function(t,txdb,summarizingLevel="TEfam",TEordersToKeep=c("DNA","LINE","SINE","LTR")){
	#m=t %>% count(TEfam,tx_name) %>% dcast(tx_name~TEfam,value.var='n',fill=0) %>% as_tibble

	allTxNames=transcripts(txdb)$tx_name %>% unique

	if(summarizingLevel=="TEfam"){
		m=t %>% add_count(TEfam,tx_name,name="numFragments")%>% distinct(TEfam,TEsuperfam,TEorder,tx_name,numFragments) %>% filter(TEorder %in% TEordersToKeep) %>% dplyr::select(TEfam,tx_name,numFragments) %>% complete(TEfam,tx_name=allTxNames,fill=list(numFragments=0)) %>% dcast(tx_name~TEfam,value.var='numFragments',fill=0) %>% as_tibble
	}
	if(summarizingLevel=="TEsuperfam"){	
		m=t %>% add_count(TEsuperfam,tx_name,name="numFragments")%>% distinct(TEsuperfam,TEorder,tx_name,numFragments) %>% filter(TEorder %in% TEordersToKeep) %>% dplyr::select(TEsuperfam,tx_name,numFragments) %>% complete(TEsuperfam,tx_name=allTxNames,fill=list(numFragments=0)) %>% dcast(tx_name~TEsuperfam,value.var='numFragments',fill=0) %>% as_tibble
	}
	return(m)
}


table2TEabundanceMatrix_superfamLevel=function(t,txdb,TEordersToKeep=c("DNA","LINE","SINE","LTR")){
	#m=t %>% count(TEfam,tx_name) %>% dcast(tx_name~TEfam,value.var='n',fill=0) %>% as_tibble

	allTxNames=transcripts(txdb)$tx_name %>% unique
	m=t %>% add_count(TEsuperfam,tx_name,name="numFragments")%>% distinct(TEsuperfam,TEorder,tx_name,numFragments) %>% filter(TEorder %in% TEordersToKeep) %>% dplyr::select(TEsuperfam,tx_name,numFragments) %>% complete(TEsuperfam,tx_name=allTxNames,fill=list(numFragments=0)) %>% dcast(tx_name~TEsuperfam,value.var='numFragments',fill=0) %>% as_tibble
	return(m)
}

adjustSizeMatrix=function(queryMatrix,refMatrix,fill.with=0){

        anyTEs=colnames(queryMatrix)
        senseTEs=colnames(refMatrix)
        unionTEs=unique(c(anyTEs,senseTEs))
	unionTEs=sort(unionTEs)

        anyTxs=rownames(queryMatrix)
        senseTxs=rownames(refMatrix)
        unionTxs=unique(c(anyTxs,senseTxs))
	unionTxs=sort(unionTxs)

        m=matrix(rep(fill.with,length(unionTEs)*length(unionTxs)),ncol=length(unionTEs))
        colnames(m)=unionTEs
        rownames(m)=unionTxs
        m[rownames(queryMatrix),colnames(queryMatrix)]=queryMatrix[rownames(queryMatrix),colnames(queryMatrix)]
        return(m)


}


normTEabundanceMatrixByTxLen=function(m,txdb){
	txs.start=transcripts(txdb,use.names=T) %>% start
	txs.end=transcripts(txdb,use.names=T) %>% end
	txs.name=transcripts(txdb,use.names=T) %>% names
	txs.len=txs.end-txs.start
	names(txs.len)=txs.name
	
	m.txsLenNormalized=m[rownames(m),]/txs.len[rownames(m)]
	return(m.txsLenNormalized)

}

normTEabundanceMatrixByTEinsertions=function(m){
	m.lst=lapply(seq_len(nrow(m)), function(i) m[i,])
	names(m.lst)=rownames(m)
	txs.totalInsertions=vector(mode="list",length=length(names(m.lst)))
	for(tx in names(m.lst)){
		txs.totalInsertions[[tx]]=sum(m.lst[[tx]])
	}

	txs.totalInsertions=unlist(txs.totalInsertions)
	m.insertionsNormalized=m[names(txs.totalInsertions),]/txs.totalInsertions[names(txs.totalInsertions)]
	return(m.insertionsNormalized)
}




