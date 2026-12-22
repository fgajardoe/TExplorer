`%notin%` <<- Negate(`%in%`)


g_legend<-function(a.gplot){
        a.gplot=a.gplot+theme(legend.position="right")
        tmp <- ggplot_gtable(ggplot_build(a.gplot))
        leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
        legend <- tmp$grobs[[leg]]
        return(legend)
}


cleanList=function(names_requested,genomicRanges){
        names_available=names(genomicRanges)
        names_ok=names_available[names_available %in% names_requested]
        if(length(names_ok) < length(names_requested) ){
                n_missing=length(names_requested)-length(names_ok)
                warning(paste(n_missing," from ",length(names_requested)," elements were lost because of their names weren't found in the GRanges object.",sep=""))
        }
        return(names_ok)
}


# this function is useful for splitting strings in a column based on a character and then adding the splitted column a new columns at the end of the input dataframe.
splitCols=function(df, col, char,col.names=NULL,fixed=FALSE){
        e=paste("strsplit(df$",as.character(col),",\"",as.character(char),"\",fixed=",fixed,")",sep="")
        l=eval(parse(text=e),environment())

        l.df=do.call("rbind",l)
        if(!is.null(col.names)){
                colnames(l.df)=col.names
        }
        r=cbind(df,l.df)
        return(r)
}

rmEverythingBut=function(v){
	toClean=ls() %>% .[. %notin% v]
	rm(list=toClean)
	gc()

}

# from https://stackoverflow.com/questions/5577221/how-can-i-load-an-object-into-a-variable-name-that-i-specify-from-an-r-data-file
loadRData <- function(fileName){
#loads an RData file, and returns it
    load(fileName)
    get(ls()[ls() != "fileName"])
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

