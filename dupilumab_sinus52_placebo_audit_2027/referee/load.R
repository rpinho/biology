.libPaths(c(file.path(Sys.getenv("INPUT","/tmp/v65-ref-input"),"libR"),.libPaths()))
library(limma)
e=read.delim("table.tsv",na.strings=c("","NA"))
f=gzfile(file.path(Sys.getenv("INPUT","/tmp/v65-ref-input"),"series.txt.gz"),"rt")
h=readLines(f,n=100)
close(f)
v=function(x) sub('^.*: ','',gsub('"','',strsplit(grep(paste0("^!",x,"\t"),h,value=T),"\t",fixed=T)[[1]][-1],fixed=T))
m=do.call(rbind,lapply(strsplit(grep("^!Sample_characteristics_ch1",h,value=T),"\t",fixed=T),function(z)sub('^.*: ','',gsub('"','',z[-1],fixed=T))))
arm=m[1,]; id=m[2,];post=m[3,]=="Post-Treatment"
x=as.matrix(read.delim(gzfile(file.path(Sys.getenv("INPUT","/tmp/v65-ref-input"),"series.txt.gz")),skip=grep("^!series_matrix_table_begin",h),nrows=54675,colClasses=c("character",rep("numeric",length(arm))),row.names=1,check.names=F))
stopifnot(!anyDuplicated(e$Probe),!anyDuplicated(paste(id,m[3,])),all(e$Probe %in% rownames(x)),all(colnames(x)==v("Sample_geo_accession")),all(substr(id,1,1)==substr(arm,1,1)),all(is.finite(x)))
baseline=m[3,]=="Pre-Treatment";before=which(baseline & id %in% id[post])
after=which(post)[match(id[before],id[post])]
stopifnot(all(id[after]==id[before]))
B=x[,before]; A=x[,after]; Y=A-B; D=arm[before]=="Dupilumab";P=!D
j=match(e$Probe,rownames(x))
deltaD=rowMeans(Y[,D]);deltaP=rowMeans(Y[,P]);d=deltaD-deltaP
