source("load.R")
writeTab=function(z,name) write.table(z,file=name,sep="\t",row.names=FALSE,quote=FALSE)
print(table(arm,m[3,]))
print(table(arm,ifelse(id %in% id[before],"paired","other"),m[3,]))
print(table(D))
early=which(m[3,]=="Early Termination" & arm=="Placebo")
r=which(id[before]==id[early])
stopifnot(length(r)==1, length(early)==1)
et=(B[,r]+A[,r]+deltaP)/2-x[,early]
use=arm=="Placebo"&id %in% id[before]
sid=factor(id[use]); visit=factor(m[3,use],levels=c("Early Termination","Pre-Treatment","Post-Treatment"))
design=model.matrix(~sid+visit)
cf=lmFit(x[,use],design)$coefficients
stopifnot(max(abs(et-cf[,"visitPost-Treatment"]))<1e-8,
          max(abs(deltaP-(cf[,"visitPost-Treatment"]-cf[,"visitPre-Treatment"])))<1e-8)
fitD=eBayes(lmFit(Y[,D],matrix(1,sum(D),1)))
qD=p.adjust(fitD$p.value[,1],"BH")
print(summary(abs(qD[j]-e$q.dupi)))
k=is.finite(e$logFC.pbo)
stopifnot(identical(k,is.finite(e$dFC)),identical(k,is.finite(e$dFC.p)))
for(alt in list(dup=deltaD,pbo=deltaP)){
 print(range(alt[j]))
}
alt=list(dup=deltaD,paired=deltaP,reversed=-deltaP,post_level=rowMeans(A[,P]),
         all_available=rowMeans(x[,arm=="Placebo"&post])-rowMeans(x[,arm=="Placebo"&baseline]),
         single_post_minus_ET=A[,r]-x[,early],single_pre_minus_ET=B[,r]-x[,early],
         single_post_minus_pre=Y[,r],midpoint_minus_ET=(A[,r]+B[,r])/2-x[,early],
         fitted_post_minus_ET=et,paired_dFC=d,ET_dFC=deltaD-et)
print(t(sapply(names(alt),function(n){
 pred=alt[[n]][j]
 obs=if(n=="dup") e$logFC.dupi else if(grepl("_dFC$",n)) e$dFC else e$logFC.pbo
 z=is.finite(obs); err=abs(pred[z]-obs[z])
 c(n=sum(z),match=sum(err<.005),maximum=max(err),median=median(err),signs=sum(sign(pred[z])!=sign(obs[z])))
})))
# Permutation of intact participants. Use both the intended and the reconstructed observed statistic.
set.seed(20270101)
M=10000L
W=replicate(M,sample(ifelse(D,1/sum(D),-1/sum(P))))
counts=numeric(nrow(Y))
old=numeric(length(j))
for(i in seq(1,M,by=200)){
 a=abs(Y%*%W[,i:(i+199)])
 counts=counts+rowSums(a>=abs(d)-1e-11)
 old=old+rowSums(a[j,]>=abs(deltaD[j]-et[j])-1e-11)
}
pv=(counts+1)/(M+1)
qPerm=p.adjust(pv,"BH")
print(summary(abs(old[k]/M-e$dFC.p[k])))
fit=eBayes(lmFit(Y,model.matrix(~D)))
qLim=p.adjust(fit$p.value[,2],"BH")
# Welch and ANCOVA checks
aVar=function(x) rowSums((x-rowMeans(x))^2)/(ncol(x)-1)/ncol(x)
vd=aVar(Y[,D]);vp=aVar(Y[,P])
welch=2*pt(-abs(d)/sqrt(vd+vp),(vd+vp)^2/(vd^2/(sum(D)-1)+vp^2/(sum(P)-1)))
welch[!is.finite(welch)]=1
center=function(z) cbind(z[,D]-rowMeans(z[,D]),z[,P]-rowMeans(z[,P]))
b0=center(B);a0=center(A)
ss=rowSums(b0^2)
slope=rowSums(b0*a0)/ss
bd=rowMeans(B[,D])-rowMeans(B[,P])
anc=d+(1-slope)*bd
ancse=sqrt(rowSums((a0-b0*slope)^2)/(ncol(Y)-3)*(1/sum(D)+1/sum(P)+bd^2/ss))
ancP=2*pt(-abs(anc)/ancse,ncol(Y)-3)
omit=deltaD-rowMeans(Y[,which(P & seq_along(P)!=r)])
pub=k&abs(e$dFC)>=1.5&e$dFC.p<.05
pass=abs(d)>=1.5&pv<.05
named=strsplit("AKR1B10 CDH26 CPA3 CST1 CST2 CST4 CYP1B1 DPYSL3 EGLN3 FETUB GCNT4 HHLA2 IGFBP5 ITLN1 KCNJ16 ME1 NOS2 NTRK2 POSTN PP7080 PTHLH SEC14L3 SERPINB10 SPRR3 TFF3 TNC TPSAB1 TPSB2"," ")[[1]]
print(setdiff(named,e$Gene))
for(z in list(pub,pass[j],pass[j]&pub,!pub&pass[j],pass[j]&qLim[j]<.05,pass[j]&e$Gene%in%named)){
 print(c(probes=sum(z),genes=length(unique(e$Gene[z])),named=length(intersect(named,e$Gene[z]))))
 print(intersect(named,e$Gene[z]))
}
print(table(pub,pass[j]))
print(c(missingPass=sum(pass[j][!k]),changed_sign=sum(sign(e$dFC[k])!=sign(d[j][k])),attenuated=sum(abs(e$dFC[k])>abs(d[j][k])),median_abs_pub=median(abs(e$dFC[k])),median_abs_d=median(abs(d[j][k]))))
print(sapply(list(abs_d=abs(d)>=1.5,nominal=pv<.05,pass=pass,perm_BH=qPerm<.05,
                  limma_BH=qLim<.05,limma_both=qLim<.05&abs(d)>=1.5,
                  welch=abs(d)>=1.5&welch<.05,anc=abs(anc)>=1.5&ancP<.05,
                  omitETperson=abs(omit)>=1.5,fold15=abs(d)>=log2(1.5)&pv<.05,
                  fold15lim=abs(d)>=log2(1.5)&qLim<.05),
             function(z)c(all=sum(z,na.rm=T),table=sum(z[j],na.rm=T),published=sum(z[j]&pub,na.rm=T))))
print(range(pv[abs(d)>=1.5]))
print(sort(pv[abs(d)>=1.5]))
print(c(published_D_only=sum(abs(deltaD)>=1&qD<.05),table_D_only=sum(abs(deltaD[j])>=1&qD[j]<.05)))
print(c(missing_ET=max(abs(et[j][!k])),missing_D=max(abs(deltaD[j][!k])),missing_d=max(abs(d[j][!k]))))
out=data.frame(e,D=deltaD[j],qD=qD[j],P=deltaP[j],post_ET=et[j],D_minus_post_ET=deltaD[j]-et[j],d=d[j],pPermutation=pv[j],qPermutation=qPerm[j],qLimma=qLim[j],pWelch=welch[j],ANCOVA=anc[j],pANCOVA=ancP[j],omit_index=omit[j],reported_hit=pub,paired_hit=pass[j],named=e$Gene%in%named,p_ET_diagnostic=old/M)
writeTab(out,"comparison.tsv")
writeTab(data.frame(probe=rownames(Y),d=d,p=pv,q=qPerm,qLimma=qLim,inE4=rownames(Y)%in%e$Probe)[abs(d)>=1.5,],"all_large.tsv")
print(sessionInfo())
source("robustness.R")
