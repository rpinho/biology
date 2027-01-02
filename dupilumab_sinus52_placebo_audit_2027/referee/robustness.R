# Supplementary computational checks. Source at the end of review.R.
useful=!startsWith(rownames(Y),"AFFX")
print(c(array_controls=sum(!useful),pass_noncontrol=sum(pass&useful),BH_noncontrol=sum(abs(d[useful])>=1.5&p.adjust(fit$p.value[useful,2],"BH")<.05)))
print(c(rounded=sum(abs(round(d[j],2))>=1.5&pv[j]<.05),pubp=sum(e$dFC.p<.05,na.rm=T),
        zero=sum(e$dFC.p==0,na.rm=T),pboq=sum(abs(qD[j]-e$q.dupi)<.00000005)))
print(table(pub,e$Endotype.Signature))
print(table(pass[j],e$Endotype.Signature))
print(table(pass[j],sign(d[j])))
print(c(full_log2_1.5=sum(abs(d)>=log2(1.5)&pv<.05),E4_alt_before=sum(abs(e$dFC)>=log2(1.5)&e$dFC.p<.05,na.rm=T)))
print(c(allmissing_D_q=max(e$q.dupi[!k]),missing_logFC=max(abs(deltaD[j][!k])),
        pbo_dFC_max=max(abs(deltaD[j][!k]-et[j][!k]))))
print(c(min_BH_q=min(qPerm),nu=sum(qD<.05),genes_28_q=sum(unique(e$Gene[pass[j] & qLim[j]<.05])%in%named)))
# A common alternative is to test using one tail in the observed direction.
target=deltaD[j]-et[j]
pseudo=rowMeans((Y[j,]%*%W)*sign(target)>=abs(target)-1e-11)
for(z in list(ordinary=pv[j],pseudo2=old/M,pseudo1=pseudo)){
 print(c(mean_abs=mean(abs(z[k]-e$dFC.p[k])),max_abs=max(abs(z[k]-e$dFC.p[k])),
         n_class_match=sum((z[k]<.05)==(e$dFC.p[k]<.05)),r=cor(z[k],e$dFC.p[k])))
}
# Leave each paired participant out, for magnitude stability only
loo=sapply(seq_along(D),function(i){
 di=if(D[i]) d[j]-(Y[j,i]-deltaD[j])/(sum(D)-1) else d[j]+(Y[j,i]-deltaP[j])/(sum(P)-1)
 abs(di)>=1.5
})
print(c(range(colSums(loo)),always=sum(rowSums(loo)==length(D)),ever=sum(rowSums(loo)>0)))
# Alternative outcomes for subjects lacking standard post visits with baseline data.
# A baseline carried forward scenario is a stress test, not an estimator.
bocf=deltaD*sum(D)/sum(baseline&arm=="Dupilumab")-deltaP*sum(P)/sum(baseline&arm=="Placebo")
print(c(BOCF=sum(abs(bocf[j])>=1.5),BOCF_all=sum(abs(bocf)>=1.5)))
print(c(n_P_single_inside=sum((e$logFC.pbo[k]>=apply(Y[j[k],P],1,min)-.005)&(e$logFC.pbo[k]<=apply(Y[j[k],P],1,max)+.005))))
# Additional family adjustment over a selected subset is descriptive only
print(c(paired_BH197=sum(p.adjust(pv[j],"BH")<.05),paired_BH197_large=sum(abs(d[j])>=1.5&p.adjust(pv[j],"BH")<.05)))
print(c(qD_nonfinite=sum(!is.finite(qD)),qLim_nonfinite=sum(!is.finite(qLim))))
print(head(out[,c("Gene","D","P","post_ET","d","pPermutation","qLimma")]))
print(c(genes=length(unique(e$Gene)),diagnostic_NA=sum(!k),P_nonmissing_genes=length(unique(e$Gene[k]))))
print(table(pub,sign(e$dFC)))
print(c(alsoDpub=sum(pub & abs(deltaD[j])>=1 & qD[j]<.05),
        alsoDcorrected=sum(pass[j] & abs(deltaD[j])>=1 & qD[j]<.05),
        ancSame=sum(pass[j]&abs(anc[j])>=1.5&ancP[j]<.05),
        omitSame=sum(pass[j]&abs(omit[j])>=1.5)))
print(sort(unique(e$Gene[pass[j]])))
print(setdiff(named,e$Gene[pub]))
print(sort(unique(e$Gene[pass[j]&qLim[j]<.05])))
print(c(nominalAvailable=sum(pv[j][k]<.05),nominalMissing=sum(pv[j][!k]<.05)))
# Ranking and expression heuristics for unavailable values
z=arm=="Placebo"&id %in% id[before]
fe=eBayes(lmFit(x[,z],design))
for(s in list(fe$p.value[,"visitPost-Treatment"],-abs(et),fe$Amean)){
 ord=rank(s)[j]
 print(c(missing=range(ord[!k]),shown=range(ord[k])))
}
# Across all 197, no identifiers for individual participants are written.
writeTab(data.frame(Probe=e$Probe,one_tail_diagnostic=pseudo,looPasses=rowSums(loo),
                    d_BOCF=bocf[j],published_p=e$dFC.p),"diagnostics.tsv")
