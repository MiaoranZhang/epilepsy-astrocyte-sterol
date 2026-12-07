options(stringsAsFactors=FALSE,warn=1)
project<-Sys.getenv("STUDY_PROJECT")
base<-file.path(project,'22_astro_nonharmony_methods_20260927')
src<-file.path(base,'33_RPCA_three_lipid_pathways_20260930/tables')
out<-file.path(project,'109_astro_D09_D26_subcluster_comparison_20261014')
for(k in c('figures','tables','logs','qa'))dir.create(file.path(out,k),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(project,'env/R/aarch64-unknown-linux-gnu-library/4.4'),file.path(base,'25_lipid7_modules_v1_20260928/software/R_libs'),file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(data.table);library(grid);library(Matrix);library(Seurat)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
mods<-c('D09_Cholesterol_sterol_synthesis','D26_Mevalonate_precursor_synthesis')
labels<-setNames(c('D09 | Cholesterol biosynthesis','D26 | Mevalonate precursors'),mods)
cl<-paste0('R',0:9);primary<-cl[1:9];stages<-c('4d','3w','6w')
pal<-setNames(c('#EAA9A4','#A6CDB9','#EAC879','#A6BDD9','#C6AED0','#90C9C7','#D8B49E','#B9C68C','#C2BDD9','#FDBB78'),cl)
a<-fread(file.path(src,'01_animal_cluster_UCell_means_all_R0_R9.csv'))
d<-fread(file.path(src,'03_animal_paired_cluster_vs_rest_UCell.csv'))[module%in%mods]
cellfile<-file.path(base,'26_KEGG_directional_UCell_20260928/tables/KEGG_UCell_all_cell_scores.csv.gz')
cell<-fread(cellfile)
stopifnot(nrow(cell)==26748,!anyDuplicated(cell$cell_id),length(unique(cell$unit_id))==40,sum(a$n_cluster)==26748,!anyDuplicated(a[,.(unit_id,cluster)]))
long<-melt(a,id.vars=setdiff(names(a),c('D07_FA_beta_oxidation_mito',mods)),measure.vars=mods,variable.name='module',value.name='score')
long[,module:=as.character(module)]
fwrite(long,file.path(out,'tables/01_all_animal_subcluster_scores.csv'))
support<-a[,.(n_cells=sum(n_cluster),n_animals_present=.N,n_animals_10cells=sum(n_cluster>=10),n_case_10cells=sum(n_cluster>=10&condition=='epilepsy'),n_control_10cells=sum(n_cluster>=10&condition=='control'),n_4d_10cells=sum(n_cluster>=10&stage=='4d'),n_3w_10cells=sum(n_cluster>=10&stage=='3w'),n_6w_10cells=sum(n_cluster>=10&stage=='6w')),by=cluster]
fwrite(support,file.path(out,'tables/02_subcluster_sample_support.csv'))
fit_delta<-function(z,depth=FALSE,min_n=10,coverage=TRUE){
 counts<-table(factor(z$stage,stages));nc<-sum(z$condition=='control');ne<-sum(z$condition=='epilepsy')
 if(nrow(z)<min_n||nc<2||ne<2||(coverage&&sum(counts>=2)<2))return(NULL)
 z$stage<-factor(z$stage,stages[stages%in%z$stage]);z$condition<-factor(z$condition,c('control','epilepsy'))
 form<-if(depth)delta~stage+condition+depth_delta else delta~stage+condition
 X<-model.matrix(form,z)
 if(qr(X)$rank<ncol(X)||nrow(X)-ncol(X)<4)return(NULL)
 fit<-lm(form,z)
 nd<-expand.grid(stage=levels(z$stage),condition=levels(z$condition));nd$depth_delta<-0
 L<-colMeans(model.matrix(delete.response(terms(fit)),nd,contrasts.arg=fit$contrasts))[names(coef(fit))]
 est<-sum(L*coef(fit));se<-sqrt(as.numeric(t(L)%*%vcov(fit)%*%L));df<-fit$df.residual
 if(!is.finite(se)||se<=0)return(NULL)
 h<-hatvalues(fit);bread<-solve(crossprod(X));meat<-crossprod(X,X*as.numeric(residuals(fit)^2/(1-h)^2));V<-bread%*%meat%*%bread
 se_hc3<-sqrt(as.numeric(t(L)%*%V%*%L))
 list(estimate=est,CI_low=est-qt(.975,df)*se,CI_high=est+qt(.975,df)*se,p=2*pt(-abs(est/se),df),p_HC3=if(is.finite(se_hc3)&&se_hc3>0)2*pt(-abs(est/se_hc3),df)else NA_real_,n=nrow(z),n_control=nc,n_case=ne,n_4d=unname(counts[1]),n_3w=unname(counts[2]),n_6w=unname(counts[3]),residual_df=df)
}
rows<-list();sens<-list()
for(mod in mods)for(k in cl){
 z<-as.data.frame(d[module==mod&cluster==k&supported==TRUE]);z$delta<-z$delta_UCell
 fit<-if(k=='R9')NULL else fit_delta(z)
 fit_depth<-if(is.null(fit))NULL else fit_delta(z,TRUE)
 r<-data.table(cluster=k,module=mod,n=nrow(z),n_control=sum(z$condition=='control'),n_case=sum(z$condition=='epilepsy'),n_4d=sum(z$stage=='4d'),n_3w=sum(z$stage=='3w'),n_6w=sum(z$stage=='6w'),estimate=NA_real_,CI_low=NA_real_,CI_high=NA_real_,p=NA_real_,p_HC3=NA_real_,depth_estimate=NA_real_,depth_p=NA_real_,depth_p_HC3=NA_real_,status=if(k=='R9')'identity_uncertain_descriptive_only'else'insufficient_support')
 if(!is.null(fit)){for(nm in c('estimate','CI_low','CI_high','p','p_HC3'))r[[nm]]<-fit[[nm]];r$status<-'tested'}
 if(!is.null(fit_depth)){r$depth_estimate<-fit_depth$estimate;r$depth_p<-fit_depth$p;r$depth_p_HC3<-fit_depth$p_HC3}
 rows[[paste(mod,k)]]<-r
 if(!is.null(fit)){
  for(omit in stages){zz<-z[z$stage!=omit,];s<-fit_delta(zz,min_n=8)
   sens[[paste(mod,k,omit)]]<-data.table(cluster=k,module=mod,omitted_stage=omit,n=nrow(zz),estimate=if(is.null(s))NA_real_ else s$estimate,p=if(is.null(s))NA_real_ else s$p)}

  csub<-cell[cell$unit_id%in%z$unit_id,];csub<-csub[csub$RPCA_subcluster!=k,]
  rest<-csub[,.(reference=mean(get(mod))),by=unit_id]
  zr<-merge(as.data.table(z),rest,by='unit_id');zr[,delta:=cluster_mean_UCell-reference]
  sr<-fit_delta(as.data.frame(zr))
  sens[[paste(mod,k,'R9_in_ref')]]<-data.table(cluster=k,module=mod,omitted_stage='none_R9_in_reference',n=nrow(zr),estimate=if(is.null(sr))NA_real_ else sr$estimate,p=if(is.null(sr))NA_real_ else sr$p)
 }
}
res<-rbindlist(rows);res[,q_BH18:=p.adjust(p,'BH',n=18)];res[,q_HC3_BH18:=p.adjust(p_HC3,'BH',n=18)];res[,depth_q_BH18:=p.adjust(depth_p,'BH',n=18)]
old<-fread(file.path(base,'34_RPCA_three_lipid_pathways_pooled_20260930/tables/04_pooled_bidirectional_BH27_source_data.csv'))
res[,prior_BH27_q:=old$q_BH_two_sided_27[match(paste(cluster,module),paste(old$cluster,old$module))]]
ix<-res$status=='tested';oo<-old[match(paste(res$cluster,res$module),paste(old$cluster,old$module))]
stopifnot(max(abs(res$estimate[ix]-oo$adjusted_mean[ix]))<1e-10,max(abs(res$p[ix]-oo$p_two_sided[ix]))<1e-9)
fwrite(res,file.path(out,'tables/03_pooled_cluster_vs_rest_statistics.csv'))
fwrite(rbindlist(sens),file.path(out,'tables/04_leave_stage_out_and_R9_sensitivity.csv'))

pairs<-combn(primary,2,simplify=FALSE);pair_rows<-list()
for(mod in mods)for(pr in pairs){
 x<-a[cluster==pr[1]&n_cluster>=10];y<-a[cluster==pr[2]&n_cluster>=10]
 z<-merge(x,y,by='unit_id',suffixes=c('_A','_B'))
 stopifnot(all(z$stage_A==z$stage_B),all(z$condition_A==z$condition_B))
 zz<-data.frame(unit_id=z$unit_id,stage=z$stage_A,condition=z$condition_A,delta=z[[paste0(mod,'_A')]]-z[[paste0(mod,'_B')]],depth_delta=z$mean_log1p_feature_A-z$mean_log1p_feature_B)
 f<-fit_delta(zz);fd<-if(is.null(f))NULL else fit_delta(zz,TRUE)
 pair_rows[[paste(mod,pr[1],pr[2])]]<-data.table(module=mod,cluster_A=pr[1],cluster_B=pr[2],n=nrow(zz),n_control=sum(zz$condition=='control'),n_case=sum(zz$condition=='epilepsy'),estimate=if(is.null(f))NA_real_ else f$estimate,CI_low=if(is.null(f))NA_real_ else f$CI_low,CI_high=if(is.null(f))NA_real_ else f$CI_high,p=if(is.null(f))NA_real_ else f$p,p_HC3=if(is.null(f))NA_real_ else f$p_HC3,depth_estimate=if(is.null(fd))NA_real_ else fd$estimate,depth_p=if(is.null(fd))NA_real_ else fd$p,status=if(is.null(f))'insufficient_support'else'tested')
}
pair<-rbindlist(pair_rows);pair[,q_BH72:=p.adjust(p,'BH',n=72)];pair[,q_HC3_BH72:=p.adjust(p_HC3,'BH',n=72)];pair[,depth_q_BH72:=p.adjust(depth_p,'BH',n=72)]
stopifnot(nrow(pair)==72)
fwrite(pair,file.path(out,'tables/05_all_pairwise_cluster_comparisons.csv'))
gene<-fread(file.path(src,'07_gene_expression_by_animal_cluster.csv'))[module%in%mods&n_cells>=10]
gg<-gene[,.(mean_logRNA=mean(mean_logRNA),pct_detected=100*mean(pct_detected),n_animals=.N),by=.(module,gene,cluster)]
gg[,gene_z:=as.numeric(scale(mean_logRNA)),by=gene];gg[!is.finite(gene_z),gene_z:=0]
sets<-readRDS(file.path(base,'26_KEGG_directional_UCell_20260928/definitions/KEGG_directional_and_full_gene_sets.rds'))
inventory<-rbindlist(lapply(mods,function(m)data.table(module=m,gene=sets[[m]],present=sets[[m]]%in%unique(gene$gene))))
fwrite(inventory,file.path(out,'tables/06_fixed_gene_inventory.csv'));fwrite(gg,file.path(out,'tables/07_equal_animal_gene_DotPlot_source.csv'))
message('Animal-level models complete; reading RNA for descriptive captured-signal shares.')
Astro<-readRDS(file.path(base,'objects/astrocytes_rpca_integrated.rds'))
dat<-GetAssayData(Astro,assay='RNA',slot='data')
jj<-match(cell$cell_id,colnames(dat));stopifnot(!anyNA(jj),length(jj)==26748,identical(paste0('R',Astro$rpca_cluster[jj]),cell$RPCA_subcluster))
signal<-list()
for(mod in mods){
 genes<-intersect(sets[[mod]],rownames(dat));stopifnot(length(genes)==length(sets[[mod]]))
 linear<-dat[genes,jj,drop=FALSE];linear@x<-expm1(linear@x)
 score<-Matrix::colMeans(linear)
 t<-cell[,.(unit_id,dataset,timepoint,condition,RPCA_subcluster)];t[,normalized_RNA_signal:=as.numeric(score)]
 s<-t[,.(normalized_signal_sum=sum(normalized_RNA_signal),n_cells=.N),by=.(unit_id,dataset,timepoint,condition,RPCA_subcluster)]
 s[,module:=mod];s[,share_all10_percent:=100*normalized_signal_sum/sum(normalized_signal_sum),by=unit_id]
 s[,share_R0_R8_percent:=ifelse(RPCA_subcluster=='R9',NA_real_,100*normalized_signal_sum/sum(normalized_signal_sum[RPCA_subcluster!='R9'])),by=unit_id]
 signal[[mod]]<-s
}
signal<-rbindlist(signal);fwrite(signal,file.path(out,'tables/08_captured_normalized_RNA_signal_shares.csv'))
share_summary<-signal[RPCA_subcluster!='R9',.(mean_share_percent=mean(share_R0_R8_percent),median_share_percent=median(share_R0_R8_percent),n_present=.N),by=.(module,cluster=RPCA_subcluster)]

complete<-merge(CJ(unit_id=unique(cell$unit_id),module=mods,cluster=primary),signal[RPCA_subcluster!='R9',.(unit_id,module,cluster=RPCA_subcluster,share_percent=share_R0_R8_percent)],by=c('unit_id','module','cluster'),all.x=TRUE)
complete[is.na(share_percent),share_percent:=0]
share_summary<-complete[,.(mean_share_percent=mean(share_percent),median_share_percent=median(share_percent),n_animals=.N),by=.(module,cluster)]
fwrite(complete,file.path(out,'tables/09_complete_animal_signal_shares.csv'));fwrite(share_summary,file.path(out,'tables/10_signal_share_summary.csv'))
stopifnot(all(abs(complete[,sum(share_percent),by=.(unit_id,module)]$V1-100)<1e-7))
rm(Astro,dat,linear);gc(FALSE)
theme_set(theme_classic(base_family='Times New Roman',base_size=10)+theme(axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),axis.title=element_text(face='bold'),axis.text=element_text(face='bold'),plot.title=element_text(face='bold',size=14),plot.subtitle=element_text(size=9.5),plot.caption=element_text(size=8,hjust=0),strip.text=element_text(face='bold',size=11),strip.background=element_rect(fill='#FCF2E5',color='#C8C1B6'),legend.title=element_text(face='bold'),plot.margin=margin(10,12,10,10)))
split_text<-function(g){if(inherits(g,'text')&&length(g$label)>1L){kids<-lapply(seq_along(g$label),function(i){k<-g;k$label<-g$label[i];for(n in c('x','y','hjust','vjust','rot'))if(length(k[[n]])>1L)k[[n]]<-k[[n]][i];if(!is.null(k$gp))for(n in names(k$gp))if(length(k$gp[[n]])>1L)k$gp[[n]]<-k$gp[[n]][i];k$name<-paste0(g$name,'_',i);k$vp<-NULL;k});return(gTree(children=do.call(gList,kids),vp=g$vp,name=paste0(g$name,'_individual')))};if(inherits(g,'gtable'))g$grobs<-lapply(g$grobs,split_text);if(inherits(g,'gTree')&&length(g$children))g$children<-do.call(gList,lapply(g$children,split_text));g}
save_pdf<-function(p,name,h=8.27,w=8.27){cairo_pdf(file.path(out,'qa/metric_device.pdf'),width=w,height=h,family='Times New Roman');g<-split_text(if(inherits(p,'patchwork'))patchworkGrob(p)else ggplotGrob(p));dev.off();cairo_pdf(file.path(out,'figures',paste0(name,'.pdf')),width=w,height=h,family='Times New Roman');grid.newpage();grid.draw(g);dev.off();message('Saved ',name)}
plotdata<-long[n_cluster>=10];plotdata[,cluster:=factor(cluster,cl)];plotdata[,program:=factor(labels[module],labels)];plotdata[,condition:=factor(condition,c('control','epilepsy'))]
fwrite(plotdata,file.path(out,'tables/11_score_distribution_plot_data.csv'))
p1<-ggplot(plotdata,aes(cluster,score,fill=cluster))+geom_boxplot(outlier.shape=NA,width=.6,linewidth=.45,alpha=.72)+geom_point(aes(shape=condition),position=position_jitter(width=.15,height=0,seed=20261014),size=1.8,color='#606864',alpha=.75)+facet_wrap(~program,ncol=1,scales='free_y')+scale_fill_manual(values=pal,guide='none')+scale_shape_manual(values=c(control=21,epilepsy=17),labels=c('Control','Epilepsy'))+labs(title='Astrocyte subcluster biosynthetic programs',subtitle='Pooled 4 d / 3 w / 6 w; each point = one animal-subcluster mean; >=10 cells',x='RPCA subcluster',y='Mean UCell score',shape='Condition',caption='Boxes: median and IQR; whiskers: 1.5 IQR. R9 shown descriptively; no formal identity claim.')+theme(legend.position='bottom')
save_pdf(p1,'01_D09_D26_animal_score_distributions',h=8.27)
forest<-res[cluster!='R9'];forest[,cluster:=factor(cluster,rev(primary))];forest[,program:=factor(labels[module],labels)];forest[,call:=ifelse(q_BH18<.05,ifelse(estimate>0,'Higher','Lower'),'Not significant')]
fwrite(forest,file.path(out,'tables/12_forest_plot_source.csv'))
p2<-ggplot(forest[status=='tested'],aes(estimate,cluster,color=call))+geom_vline(xintercept=0,linetype=2,color='#A7A7A1',linewidth=.4)+geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation='y',width=.18,linewidth=.7)+geom_point(size=2.8)+facet_wrap(~program,nrow=1,scales='free_x')+scale_y_discrete(drop=FALSE)+scale_color_manual(values=c(Higher='#D49A62',Lower='#8BA9BF','Not significant'='#A0A49E'))+labs(title='Animal-paired subcluster specificity',subtitle='Cluster minus other R0-R8; stage + condition adjusted; 95% CI; two-sided BH18',x='Adjusted within-animal UCell difference',y=NULL,color=NULL,caption='R3: insufficient multi-stage support. R9: identity uncertain, not tested. This is not a case-control contrast.')+theme(legend.position='bottom')
save_pdf(p2,'02_D09_D26_cluster_vs_rest_forest',h=6.2)
heat<-rbind(pair[,.(module,row_cluster=cluster_A,column_cluster=cluster_B,estimate,p,q=q_BH72,n,status)],pair[,.(module,row_cluster=cluster_B,column_cluster=cluster_A,estimate=-estimate,p,q=q_BH72,n,status)])
heat<-merge(CJ(module=mods,row_cluster=primary,column_cluster=primary),heat,by=c('module','row_cluster','column_cluster'),all.x=TRUE)
heat[row_cluster==column_cluster,estimate:=0];heat[,symbol:=ifelse(row_cluster==column_cluster,'-',ifelse(is.na(q),'NT',ifelse(q<.05,'*','')))]
heat[,row_cluster:=factor(row_cluster,rev(primary))];heat[,column_cluster:=factor(column_cluster,primary)];heat[,program:=factor(labels[module],labels)]
fwrite(heat,file.path(out,'tables/13_pairwise_heatmap_source.csv'))
p3<-ggplot(heat,aes(column_cluster,row_cluster,fill=estimate))+geom_tile(color='white',linewidth=.5)+geom_text(aes(label=symbol),family='Times New Roman',size=3,color='#404640')+facet_wrap(~program,nrow=1)+scale_fill_gradient2(low='#96B8C7',mid='#FFFEFA',high='#E6BA88',midpoint=0,na.value='#E9EAE6',guide=guide_colorbar(display='rectangles'))+coord_fixed()+labs(title='All pairwise animal-paired subcluster comparisons',subtitle='Positive = row cluster higher than column; * two-sided BH72 q < 0.05',x='Column subcluster',y='Row subcluster',fill='Adjusted\nUCell delta',caption='Same animal must contribute >=10 cells to both clusters; stage + condition adjusted. NT = insufficient support.')+theme(legend.position='bottom',legend.direction='horizontal',legend.key.width=unit(1.4,'cm'))
save_pdf(p3,'03_D09_D26_all_pairwise_heatmap',h=6.1)
gg[,cluster:=factor(cluster,cl)];gg[,program:=factor(labels[module],labels)];gg[,gene:=factor(gene,unlist(sets[mods],use.names=FALSE))]
p4<-ggplot(gg,aes(gene,cluster))+geom_point(aes(size=pct_detected,color=gene_z))+facet_grid(.~program,scales='free_x',space='free_x')+scale_radius(range=c(0,4),limits=c(0,100),breaks=c(25,50,75,100),name='Mean detection (%)')+scale_color_gradientn(colors=c('#F4F4F1','#FBE7C9','#FDBB78','#D58642'),limits=c(-2.5,2.5),oob=scales::squish,name='Mean logRNA\n(gene z-score)',guide=guide_colorbar(display='rectangles',order=2))+guides(size=guide_legend(order=1))+labs(title='D09 / D26 gene expression across subclusters',subtitle='RNA assay; each eligible animal has equal weight; no cell-count weighting',x=NULL,y='RPCA subcluster',caption='Percentages are averaged across animals with >=10 cells in the subcluster. R9 is descriptive only.')+theme(axis.text.x=element_text(face='bold.italic',angle=90,hjust=1,vjust=.5,size=9),panel.spacing=unit(.2,'cm'))
save_pdf(p4,'04_D09_D26_equal_animal_gene_DotPlot',h=6.9)
ss<-copy(complete);ss[,cluster:=factor(cluster,primary)];ss[,program:=factor(labels[module],labels)]
p5<-ggplot(ss,aes(cluster,share_percent,fill=cluster))+geom_boxplot(outlier.shape=NA,width=.6,linewidth=.45,alpha=.7)+geom_point(position=position_jitter(width=.15,height=0,seed=20261014),color='#606864',size=1.35,alpha=.65)+facet_wrap(~program,ncol=1,scales='free_y')+scale_fill_manual(values=pal,guide='none')+labs(title='Captured pathway RNA signal share by subcluster',subtitle='40 animals; observed-cell contribution, not synthesis flux or anatomical abundance',x='RPCA subcluster',y='Captured normalized RNA signal (%)',caption='Per-cell mean linear normalized RNA over module genes, summed by cluster and divided by R0-R8 total.\nAll captured cells included; absent animal-clusters contribute zero. No contribution significance test.')
save_pdf(p5,'05_D09_D26_captured_RNA_signal_share',h=8.27)
ranking<-res[status=='tested'];ranking[,rank_vs_rest:=frank(-estimate,ties.method='min'),by=module];setorder(ranking,module,rank_vs_rest)
fwrite(ranking,file.path(out,'tables/14_tested_cluster_ranking.csv'))
writeLines(c('Purpose: identify existing RPCA subclusters with relatively elevated D09/D26 transcriptional programs. This is not proof of causal metabolic function or flux.','Pooled 4d/3w/6w and both conditions, animal/author sample as independent unit. Original verified unit_id used. Cell-level values are averaged within animal-cluster.','Primary specificity: >=10 cells in cluster and >=20 other R0-R8 cells in same animal; fit paired delta ~ stage + condition. Equal weight for each observed stage and condition in estimated marginal mean. Two-sided p; 95% CI.','Support: >=10 paired animals, >=2 case and >=2 control, >=2 stages with >=2 animals. R3 and any other unsupported comparisons remain not tested, never zero. R9 shown descriptively, excluded from primary identity-based tests.','Focused exploratory BH18 = 9 R0-R8 contrasts x 2 outcomes, including planned untestable contrasts. Original BH27 values also retained; no claim of preregistration or independent replication.','Pairwise family: all 36 unordered R0-R8 pairs x 2 outcomes = 72 planned tests, BH72. Matched animals, >=10 cells in both clusters, same support criterion.','Sensitivity: cluster-reference RNA complexity difference; HC3 heteroscedasticity-robust covariance (t reference df); leave one stage out; add R9 to rest reference. No significant/not significant interaction argument.','Stage and source partly confounded. Pooled result does not establish temporal independence, disease-specific activation, or entirely eliminate study batch effects.','Gene DotPlot: old normalized-RNA summaries averaged equally across supported animals, with within-gene z-score across clusters; dot size mean detection rate. All fixed D09/D26 genes retained. No gene-level inferential claim.','Captured normalized RNA signal share is descriptive: mean expm1(log-normalized RNA) per cell over module genes, summed by observed cluster, divided by observed R0-R8 total. It depends on captured composition and is NOT cholesterol production, tissue population size, or flux. All 40 animals, absent clusters zero.','Boxplots: median/IQR/1.5-IQR whiskers; all included animal means shown with horizontal jitter only; no simulated measurements.','R2 specificity was previously observed in these data, so this focused audit is not a new independent discovery; the cluster definitions and programs derive from the same cohort.','All files server-only. R-only drawing; PDF-only and Times New Roman explicitly override generic SVG/TIFF/sans-serif defaults. No rasterization or local downloads. PDF geometry checks do not prove target-editor import behavior.'),file.path(out,'README_methods_and_claim_limits.txt'))
capture.output(sessionInfo(),file=file.path(out,'logs/sessionInfo.txt'))
message('COMPLETE: focused D09/D26 comparison')
print(ranking[,.(cluster,module,n,estimate,p,q_BH18,prior_BH27_q,p_HC3,depth_estimate,depth_q_BH18,rank_vs_rest)])
print(share_summary[order(module,-mean_share_percent)])
