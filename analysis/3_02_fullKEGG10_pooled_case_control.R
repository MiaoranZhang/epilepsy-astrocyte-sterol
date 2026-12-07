options(stringsAsFactors=FALSE,warn=1)
set.seed(100)
project<-Sys.getenv("STUDY_PROJECT")
base<-file.path(project,'22_astro_nonharmony_methods_20260927')
input<-file.path(base,'26_KEGG_directional_UCell_20260928')
out<-file.path(project,'100_fullKEGG10_pooled_case_control_20261013')
for(z in c('figures','tables','logs','qa'))dir.create(file.path(out,z),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(dirname(project),'envs/R-4.4-library'),
 file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(data.table);library(grid)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
ids<-c('mmu00061','mmu00062','mmu01040','mmu00071','mmu00100','mmu00561','mmu00564','mmu00600','mmu04979','mmu00900')
labels<-c('Fatty acid biosynthesis','Fatty acid elongation','Unsaturated fatty acid biosynthesis',
 'Fatty acid degradation','Steroid biosynthesis','Glycerolipid metabolism','Glycerophospholipid metabolism',
 'Sphingolipid metabolism','Cholesterol metabolism','Terpenoid backbone biosynthesis')
names(labels)<-ids
modules<-paste0('FULL_',ids)
scorefile<-file.path(input,'tables/KEGG_UCell_by_author_sample_primary.csv')
manifestfile<-file.path(base,'43_author_composition_CAMERA26_20260930/tables/03_original_sample_manifest_40.csv')
setfile<-file.path(input,'definitions/KEGG_directional_and_full_gene_sets.rds')
mapfile<-file.path(input,'definitions/KEGG_full_gene_RNA_mapping.csv')
a0<-fread(scorefile);a<-copy(a0[n_cells>=20]);md<-fread(manifestfile)
stopifnot(nrow(a)==40L,!anyDuplicated(a$unit_id),all(modules%in%names(a)),
 all(a$scope=='All_astro_except_R9'))
ix<-match(a$unit_id,md$unit_id);stopifnot(!anyNA(ix),nrow(md)==40L)
for(z in c('dataset','sample_id','timepoint','condition','batch_verified','n_cells'))stopifnot(identical(a[[z]],md[[z]][ix]))
a[,mean_log1p_nFeature:=md$mean_log1p_nFeature[ix]]
a[,condition:=factor(condition,levels=c('control','epilepsy'))]
a[,stage:=factor(timepoint,levels=c('4d','3w','6w'))]
a[,batch_verified:=factor(batch_verified)]
a[,condition_label:=factor(ifelse(condition=='control','Control','Epilepsy'),levels=c('Control','Epilepsy'))]
stopifnot(sum(a$condition=='control')==19L,sum(a$condition=='epilepsy')==21L,
 all(is.finite(a$mean_log1p_nFeature)),all(vapply(a[,..modules],function(x)all(is.finite(x)),logical(1))))
sets<-readRDS(setfile);stopifnot(all(modules%in%names(sets)))
gene_map<-fread(mapfile)
inventory<-rbindlist(lapply(seq_along(ids),function(i){
 z<-gene_map[pathway==ids[i]]
 data.table(pathway=ids[i],module=modules[i],label=labels[i],n_KEGG_genes=nrow(z),
  n_RNA_mapped_genes=length(sets[[modules[i]]]),actual_score_genes=paste(sets[[modules[i]]],collapse=';'),
  absent_RNA_genes=paste(z$symbol[!z$present_in_RNA],collapse=';'))
}))
fwrite(inventory,file.path(out,'tables/01_FULL10_gene_set_inventory.csv'))
fwrite(gene_map[pathway%in%ids],file.path(out,'tables/02_FULL10_gene_level_mapping.csv'))
fwrite(a,file.path(out,'tables/03_independent_sample_scores_40.csv'))
fwrite(a[,.(n_samples=.N,n_nuclei=sum(n_cells)),by=.(dataset,timepoint,condition)],file.path(out,'tables/04_sample_composition_audit.csv'))
fwrite(data.table(input_n_samples=nrow(a0),retained_n_samples=nrow(a),rule='At least20 eligible astrocytes per original author sample; inherited R9 exclusion'),
 file.path(out,'tables/05_exclusion_audit.csv'))
fwrite(data.table(file=c(scorefile,manifestfile,setfile,mapfile),md5=unname(tools::md5sum(c(scorefile,manifestfile,setfile,mapfile)))),
 file.path(out,'tables/06_source_checksums.csv'))

models<-c('pooled_Welch','pooled_stage_adjusted','pooled_author_batch_adjusted',
 'pooled_author_batch_plus_complexity','pooled_stage_HC3')
res<-rbindlist(lapply(seq_along(ids),function(i){
 d<-as.data.frame(a);d$y<-d[[modules[i]]]
 x<-d$y[d$condition=='epilepsy'];z<-d$y[d$condition=='control']
 rbindlist(lapply(models,function(model){
  row<-data.table(pathway=ids[i],label=labels[i],model=model,n_control=length(z),n_epilepsy=length(x),
   n_RNA_genes=length(sets[[modules[i]]]),mean_control=mean(z),mean_epilepsy=mean(x),
   raw_case_minus_control=mean(x)-mean(z),effect=NA_real_,CI_low=NA_real_,CI_high=NA_real_,
   p=NA_real_,q_BH_10=NA_real_,residual_df=NA_real_,design_rank=NA_integer_,n_design_columns=NA_integer_,status='not_testable')
  if(sd(d$y)==0||length(sets[[modules[i]]])<2)return(row)
  if(model=='pooled_Welch'){
   tt<-t.test(x,z,alternative='two.sided',var.equal=FALSE)
   row[,`:=`(effect=mean(x)-mean(z),CI_low=tt$conf.int[1],CI_high=tt$conf.int[2],p=tt$p.value,residual_df=unname(tt$parameter))]
  }else{
   form<-switch(model,pooled_stage_adjusted=y~condition+stage,
    pooled_stage_HC3=y~condition+stage,pooled_author_batch_adjusted=y~condition+batch_verified,
    pooled_author_batch_plus_complexity=y~condition+batch_verified+mean_log1p_nFeature)
   fit<-lm(form,data=d);X<-model.matrix(fit);j<-match('conditionepilepsy',colnames(X))
   stopifnot(qr(X)$rank==ncol(X),!is.na(j),df.residual(fit)>5)
   row[,`:=`(residual_df=df.residual(fit),design_rank=qr(X)$rank,n_design_columns=ncol(X))]
   cf<-summary(fit)$coefficients;ci<-confint(fit)
   row[,`:=`(effect=cf[j,1],CI_low=ci[j,1],CI_high=ci[j,2],p=cf[j,4])]
   if(model=='pooled_stage_HC3'){
    bread<-solve(crossprod(X));u<-residuals(fit)/(1-hatvalues(fit))
    V<-bread%*%crossprod(X,X*u^2)%*%bread;se<-sqrt(V[j,j]);crit<-qt(.975,df.residual(fit))
    row[,`:=`(CI_low=effect-crit*se,CI_high=effect+crit*se,p=2*pt(-abs(effect/se),df.residual(fit)))]
   }
  }
  row[,status:='tested'];row
 }))
}))
for(model in models){j<-which(res$model==model&is.finite(res$p));res$q_BH_10[j]<-p.adjust(res$p[j],method='BH',n=10)}
res[,direction:=ifelse(effect>0,'Higher in epilepsy','Lower in epilepsy')]
fwrite(res,file.path(out,'tables/07_FULL10_all_models_statistics.csv'))
primary<-res[model=='pooled_stage_adjusted'];primary<-primary[match(ids,pathway)]
welch<-res[model=='pooled_Welch'];welch<-welch[match(ids,pathway)]
fwrite(primary,file.path(out,'tables/08_FULL10_PRIMARY_stage_adjusted.csv'))
fwrite(welch,file.path(out,'tables/09_FULL10_raw_pooled_Welch.csv'))
fwrite(res[,.(n_tested=sum(status=='tested'),n_p05=sum(p<.05,na.rm=TRUE),n_q05=sum(q_BH_10<.05,na.rm=TRUE)),by=model],
 file.path(out,'tables/10_significance_summary.csv'))
long<-melt(a,id.vars=c('unit_id','dataset','timepoint','condition_label','n_cells'),measure.vars=modules,
 variable.name='module',value.name='score')
long[,pathway:=sub('FULL_','',module)];fwrite(long,file.path(out,'tables/11_boxplot_source_data.csv'))

pal<-c(Control='#3267AD',Epilepsy='#D42522')
theme_set(theme_classic(base_family='Times New Roman',base_size=10)+theme(
 axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),
 axis.title=element_text(face='bold'),axis.text=element_text(face='bold',colour='black'),
 plot.background=element_rect(fill='white',colour=NA)))
fmt<-function(p)if(!is.finite(p))'NA' else if(p<.001)formatC(p,format='e',digits=2) else formatC(p,format='f',digits=4)
panels<-function(stats){lapply(seq_along(ids),function(i){
 d<-long[pathway==ids[i]];s<-stats[pathway==ids[i]]
 ggplot(d,aes(condition_label,score,fill=condition_label))+
  geom_boxplot(width=.5,linewidth=.65,alpha=.35,outlier.shape=NA)+
  geom_point(aes(colour=condition_label),position=position_jitter(width=.10,height=0,seed=100),size=1.45)+
  scale_colour_manual(values=pal,guide='none')+scale_fill_manual(values=pal,guide='none')+
  scale_y_continuous(n.breaks=3,expand=expansion(mult=c(.10,.12)))+
  labs(title=paste0(ids[i],' | ',paste(strwrap(labels[i],width=37),collapse='\n')),
   subtitle=paste0('p = ',fmt(s$p),' | q10 = ',fmt(s$q_BH_10),'\n',
    'Case - control = ',sprintf('%+.4f',s$effect)),x=NULL,y=NULL)+
  theme(plot.title=element_text(face='bold',size=10.4,lineheight=.9),
   plot.subtitle=element_text(size=8.7,lineheight=.95),axis.text.x=element_text(size=10.1),
   axis.text.y=element_text(size=8.7),plot.margin=margin(5,8,4,8))
})}

split_text<-function(g){
 if(inherits(g,'text')&&length(g$label)>1L){
  kids<-lapply(seq_along(g$label),function(i){
   k<-g;k$label<-g$label[i]
   for(n in c('x','y','hjust','vjust','rot'))if(length(k[[n]])>1L)k[[n]]<-k[[n]][i]
   if(!is.null(k$gp))for(n in names(k$gp))if(length(k$gp[[n]])>1L)k$gp[[n]]<-k$gp[[n]][i]
   k$name<-paste0(g$name,'_',i);k$vp<-NULL;k
  })
  return(gTree(children=do.call(gList,kids),vp=g$vp,name=paste0(g$name,'_individual')))
 }
 if(inherits(g,'gtable'))g$grobs<-lapply(g$grobs,split_text)
 if(inherits(g,'gTree')&&length(g$children))g$children<-do.call(gList,lapply(g$children,split_text))
 g
}
export<-function(p,name,w=8.27,h=10){
 gt<-split_text(patchwork::patchworkGrob(p))
 cairo_pdf(file.path(out,'figures',paste0(name,'.pdf')),width=w,height=h,family='Times New Roman')
 grid.newpage();grid.draw(gt);dev.off()

 png(file.path(out,'qa',paste0(name,'.png')),width=w,height=h,units='in',res=300,type='cairo-png',bg='white')
 grid.newpage();grid.draw(gt);dev.off()
}
assemble<-function(stats,title,caption){
 wrap_plots(panels(stats),ncol=2)+plot_annotation(title=title,
  subtitle='Control n = 19 | Epilepsy n = 21 | one point per independent animal / author sample',
  caption=caption,theme=theme(plot.title=element_text(family='Times New Roman',face='bold',size=13),
   plot.subtitle=element_text(family='Times New Roman',size=9.3),
   plot.caption=element_text(family='Times New Roman',size=8.2,hjust=0)))
}
export(assemble(primary,'Full KEGG lipid pathways | pooled case-control',
 'All eligible astrocytes except R9; animal mean UCell. Boxes: median / IQR; whiskers: 1.5 IQR.\nPoints show raw scores; panel p and effects: stage-adjusted model. q10: BH across these 10 pathways.\nRNA-matched full KEGG gene sets; scores indicate expression programs, not metabolic flux.'),
 '01_FULL10_pooled_case_control_boxplots_stage_adjusted',h=10.2)
export(assemble(welch,'Full KEGG lipid pathways | unadjusted pooled comparison',
 'Identical animals and scores; two-sided Welch test without stage / source adjustment.\nBoxes: median / IQR; whiskers: 1.5 IQR. q10: BH across the same 10 full pathways.\nUnadjusted pooled differences can reflect unequal source / stage composition.'),
 '02_FULL10_pooled_case_control_boxplots_Welch',h=10.2)
fr<-res[model%in%c('pooled_Welch','pooled_stage_adjusted','pooled_author_batch_plus_complexity')]
fr[,label_plot:=factor(paste(pathway,labels[pathway],sep=' | '),levels=rev(paste(ids,labels,sep=' | ')))]
fr[,model_plot:=factor(model,levels=c('pooled_Welch','pooled_stage_adjusted','pooled_author_batch_plus_complexity'),
 labels=c('Raw pooled Welch','Stage-adjusted','Author batch + RNA complexity'))]
fr[,fdr_support:=factor(ifelse(q_BH_10<.05,'q10 < 0.05','q10 >= 0.05'),levels=c('q10 < 0.05','q10 >= 0.05'))]
p<-ggplot(fr,aes(effect,label_plot,colour=fdr_support))+
 geom_vline(xintercept=0,linetype=2,colour='#999999',linewidth=.45)+
 geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation='y',width=.18,linewidth=.6)+geom_point(size=2)+
 facet_wrap(~model_plot,ncol=1,scales='free_x')+
 scale_colour_manual(values=c('q10 < 0.05'='#D42522','q10 >= 0.05'='#8F969C'),name=NULL)+
 labs(title='Full KEGG pathways | pooled disease effects',subtitle='40 independent samples | 95% confidence intervals | BH within 10 pathways per model',
  x='Epilepsy - control difference in animal mean UCell',y=NULL)+
 theme(axis.text.y=element_text(size=8.5),strip.text=element_text(face='bold',size=10),legend.position='bottom')
export(p+plot_annotation(caption='Source and stage are confounded; stage adjustment is a blocking comparison, not a longitudinal effect.'),
 '03_FULL10_pooled_effects_model_sensitivity',h=9.5)
writeLines(c('Question: pooled case-control differences across 10 full KEGG pathways in all eligible astrocytes, not R2-only.',
 'Scores reused from existing RNA-assay UCell(maxRank1500) analysis, equal independent sample weighting; no new scoring or annotation.',
 'Forty original author samples: Control19, Epilepsy21. At least20 astro nuclei per sample, inherited R9 exclusion. Every retained sample plotted.',
 'Primary model: UCell score ~ condition + timepoint (4d/3w/6w). No dataset/time split in figures.',
 'Stage absorbs joint source/time differences because Dryad occurs only at4d. Cannot independently estimate source and time.',
 'Sensitivity: unadjusted two-sided Welch; verified author batch; author batch + mean log1p(nFeature); stage-adjusted HC3 robust covariance with residual-df t approximation.',
 'BH applied across all10 full pathways separately for each model; p and q both retained, with no significance-based pathway selection.',
 'All scores use actual RNA-matched complete parent pathway members, not D01-D26. Actual members/missing genes exported.',
 'Boxplots show raw animal scores but primary p and effect use stage-adjusted regression. Delta is a UCell difference, not log2FC.',
 'Confidence intervals95%; boxes median/IQR, whiskers1.5IQR; all original independent points; no inferred pairing.',
 'Final PDFs: R/Cairo, editable live Times New Roman, vector marks. QA PNG stays on server; no files downloaded to local computer.',
 'Individual tick grobs exported; target-editor import grouping cannot be claimed without testing that editor.',
 'Scores are expression programs, not metabolic flux or enzyme activity; full-pathway scores can mix opposing reactions.',
 'User font/PDF specifications override generic Nature Arial/SVG/TIFF defaults. Adaptation is style-only from reference boxplots.'),
 file.path(out,'README_analysis_contract.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'logs/sessionInfo.txt'))
old<-fread(file.path(base,'27_pooled_KEGG_case_control_20260929/pooled_ALL_models_statistics.csv'))
old<-old[model=='stage_adjusted'&module%in%modules];j<-match(modules,old$module)
stopifnot(!anyNA(j),max(abs(primary$effect-old$effect[j]))<1e-10,max(abs(primary$p-old$p[j]))<1e-10,
 max(abs(primary$q_BH_10-old$q_BH[j]))<1e-10)
writeLines('PASS: all10 primary stage-adjusted effects, p and q exactly reproduce existing analysis; labels/colours/output layout only updated.',
 file.path(out,'qa/01_existing_analysis_reproduction.txt'))
print(primary[,.(pathway,effect,p,q_BH_10)],digits=6)
print(res[,.(n_tested=sum(status=='tested'),n_p05=sum(p<.05,na.rm=TRUE),n_q05=sum(q_BH_10<.05,na.rm=TRUE)),by=model])
writeLines('Complete',file.path(out,'ANALYSIS_COMPLETE.txt'))
