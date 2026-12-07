options(stringsAsFactors=FALSE,warn=1)
set.seed(100)
project <- Sys.getenv("STUDY_PROJECT")
out <- file.path(project,'101_KEGG10_celltype_disease_heatmap_20261013')
base <- file.path(project,'22_astro_nonharmony_methods_20260927')
for (z in c('figures','tables','logs','qa','cache')) dir.create(file.path(out,z),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(base,'25_lipid7_modules_v1_20260928/software/R_libs'),
 file.path(dirname(project),'envs/R-4.4-library'),file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(UCell);library(Matrix);library(data.table);library(ggplot2);library(grid)})
setDTthreads(2)
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
ids <- c('mmu00061','mmu00062','mmu01040','mmu00071','mmu00100','mmu00561','mmu00564','mmu00600','mmu04979','mmu00900')
mods <- paste0('FULL_',ids)
labels <- c('FA biosynthesis','FA elongation','Unsaturated FA\nbiosynthesis','FA degradation','Steroid\nbiosynthesis',
 'Glycerolipid\nmetabolism','Glycerophospholipid\nmetabolism','Sphingolipid\nmetabolism','Cholesterol\nmetabolism','Terpenoid backbone\nbiosynthesis')
types <- c('Astrocyte','Microglia','Oligodendrocyte','OPC','Excitatory_neuron','Inhibitory_neuron','Endothelial','Pericyte_VLMC','Ependymal','Unresolved')
type_labels <- c('Astrocytes','Microglia','Oligodendrocytes','OPC','Excitatory neurons','Inhibitory neurons','Endothelial','Pericyte / VLMC','Ependymal','Unresolved')
names(type_labels) <- types
setfile <- file.path(base,'26_KEGG_directional_UCell_20260928/definitions/KEGG_directional_and_full_gene_sets.rds')
objfile <- file.path(project,'19_Dryad_GSE306031_integrated_20260925/objects/mouse_epilepsy_Dryad4d_GSE306031_3w6w_integrated_annotated.rds')
manifest <- fread(file.path(base,'43_author_composition_CAMERA26_20260930/tables/03_original_sample_manifest_40.csv'))
sets <- readRDS(setfile)[mods]
stopifnot(length(sets)==10L,all(lengths(sets)>=2),nrow(manifest)==40L)
aggfile <- file.path(out,'tables/02_all_sample_celltype_scores.csv')
if (!file.exists(aggfile)) {
 message('Loading original ALL-CELL object; RNA ranks only, not integrated expression')
 All <- readRDS(objfile)
 stopifnot(ncol(All)==207245L)
 md <- as.data.table(All@meta.data,keep.rownames='cell_id')
 md[,unit_id:=paste(dataset,sample_id,sep='::')]
 j <- match(md$unit_id,manifest$unit_id)
 stopifnot(!anyNA(j),all(md$condition==manifest$condition[j]),all(md$timepoint==manifest$timepoint[j]),all(md$broad_celltype%in%types))
 md[,batch_verified:=manifest$batch_verified[j]]
 dat <- GetAssayData(All,assay='RNA',slot='data')
 stopifnot(identical(colnames(dat),md$cell_id),all(unlist(sets)%in%rownames(dat)))
 fwrite(data.table(module=mods,pathway=ids,label=gsub('\n',' ',labels),n_genes=lengths(sets),genes=vapply(sets,paste,character(1),collapse=';')),
  file.path(out,'tables/01_gene_inventory.csv'))
 rm(All);gc()
 all_agg <- list();cov <- list()
 for (unit in manifest$unit_id) {
  ix <- which(md$unit_id==unit)
  cache <- file.path(out,'cache',paste0(gsub('[^A-Za-z0-9_-]','_',unit),'.rds'))
  if (file.exists(cache)) {sc <- readRDS(cache);stopifnot(identical(rownames(sc),md$cell_id[ix]))} else {
   message('SCORING ',unit,' nuclei=',length(ix),' ',Sys.time())
   sc <- ScoreSignatures_UCell(matrix=dat[,ix,drop=FALSE],features=sets,maxRank=1500,chunk.size=1000,
     BPPARAM=BiocParallel::MulticoreParam(workers=4),force.gc=FALSE)
   sc <- as.matrix(sc[md$cell_id[ix],paste0(mods,'_UCell')]);colnames(sc)<-mods
   stopifnot(all(is.finite(sc)));saveRDS(sc,cache)
  }
  d <- cbind(copy(md[ix,.(cell_id,unit_id,dataset,sample_id,timepoint,condition,batch_verified,broad_celltype,nFeature_RNA)]),as.data.table(sc))
  ag <- d[,c(list(n_cells=.N,mean_log1p_nFeature=mean(log1p(nFeature_RNA))),lapply(.SD,mean)),
    by=.(unit_id,dataset,sample_id,timepoint,condition,batch_verified,broad_celltype),.SDcols=mods]
  all_agg[[unit]]<-ag
  for (m in mods) {
   det <- Matrix::colSums(dat[sets[[m]],ix,drop=FALSE]>0)
   cv <- data.table(broad_celltype=md$broad_celltype[ix],det=det)
   cv <- cv[,.(n_cells=.N,mean_detected=mean(det),fraction_detect_ge2=mean(det>=2),fraction_no_detection=mean(det==0)),by=broad_celltype]
   cv[,`:=`(unit_id=unit,module=m)];cov[[length(cov)+1L]]<-cv
  }
  fwrite(rbindlist(all_agg),file.path(out,'tables/02_scoring_progress.csv'))
 }
 a <- rbindlist(all_agg);fwrite(a,aggfile);fwrite(rbindlist(cov),file.path(out,'tables/03_sample_celltype_detection.csv'))
 fwrite(md[,.(cell_id,unit_id,dataset,timepoint,condition,broad_celltype)],file.path(out,'tables/04_scored_cell_manifest.csv.gz'))
 stopifnot(sum(a$n_cells)==207245L);rm(dat,md);gc()
}
a <- fread(aggfile)
a[,eligible:=n_cells>=20L]
fwrite(a[,.(unit_id,broad_celltype,n_cells,eligible)],file.path(out,'tables/05_eligibility_audit.csv'))
a <- a[eligible==TRUE]
a[,condition:=factor(condition,levels=c('control','epilepsy'))]
a[,stage:=factor(timepoint,levels=c('4d','3w','6w'))]
a[,batch_verified:=factor(batch_verified)]
fwrite(a[,.(n_samples=.N,n_nuclei=sum(n_cells)),by=.(broad_celltype,timepoint,condition)],file.path(out,'tables/06_replicate_counts.csv'))

fit_effect <- function(d,form) {
 if (sum(d$condition=='control')<3||sum(d$condition=='epilepsy')<3||sd(d$y)==0) return(NULL)
 terms_keep <- attr(terms(form),'term.labels')
 terms_keep <- terms_keep[vapply(terms_keep,function(n) length(unique(d[[n]]))>1L,logical(1))]
 form <- reformulate(terms_keep,response='y')
 fit<-lm(form,data=d);X<-model.matrix(fit);j<-match('conditionepilepsy',colnames(X))
 if(qr(X)$rank<ncol(X)||is.na(j)||df.residual(fit)<5)return(NULL)
 bread<-solve(crossprod(X));u<-residuals(fit)/(1-hatvalues(fit))
 V<-bread%*%crossprod(X,X*u^2)%*%bread;se<-sqrt(V[j,j]);eff<-unname(coef(fit)[j]);crit<-qt(.975,df.residual(fit))
 c(effect=eff,se=se,CI_low=eff-crit*se,CI_high=eff+crit*se,p=2*pt(-abs(eff/se),df.residual(fit)))
}
results <- list()
for (t in types) for(i in seq_along(mods)) {
 d<-as.data.frame(a[broad_celltype==t]);d$y<-d[[mods[i]]]
 for(model in c('stage_adjusted','batch_plus_complexity')) {
  row<-data.table(celltype=t,module=mods[i],pathway=ids[i],model=model,n_control=sum(d$condition=='control'),
   n_epilepsy=sum(d$condition=='epilepsy'),n_nuclei=sum(d$n_cells),effect=NA_real_,se=NA_real_,CI_low=NA_real_,CI_high=NA_real_,
   p=NA_real_,q_BH_100=NA_real_,stage_residual_SD=NA_real_,standardized_effect=NA_real_,status='not_testable')
  form<-if(model=='stage_adjusted') y~condition+stage else y~condition+batch_verified+mean_log1p_nFeature
  ans<-fit_effect(d,form)
  if(!is.null(ans)) {
   for(n in names(ans))set(row,j=n,value=unname(ans[n]))
   scale_fit <- if(length(unique(d$stage))>1L) lm(y~stage,data=d) else lm(y~1,data=d)
   scale_sd<-sd(residuals(scale_fit))
   row[,`:=`(stage_residual_SD=scale_sd,standardized_effect=effect/scale_sd,status='tested')]
  }
  results[[length(results)+1L]]<-row
 }
}
r<-rbindlist(results)
for(model in unique(r$model)) {
 ix<-which(r$model==model&is.finite(r$p));r$q_BH_100[ix]<-p.adjust(r$p[ix],method='BH',n=100)
}
fwrite(r,file.path(out,'tables/07_all_celltype_pathway_models.csv'))
primary<-r[model=='stage_adjusted']
fwrite(primary,file.path(out,'tables/08_PRIMARY_heatmap_source.csv'))

support <- a[,.(n_samples=.N),by=.(broad_celltype,stage,condition)]
support <- merge(CJ(broad_celltype=types[types!='Unresolved'],stage=c('4d','3w','6w'),condition=c('control','epilepsy')),
 support[,.(broad_celltype,stage=as.character(stage),condition=as.character(condition),n_samples)],all.x=TRUE)
support[is.na(n_samples),n_samples:=0L]
interaction_types <- support[,.(supported=all(n_samples>=3L)),by=broad_celltype][supported==TRUE,broad_celltype]
support[,interaction_eligible:=broad_celltype%in%interaction_types]
fwrite(support,file.path(out,'tables/10_interaction_celltype_support.csv'))
inter<-list()
for(i in seq_along(mods)) {
 d<-as.data.frame(a[broad_celltype%in%interaction_types]);d$celltype<-factor(d$broad_celltype);d$y<-d[[mods[i]]]
 full<-lm(y~celltype*stage+condition*celltype,data=d);X<-model.matrix(full)
 row<-data.table(pathway=ids[i],n_samples=length(unique(d$unit_id)),n_sample_type_rows=nrow(d),
  n_celltypes=nlevels(d$celltype),F=NA_real_,df1=NA_real_,df2=NA_real_,p=NA_real_,q_BH_10=NA_real_,status='not_testable')
 j<-which(grepl(':',colnames(X))&grepl('conditionepilepsy',colnames(X)))
 if(qr(X)$rank==ncol(X)&&length(j)>0) {
  N<-nrow(X);K<-ncol(X);G<-length(unique(d$unit_id));bread<-solve(crossprod(X))
  S<-rowsum(X*residuals(full),d$unit_id,reorder=FALSE)
  V<-G/(G-1)*(N-1)/(N-K)*bread%*%crossprod(S)%*%bread
  vv<-V[j,j,drop=FALSE]
  if(qr(vv)$rank==length(j)) {
   b<-coef(full)[j];Fval<-as.numeric(crossprod(b,solve(vv,b)))/length(j)
   row[,`:=`(F=Fval,df1=length(j),df2=G-1,p=pf(Fval,length(j),G-1,lower.tail=FALSE),status='tested')]
  }
 }
 inter[[i]]<-row
}
inter<-rbindlist(inter);ok<-which(is.finite(inter$p));inter$q_BH_10[ok]<-p.adjust(inter$p[ok],method='BH',n=10)
fwrite(inter,file.path(out,'tables/09_condition_by_celltype_interaction.csv'))

theme_set(theme_classic(base_family='Times New Roman',base_size=10)+theme(
 axis.text=element_text(face='bold',colour='#30383D'),axis.title=element_text(face='bold'),
 axis.line=element_blank(),axis.ticks=element_blank(),plot.title=element_text(face='bold',size=14),
 plot.subtitle=element_text(size=9,colour='#5C6266'),legend.position='bottom',
 legend.title=element_text(size=9),legend.text=element_text(size=8),plot.margin=margin(8,10,8,8)))
primary[,`:=`(celltype_plot=factor(celltype,levels=rev(types)),pathway_plot=factor(pathway,levels=ids))]
primary[,star:=ifelse(is.finite(q_BH_100)&q_BH_100<.001,'***',ifelse(is.finite(q_BH_100)&q_BH_100<.01,'**',ifelse(is.finite(q_BH_100)&q_BH_100<.05,'*','')))]
xlabs<-setNames(paste0(labels,'\n',ids),ids)
make_heatmap<-function(value,legend,title) {
 d<-copy(primary);d[,v:=get(value)]
 lim<-max(abs(d$v),na.rm=TRUE);stopifnot(is.finite(lim),lim>0)
 d[,txt:=ifelse(is.finite(v),paste0(sprintf('%+.2f',v),star),'NA')]
 d[,text_col:=ifelse(is.finite(v)&abs(v)>lim*.65,'#FFFFFF','#30383D')]
 p<-ggplot(d,aes(pathway_plot,celltype_plot))+
  geom_tile(aes(fill=v),width=.955,height=.88,colour='white',linewidth=.4)+
  geom_text(aes(label=txt,colour=text_col),family='Times New Roman',size=2.6)+
  scale_colour_identity()+
  scale_fill_gradient2(low='#5A8196',mid='#F5F2EC',high='#B96F68',midpoint=0,limits=c(-lim,lim),
   na.value='#E0E1E1',name=legend,guide=guide_colourbar(raster=FALSE,barwidth=unit(65,'mm'),barheight=unit(3,'mm'),title.position='top'))+
  scale_x_discrete(labels=xlabs,position='top',drop=FALSE,expand=expansion(add=.5))+
  scale_y_discrete(labels=type_labels,drop=FALSE,expand=expansion(add=.5))+
  geom_hline(yintercept=1.5,colour='#A6AAAC',linewidth=.35,linetype='dashed')+
  labs(title=title,subtitle='Epilepsy - control | independent-sample mean RNA UCell | stage-adjusted',x=NULL,y=NULL,
   caption='* q < 0.05; ** q < 0.01; *** q < 0.001. BH across 100 cell-type x pathway tests; HC3 intervals.\nAt least 20 nuclei per sample / type; samples have equal weight. Grey = not estimable.\nUnresolved is diagnostic. Scores reflect expression programs; dataset and stage remain confounded.')+
  theme(axis.text.x=element_text(size=8,angle=90,hjust=0,vjust=.5),axis.text.y=element_text(size=10),
    plot.caption=element_text(size=8,hjust=0,lineheight=1.1))
 p
}
split_text<-function(g) {
 if(inherits(g,'text')&&length(g$label)>1L) {
  kids<-lapply(seq_along(g$label),function(i) {
   k<-g;k$label<-g$label[i]
   for(n in c('x','y','hjust','vjust','rot'))if(length(k[[n]])>1L)k[[n]]<-k[[n]][i]
   if(!is.null(k$gp))for(n in names(k$gp))if(length(k$gp[[n]])>1L)k$gp[[n]]<-k$gp[[n]][i]
   k$name<-paste0(g$name,'_',i);k$vp<-NULL;k
  });return(gTree(children=do.call(gList,kids),vp=g$vp))
 }
 if(inherits(g,'gtable'))g$grobs<-lapply(g$grobs,split_text)
 if(inherits(g,'gTree')&&length(g$children))g$children<-do.call(gList,lapply(g$children,split_text))
 g
}
export<-function(p,stem) {
 gt<-split_text(ggplotGrob(p))
 cairo_pdf(file.path(out,'figures',paste0(stem,'.pdf')),width=8.27,height=6.65,family='Times New Roman')
 grid.newpage();grid.draw(gt);dev.off()
 png(file.path(out,'qa',paste0(stem,'.png')),width=8.27,height=6.65,units='in',res=300,type='cairo-png',bg='white')
 grid.newpage();grid.draw(gt);dev.off()
}
export(make_heatmap('standardized_effect','Stage-adjusted difference / within-type residual SD',
 'Lipid-program disease effects across cell types'),'01_KEGG10_celltype_standardized_disease_heatmap')
primary[,effect_x1000:=effect*1000]
export(make_heatmap('effect_x1000','Epilepsy - control UCell difference (x 1,000)',
 'Lipid-program disease effects | original score scale'),'02_KEGG10_celltype_raw_disease_heatmap')
fwrite(primary,file.path(out,'tables/08_PRIMARY_heatmap_source.csv'))
writeLines(c('Question: where do the ten complete KEGG expression programs change with epilepsy?',
 'All 207245 original nuclei scored without subsampling. Same frozen full KEGG sets, RNA data and maxRank=1500.',
 'Broad annotation retained; no forced labels or new annotation. At least20 nuclei per animal/type for comparisons; all exclusions audited.',
 'This all-cell atlas Astrocyte definition differs from the RPCA R0-R8 population in the earlier astro-only analysis. No silent equivalence claim.',
 'Each sample/type mean has equal weight. Primary condition+stage regression; HC3 SE; 95% CI, two-sided p; BH n=100 per model.',
 'Main colors/numbers: condition coefficient divided by residual SD of y~stage WITHIN celltype/pathway. Not row z-scores, log2FC, metabolic flux or a causal interaction.',
 'Second PDF gives raw coefficient x1000; both share identical hypotheses and q values. No clipping of color extremes.',
 'Sensitivity uses author batch and sample/type RNA complexity. These can absorb biology as well as technical effects.',
 'Formal interaction: condition*celltype+stage*celltype, sample-cluster CR1 covariance, omnibus F with G-1 denominator df, BH over10 pathways. Exploratory with40 sample clusters.',
 'Unresolved retained in descriptive heatmaps and100-test BH family; excluded from formal biological-celltype interaction. Formal interactions require at least3 samples of each condition at each of3 stages per lineage; audited independently of effect/p values.',
 'Stage/source/anatomical extent are confounded; stage adjustment is not independent correction of all three.',
 'No cell type is selected by positivity or significance. Significant in one type and nonsignificant in another alone does not establish specificity.',
 'Final vector PDFs use live Times New Roman. QA previews/results stay on server; no local result downloads.',
 'Reference image used only for heatmap arrangement; none of its example values enter this analysis.'),file.path(out,'README_analysis_contract.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'logs/sessionInfo.txt'))
print(primary[,.(celltype,pathway,standardized_effect,p,q_BH_100,status)])
print(inter)
writeLines('Complete',file.path(out,'ANALYSIS_COMPLETE.txt'))
