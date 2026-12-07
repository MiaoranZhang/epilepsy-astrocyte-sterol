options(stringsAsFactors=FALSE,warn=1)
set.seed(20261105)
root <- Sys.getenv("STUDY_PROJECT")
out <- file.path(root,'197_Figure5CD_exact31_20261105')
for(d in c('tables','objects','figures','qa','logs','scripts'))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(root,'60_full_CellChat_20261002/software/R_libs_4.4'),file.path(root,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(edgeR);library(jsonlite);library(grid);library(systemfonts)})
stopifnot(any(system_fonts()$family=='Times New Roman'))
pb <- readRDS(file.path(root,'110_R2_case_control_composition_Dorothea_20261014/objects/R2_verified_31_animal_pseudobulk.rds'))
ref <- readRDS(file.path(root,'22_astro_nonharmony_methods_20260927/29_astro_lipid_followup_20260929/objects/reference_all_celltype_animal_pseudobulk.rds'))
meta <- as.data.frame(pb$metadata)
stopifnot(nrow(meta)==31,!anyDuplicated(meta$unit_id),identical(meta$unit_id,colnames(pb$counts)))
meta$stage<-factor(meta$stage,c('4d','3w','6w'));meta$condition<-factor(meta$condition,c('control','epilepsy'))
registry <- fread(file.path(root,'170_R2_neuron_genomewide_association_20261027/tables/01_R2_predictors_and_author_sample_registry.csv'))
stopifnot(setequal(meta$unit_id,registry$unit_id))
zscore <- function(x){stopifnot(all(is.finite(x)),sd(x)>0);as.numeric(scale(x))}
score <- function(counts,sets) {
  lcpm<-cpm(calcNormFactors(DGEList(counts),method='TMM'),log=TRUE,prior.count=2)
  fmap<-setNames(rownames(lcpm),toupper(rownames(lcpm)))
  values<-list();inv<-list()
  for(nm in names(sets)) {
    ff<-unique(unname(fmap[toupper(sets[[nm]])]));ff<-ff[!is.na(ff)]
    stopifnot(length(ff)>=2)
    zz<-t(scale(t(lcpm[ff,,drop=FALSE])));zz[!is.finite(zz)]<-0
    values[[nm]]<-colMeans(zz)
    inv[[nm]]<-data.table(program=nm,gene=sets[[nm]],feature_id=unname(fmap[toupper(sets[[nm]])]))
  }
  list(scores=as.data.frame(values),inventory=rbindlist(inv),logCPM=lcpm)
}
expressions<-parse(file.path(root,'7_03_support_R2_composition_withinstate_downstream.R'))
for(e in expressions)if(is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&as.character(e[[2]])=='extract_kegg_symbols')eval(e)
chol<-c('Hmgcr','Hmgcs1','Mvk','Mvd','Idi1','Fdps','Fdft1','Sqle','Cyp51','Msmo1','Dhcr7','Dhcr24')
r2<-score(pb$counts,list(Cholesterol12=chol))
meta$Cholesterol12<-r2$scores$Cholesterol12;meta$x<-zscore(meta$Cholesterol12)
sets<-list(Synaptic_vesicle=extract_kegg_symbols(file.path(root,'79_IGF1_SREBF2_mechanistic_closure_20261006/data/mmu04721.txt')),
 Glutamatergic_synapse=extract_kegg_symbols(file.path(root,'79_IGF1_SREBF2_mechanistic_closure_20261006/data/mmu04724.txt')),
 Long_term_potentiation=extract_kegg_symbols(file.path(root,'79_IGF1_SREBF2_mechanistic_closure_20261006/data/mmu04720.txt')))
extract_ct <- function(ct) {
  jj<-which(ref$metadata$broad_celltype==ct & ref$metadata$unit_id%in%meta$unit_id)
  nm<-as.data.frame(ref$metadata[jj,,drop=FALSE]);ord<-match(meta$unit_id,nm$unit_id)
  stopifnot(nrow(nm)==31,!anyNA(ord),!anyDuplicated(nm$unit_id))
  jj<-jj[ord];nm<-nm[ord,,drop=FALSE]
  stopifnot(identical(nm$unit_id,meta$unit_id),all(nm$condition==as.character(meta$condition)),all(nm$timepoint==as.character(meta$stage)))
  cnt<-as.matrix(ref$counts[,jj,drop=FALSE]);colnames(cnt)<-meta$unit_id
  list(counts=cnt,meta=nm)
}
inflammation<-c('Il1b','Tnf','Nfkbia','Cxcl10','Isg15','Ifit1','Irf7','Stat1','Ccl2','Ccl3','C1qa','C1qb','C1qc')
mg<-extract_ct('Microglia');ims<-score(mg$counts,list(Microglial_inflammation=inflammation))
meta$inflammation_z<-zscore(ims$scores$Microglial_inflammation)
fwrite(data.table(meta,microglia_cells=mg$meta$n_cells),file.path(out,'tables/01_exact31_registry_and_R2_predictor.csv'))
inventories<-list(R2=transform(r2$inventory,celltype='R2'),Microglia=transform(ims$inventory,celltype='Microglia'))
effects<-points<-loo<-models<-score_tables<-list();ctypes<-c('Excitatory_neuron','Inhibitory_neuron')
for(ct in ctypes) {
  nn<-extract_ct(ct);stopifnot(all(nn$meta$n_cells>=10))
  ns<-score(nn$counts,sets);inventories[[ct]]<-transform(ns$inventory,celltype=ct)
  d<-meta;d$neuron_complexity<-nn$meta$mean_log1p_nFeature;d$neuron_cells<-nn$meta$n_cells
  d$synaptic<-zscore(ns$scores$Synaptic_vesicle)
  d$glutplastic<-zscore(rowMeans(cbind(zscore(ns$scores$Glutamatergic_synapse),zscore(ns$scores$Long_term_potentiation))))
  stopifnot(all(complete.cases(d[,c('x','stage','condition','inflammation_z','neuron_complexity','synaptic','glutplastic')])))
  score_tables[[ct]]<-data.table(celltype=ct,d)
  for(program in c('Synaptic vesicle','Glutamatergic / plasticity')) {
    id<-paste(ct,program);response<-if(program=='Synaptic vesicle')'synaptic'else'glutplastic'
    f<-lm(reformulate(c('x','stage','condition','inflammation_z','neuron_complexity'),response),data=d)
    stopifnot(nobs(f)==31,qr(model.matrix(f))$rank==ncol(model.matrix(f)))
    co<-summary(f)$coefficients['x',];ci<-confint(f,'x')
    X<-model.matrix(f);A<-solve(crossprod(X));u<-residuals(f)/(1-hatvalues(f))
    V<-A%*%crossprod(X,X*as.numeric(u^2))%*%A
    se3<-sqrt(V['x','x']);p3<-2*pt(-abs(co[1]/se3),df.residual(f))
    nuis<-c('stage','condition','inflammation_z','neuron_complexity')
    xr<-residuals(lm(reformulate(nuis,'x'),data=d));yr<-residuals(lm(reformulate(nuis,response),data=d))
    slope<-sum(xr*yr)/sum(xr*xr);stopifnot(abs(slope-co[1])<1e-10)
    effects[[id]]<-data.table(id,celltype=ct,program,n=31,n_control=sum(d$condition=='control'),n_case=sum(d$condition=='epilepsy'),
      beta=co[1],ci_lo=ci[1],ci_hi=ci[2],p=co[4],HC3_p=p3,df=df.residual(f),max_leverage=max(hatvalues(f)),FWL_slope=slope)
    points[[id]]<-data.table(id,celltype=ct,program,unit_id=d$unit_id,condition=as.character(d$condition),stage=as.character(d$stage),x_residual=xr,y_residual=yr)
    loo[[id]]<-rbindlist(lapply(seq_len(nrow(d)),function(i){q<-lm(formula(f),data=d[-i,,drop=FALSE]);v<-summary(q)$coefficients['x',];data.table(id,removed_unit=d$unit_id[i],beta=v[1],p=v[4])}))
    models[[id]]<-f
  }
}
eff<-rbindlist(effects);eff[,q_BH4:=p.adjust(p,'BH')];eff[,q_HC3_BH4:=p.adjust(HC3_p,'BH')]
pts<-rbindlist(points)
stopifnot(nrow(eff)==4,nrow(pts)==124,all(eff$n==31))
fwrite(eff,file.path(out,'tables/02_four_primary_associations_exact31.csv'))
fwrite(pts,file.path(out,'tables/03_adjusted_scatter_all124_points.csv'))
fwrite(rbindlist(score_tables),file.path(out,'tables/04_scores_covariates_and_neuron_counts.csv'))
fwrite(rbindlist(inventories),file.path(out,'tables/05_unchanged_gene_set_inventory.csv'))
fwrite(rbindlist(loo),file.path(out,'tables/06_leave_one_sample_out_audit.csv'))
old<-fread(file.path(root,'147_R2_neuronal_program_visualization_20261019/tables/01_four_requested_effects.csv'))
comparison<-merge(eff,old[,.(celltype,program=gsub('Glutamatergic/plasticity','Glutamatergic / plasticity',program,fixed=TRUE),old_n=n,old_beta=beta,old_p=p)],by=c('celltype','program'),all.x=TRUE,sort=FALSE)
fwrite(comparison,file.path(out,'tables/07_old25_vs_exact31_comparison.csv'))
saveRDS(list(effects=eff,points=pts,models=models,scores=score_tables,registry=meta,LOO=rbindlist(loo)),file.path(out,'objects/exact31_results.rds'))
write_json(list(status='PASS_ANALYSIS',n=31,controls=14,cases=17,each_model_n=eff$n,points=124,
 registry_matches_Figure5EF=TRUE,unit='Full author-defined sample IDs; no suffix removal or aggregation. Not automatically independently verified animals.',
 predictor='12-gene mean of gene-wise z-standardized TMM log2 CPM; standardized across31 samples.',
 neuronal_scores='Original complete KEGG sets retained; no custom small synaptic panel.',
 model='standardized neuronal score ~ standardized R2 Cholesterol12 + stage + condition + microglial inflammation + neuronal RNA complexity',
 fixed_before_results=c('31 full IDs','12 predictor genes','3 neuronal KEGG sets','13 inflammation genes','4 OLS comparisons','BH4','HC3 and leave-one-out sensitivity'),
 microglia_min_cells=min(mg$meta$n_cells),missing_covariates=0,selected_for_significance=FALSE,all_data_server_only=TRUE),
 file.path(out,'qa/analysis_contract.json'),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'logs/sessionInfo.txt'))
cat('EXACT31_ANALYSIS_COMPLETE\n');print(eff);print(comparison)
