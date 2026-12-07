options(stringsAsFactors=FALSE,warn=1)
root<-Sys.getenv("STUDY_ROOT")
project<-file.path(root,'analysis_astro_lipid_perturb_v1_20260914')
out<-file.path(project,'93_bulk_GSE241219_72h_manuscript_figures_20261012/statistics_rerun')
for(d in c('tables','logs'))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(root,'envs/R-4.4-library'),file.path(project,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(DESeq2);library(fgsea);library(BiocParallel)})
set.seed(20260918)

BiocParallel::register(BiocParallel::SerialParam(),default=TRUE)
cat('Reading original counts and fixed sample metadata\n')
counts0<-read.delim(file.path(root,'geo/GSE241219/suppl/GSE241219_exprMatrix.tsv.gz'),row.names=1,check.names=FALSE)
ann<-read.delim(file.path(root,'analysis_v2_20260911/datasets/GSE241219/tables/feature_annotation.tsv'),check.names=FALSE)
meta<-read.delim(file.path(root,'metadata/pilot/sample_maps/GSE241219_sample_map.tsv'),check.names=FALSE)
meta<-meta[tolower(as.character(meta$include_primary_matched_time))%in%c('true','1'),]
meta$matrix_sample_label<-as.character(meta$matrix_sample_label);meta$time_h<-as.integer(meta$time_h)
levels_group<-c('Ctrl12','SE12','Ctrl36','SE36','Ctrl72','SE72')
meta$group<-factor(paste0(ifelse(meta$condition=='pilocarpine_SE','SE','Ctrl'),meta$time_h),levels=levels_group)
rownames(meta)<-meta$matrix_sample_label
stopifnot(nrow(meta)==18L,all(table(meta$group)==3L),all(meta$matrix_sample_label%in%colnames(counts0)))
counts0<-counts0[,meta$matrix_sample_label,drop=FALSE]
symbols<-unname(setNames(ann$mouse_gene_symbol,ann$feature_id)[rownames(counts0)])
keep<-!is.na(symbols)&symbols!='';counts<-rowsum(as.matrix(counts0[keep,,drop=FALSE]),group=symbols[keep],reorder=FALSE)
storage.mode(counts)<-'integer';rm(counts0);gc(FALSE)
manifest<-meta[,c('geo_accession','matrix_sample_label','biological_unit','condition','group','time_h','brain_region','species','strain','replicate_label')]
write.table(manifest,file.path(out,'tables/sample_manifest.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
cat('DESeq2: six groups, all 18 prespecified animals\n')
dds<-DESeqDataSetFromMatrix(countData=counts,colData=meta,design=~0+group)
filter<-rowSums(counts(dds)>=10)>=3;dds<-dds[filter,];dds<-DESeq(dds,quiet=TRUE)
vsd<-vst(dds,blind=FALSE)
saveRDS(dds,file.path(out,'tables/GSE241219_metabolism_DESeq2.rds'),compress=TRUE)
saveRDS(vsd,file.path(out,'tables/GSE241219_VST.rds'),compress=TRUE)
write.table(data.frame(matrix_sample_label=colnames(dds),group=colData(dds)$group,condition=colData(dds)$condition,
 time_h=colData(dds)$time_h,raw_library_size=colSums(counts(dds)),DESeq2_size_factor=sizeFactors(dds)),
 file.path(out,'tables/sample_QC_library_sizes.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
coef_for<-function(g){v<-grep(paste0('group',g,'$'),resultsNames(dds),value=TRUE);stopifnot(length(v)==1);v}
contrasts<-list(SE_vs_Ctrl_12h=c(SE12=1,Ctrl12=-1),SE_vs_Ctrl_36h=c(SE36=1,Ctrl36=-1),SE_vs_Ctrl_72h=c(SE72=1,Ctrl72=-1),
 SE_36h_vs_12h=c(SE36=1,SE12=-1),SE_72h_vs_12h=c(SE72=1,SE12=-1),SE_72h_vs_36h=c(SE72=1,SE36=-1),
 Interaction_36h_vs_12h=c(SE36=1,Ctrl36=-1,SE12=-1,Ctrl12=1),Interaction_72h_vs_12h=c(SE72=1,Ctrl72=-1,SE12=-1,Ctrl12=1),
 Interaction_72h_vs_36h=c(SE72=1,Ctrl72=-1,SE36=-1,Ctrl36=1))
contrast_class<-setNames(c(rep('SE_vs_time_matched_control',3),rep('SE_direct_time_pair',3),rep('time_by_treatment_interaction',3)),names(contrasts))
numeric_contrast<-function(w){v<-setNames(rep(0,length(resultsNames(dds))),resultsNames(dds));for(g in names(w))v[coef_for(g)]<-w[g];unname(v)}
de_list<-lapply(names(contrasts),function(con){
 x<-as.data.frame(results(dds,contrast=numeric_contrast(contrasts[[con]]),independentFiltering=TRUE,alpha=.05))
 x$gene<-rownames(x);x$contrast<-con;x$contrast_class<-contrast_class[con]
 x$significant<-!is.na(x$padj)&x$padj<.05&abs(x$log2FoldChange)>=log2(1.5)
 x[,c('contrast','contrast_class','gene','baseMean','log2FoldChange','lfcSE','stat','pvalue','padj','significant')]
});names(de_list)<-names(contrasts);de<-do.call(rbind,de_list)
write.table(de,gzfile(file.path(out,'tables/gene_differential_expression_all.tsv.gz')),sep='\t',quote=FALSE,row.names=FALSE)
write.table(de[de$significant,],file.path(out,'tables/gene_differential_expression_significant.tsv'),sep='\t',quote=FALSE,row.names=FALSE)

read_sets<-function(file,source){x<-read.delim(file,check.names=FALSE);x<-x[,c('gs_name','gs_description','gs_url','db_gene_symbol')];x$source<-source;x}
folder<-file.path(root,'resources/gene_sets/MSigDB_2026.1.Mm_mouse')
msig<-rbind(read_sets(file.path(folder,'Reactome_native_mouse.tsv.gz'),'Reactome'),read_sets(file.path(folder,'GO_BP_native_mouse.tsv.gz'),'GO_BP'))
msig$upper_name<-toupper(msig$gs_name)
patterns<-list(
 carbohydrate=paste(c('CARBOHYDRATE','GLUCOSE','GLYCOLYSIS','GLYCOLYTIC','GLUCONEOGEN','GLYCOGEN','PENTOSE','FRUCTOSE','GALACTOSE','PYRUVATE','LACTATE','HEX(OSE|OSAMINE)','TRICARBOXYLIC','CITRIC_ACID','TCA_CYCLE','SUGAR','MONOSACCHARIDE','OLIGOSACCHARIDE'),collapse='|'),
 lipid=paste(c('LIPID','FATTY_ACID','CHOLESTEROL','STEROL','TRIGLYCER','TRIACYLGLYCEROL','PHOSPHOLIPID','SPHINGO','CERAMIDE','GLYCEROLIPID','LIPOPROTEIN','BETA_OXIDATION','EICOSANOID','PROSTAGLANDIN','ARACHIDON','ACYLGLYCEROL','BILE_ACID','KETONE_BODY','ACYL_COA'),collapse='|'),
 amino_acid=paste(c('AMINO_ACID','(^|_)(ARGININE|PROLINE|GLUTAMATE|GLUTAMINE|GLYCINE|SERINE|THREONINE|CYSTEINE|METHIONINE|TYROSINE|PHENYLALANINE|TRYPTOPHAN|HISTIDINE|LYSINE|LEUCINE|ISOLEUCINE|VALINE|ASPARTATE|ASPARAGINE|ORNITHINE)(_|$)','BRANCHED_CHAIN','UREA_CYCLE'),collapse='|'))
classification<-do.call(rbind,lapply(names(patterns),function(cat){x<-msig[grepl(patterns[[cat]],msig$upper_name),];x<-x[grepl('METABOL|BIOSYNTH|CATABOL|DEGRAD|OXID|SYNTHESIS|TRANSPORT|HOMEOSTAS|GLYCOLYSIS|GLYCOLYTIC|GLUCONEOGEN|TCA_CYCLE|CITRIC_ACID|UREA_CYCLE',x$upper_name),];x$metabolism_category<-cat;x}))
classification<-unique(classification);classification$key<-paste(classification$metabolism_category,classification$source,classification$gs_name,sep='::')
pathways<-lapply(split(toupper(classification$db_gene_symbol),classification$key),unique)
pathways<-pathways[lengths(pathways)>=10&lengths(pathways)<=500]
run_gsea<-function(tab,con,drop=NA_character_){
 ranks<-tab$stat;names(ranks)<-toupper(tab$gene);ranks<-ranks[is.finite(ranks)];ranks<-sort(ranks[!duplicated(names(ranks))],decreasing=TRUE)
 f<-as.data.frame(fgsea::fgseaMultilevel(pathways=pathways,stats=ranks,minSize=10,maxSize=500,eps=0,BPPARAM=BiocParallel::SerialParam()))
 p<-strsplit(f$pathway,'::',fixed=TRUE);f$metabolism_category<-vapply(p,`[`,character(1),1);f$source<-vapply(p,`[`,character(1),2)
 f$pathway_name<-vapply(p,function(v)paste(v[-c(1,2)],collapse='::'),character(1));f$contrast<-con;f$contrast_class<-contrast_class[con]
 f$direction<-ifelse(f$NES>0,'higher_in_numerator','lower_in_numerator');f$leadingEdge<-vapply(f$leadingEdge,paste,character(1),collapse=';')
 f$dropped_sample<-drop
 f[,c('contrast','contrast_class','metabolism_category','source','pathway_name','size','ES','NES','pval','padj','log2err','direction','leadingEdge','dropped_sample')]
}
gs<-list()
for(con in names(de_list)){cat('GSEA primary:',con,'\n');gs[[con]]<-run_gsea(de_list[[con]],con)}
gs<-do.call(rbind,gs)
gs$padj_global<-ave(gs$pval,gs$contrast,FUN=function(p)p.adjust(p,method='BH'))
gs$padj<-ave(gs$pval,interaction(gs$contrast,gs$metabolism_category,drop=TRUE),FUN=function(p)p.adjust(p,method='BH'))
write.table(gs,file.path(out,'tables/pathway_GSEA_all.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(gs[gs$padj_global<.05,],file.path(out,'tables/pathway_GSEA_significant_global.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
inventory<-unique(classification[,c('metabolism_category','source','gs_name','gs_description','gs_url')])
write.table(inventory,file.path(out,'tables/metabolism_gene_set_inventory.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
cat('Primary analysis complete; targeted 72 h sample sensitivity\n')
sens<-list();focus_con<-c('SE_vs_Ctrl_72h','SE_72h_vs_36h','Interaction_72h_vs_36h')
for(drop in c('168','169')){
 stopifnot(drop%in%colnames(dds))
 keep<-colnames(dds)!=drop;m<-as.data.frame(colData(dds)[keep,,drop=FALSE]);m$group<-factor(m$group,levels=levels_group)
 d<-DESeqDataSetFromMatrix(countData=counts(dds)[,keep,drop=FALSE],colData=m,design=~0+group);d<-DESeq(d,quiet=TRUE)
 for(con in focus_con){cat('Sensitivity drop',drop,':',con,'\n');t<-as.data.frame(results(d,contrast=numeric_contrast(contrasts[[con]]),independentFiltering=TRUE,alpha=.05));t$gene<-rownames(t);sens[[length(sens)+1L]]<-run_gsea(t,con,drop)}
}
sens<-do.call(rbind,sens);sens$padj_global<-ave(sens$pval,interaction(sens$contrast,sens$dropped_sample,drop=TRUE),FUN=function(p)p.adjust(p,method='BH'))
write.table(sens,file.path(out,'tables/pathway_GSEA_Ctrl72_sample_sensitivity.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(data.frame(metric=c('Input animals','Animals per time-condition','Retained expressed genes','Primary contrasts','Sensitivity contrasts'),
 value=c(nrow(meta),3,nrow(dds),length(contrasts),2*length(focus_con))),file.path(out,'tables/rerun_design_summary.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,'logs/sessionInfo.txt'))
writeLines(c('Completed: original-count DESeq2 and original-snapshot preranked GSEA rerun.',
 'All 18 primary samples retained. Same six-group design, expression filter, contrasts and metabolic-set rules.',
 'Original seed 20260918; serial fgseaMultilevel execution. Monte Carlo NES/q may differ slightly from a previous parallel run.',
 'Sensitivity refits omit Ctrl72 sample 168 or 169 separately, for three prespecified 72 h contrasts only.',
 'No original analysis files overwritten.'),file.path(out,'RERUN_COMPLETE.txt'))
cat('Rerun complete\n')
