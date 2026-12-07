options(stringsAsFactors=FALSE,warn=1)
set.seed(20261012)
root<-Sys.getenv("STUDY_ROOT")
project<-file.path(root,'analysis_astro_lipid_perturb_v1_20260914')
out<-file.path(project,'94_bulk_lipid_synthesis_72h_vs_control_20261012')
src<-file.path(project,'93_bulk_GSE241219_72h_manuscript_figures_20261012/statistics_rerun')
for(d in c('tables','figures','qa','logs'))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(root,'envs/R-4.4-library'),file.path(project,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(fgsea);library(BiocParallel);library(ggplot2);library(patchwork)})
stopifnot(any(systemfonts::system_fonts()$family=='Times New Roman'),capabilities('cairo'))
BiocParallel::register(BiocParallel::SerialParam(),default=TRUE)

de<-fread(file.path(src,'tables/gene_differential_expression_all.tsv.gz'))
de<-de[contrast=='SE_vs_Ctrl_72h'];ranks<-de$stat;names(ranks)<-toupper(de$gene)
ranks<-sort(ranks[is.finite(ranks)&!duplicated(names(ranks))],decreasing=TRUE)
manifest<-fread(file.path(src,'tables/sample_manifest.tsv'));manifest72<-manifest[time_h==72]
stopifnot(nrow(manifest72)==6L,all(table(manifest72$group)==3L))
fwrite(manifest72,file.path(out,'tables/01_72h_sample_manifest.csv'))
read_sets<-function(name,source){
 f<-file.path(root,'resources/gene_sets/MSigDB_2026.1.Mm_mouse',name)
 x<-fread(cmd=paste('gzip -dc',shQuote(f)),select=c('gs_name','gs_description','gs_url','db_gene_symbol'))
 x[,source:=source];x
}
msig<-rbind(read_sets('GO_BP_native_mouse.tsv.gz','GO_BP'),read_sets('Reactome_native_mouse.tsv.gz','Reactome'))
lipid_pattern<-paste(c('LIPID','FATTY_ACID','FATTY_ACYL','CHOLESTEROL','STEROL','STEROID','TRIGLYCER','TRIACYLGLYCEROL',
 'PHOSPHOLIPID','PHOSPHATIDYL','SPHINGO','CERAMIDE','GLYCEROLIPID','GLYCEROPHOSPHOLIPID','GLYCOLIPID','LIPOPROTEIN',
 'EICOSANOID','PROSTAGLANDIN','PROSTANOID','THROMBOXANE','LEUKOTRIENE','ARACHIDON','ACYLGLYCEROL','BILE_ACID',
 'ISOPRENOID','TERPENOID','MEVALONATE','DOLICHOL','COENZYME_Q','UBIQUINONE','ACYL_COA','ENDOCANNABINOID'),collapse='|')
selected<-msig[grepl(lipid_pattern,gs_name)&grepl('BIOSYNTH|SYNTHESIS',gs_name)]
inventory<-unique(selected[,.(gs_name,source,gs_description,gs_url)])
inventory[,analysis_class:=ifelse(grepl('REGULATION',gs_name),'Regulatory gene sets',
 ifelse(grepl('N_GLYCAN|PROTEIN|DOLICHOL|ACYL_COA|FATTY_ACYL_COA',gs_name)&!grepl('LIPOPROTEIN',gs_name),
 'Related synthesis / activation','Direct biosynthetic programs'))]
sets<-lapply(split(toupper(selected$db_gene_symbol),selected$gs_name),unique)
measured<-lapply(sets,intersect,y=names(ranks))
inventory[,n_database_genes:=lengths(sets)[gs_name]]
inventory[,n_measured_genes:=lengths(measured)[gs_name]]
inventory[,coverage:=n_measured_genes/n_database_genes]
inventory[,test_status:=ifelse(n_measured_genes<10,'Not tested: fewer than 10 measured genes',
 ifelse(n_measured_genes>5000,'Not tested: more than 5000 measured genes','Tested'))]
fwrite(inventory,file.path(out,'tables/02_complete_lipid_synthesis_inventory.csv'))
fwrite(data.table(pathway_name=rep(names(sets),lengths(sets)),gene=unlist(sets,use.names=FALSE))[,measured:=gene%in%names(ranks)],
 file.path(out,'tables/03_complete_gene_set_membership.csv'))
use<-inventory[test_status=='Tested',gs_name]
cat('Named biosynthetic/regulatory sets:',nrow(inventory),'; testable:',length(use),'\n')
if(file.exists(file.path(out,'tables/04_72h_complete_synthesis_GSEA.csv'))){
 g<-as.data.frame(fread(file.path(out,'tables/04_72h_complete_synthesis_GSEA.csv')))
 stopifnot(setequal(g$pathway,use))
}else{
 g<-as.data.frame(fgseaMultilevel(pathways=measured[use],stats=ranks,minSize=10,maxSize=5000,eps=0,
  BPPARAM=BiocParallel::SerialParam()))
 g$leadingEdge<-vapply(g$leadingEdge,paste,character(1),collapse=';')
 g<-merge(g,as.data.frame(inventory),by.x='pathway',by.y='gs_name',sort=FALSE)
}
g$q_all_synthesis<-p.adjust(g$pval,method='BH')
g$q_class<-ave(g$pval,g$analysis_class,FUN=function(p)p.adjust(p,method='BH'))
g$direction<-ifelse(g$NES<0,'Lower in SE72 than Control72','Higher in SE72 than Control72')
g$contrast<-'SE72 vs time-matched Control72';g<-g[order(g$analysis_class,g$NES),]
fwrite(g,file.path(out,'tables/04_72h_complete_synthesis_GSEA.csv'))
fwrite(data.table(gene=names(ranks),Wald_statistic=unname(ranks)),file.path(out,'tables/05_72h_Wald_rank_universe.csv'))

old<-fread(file.path(src,'tables/pathway_GSEA_all.tsv'))
old[,q_previous_labeled_global_BH_actual_Holm:=padj_global]
old[,q_previous_labeled_category_BH_actual_Holm:=padj]
old[,padj_global:=p.adjust(pval,method='BH'),by=contrast]
old[,padj:=p.adjust(pval,method='BH'),by=.(contrast,metabolism_category)]
fwrite(old,file.path(out,'tables/06_previous_GSEA_corrected_BH_with_original_Holm.csv'))
demo<-c(.01,.04,.07)
stopifnot(isTRUE(all.equal(ave(demo,rep('a',3),FUN=p.adjust,method='BH'),p.adjust(demo,'holm'))))
fwrite(data.table(raw_p=demo,previous_ave=p.adjust(demo,'holm'),correct_BH=p.adjust(demo,'BH')),
 file.path(out,'qa/q_method_regression_test.csv'))
fmt<-function(p)ifelse(p<.001,formatC(p,format='e',digits=2),formatC(p,format='f',digits=3))
pretty<-function(s){s<-sub('^(GOBP_|REACTOME_)','',s);s<-tolower(gsub('_',' ',s));
 s<-sub('biosynthetic process','biosynthesis',s);paste0(toupper(substr(s,1,1)),substring(s,2))}
theme_set(theme_classic(base_family='Times New Roman',base_size=11)+theme(
 axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),
 axis.title=element_text(face='bold'),axis.text=element_text(face='bold',colour='black'),
 plot.title=element_text(face='bold',size=15),plot.subtitle=element_text(size=10),
 plot.caption=element_text(size=9,hjust=0),plot.background=element_rect(fill='white',colour=NA),
 legend.position='bottom',plot.margin=margin(12,12,12,12)))
draw_pages<-function(plots,name){
 cairo_pdf(file.path(out,'figures',paste0(name,'.pdf')),width=8.27,height=8.27,family='Times New Roman',onefile=TRUE)
 for(p in plots)print(p);dev.off()
 for(i in seq_along(plots)){
  png(file.path(out,'qa',paste0(name,'_page',i,'.png')),width=8.27,height=8.27,units='in',res=300,type='cairo-png',bg='white')
  print(plots[[i]]);dev.off()
 }
}
nes_plot<-function(d,title,subtitle){
 d<-d[order(d$NES),]
 repeated<-duplicated(d$display_label)|duplicated(d$display_label,fromLast=TRUE)
 d$display_label[repeated]<-paste0(d$display_label[repeated],' [',d$source[repeated],']')
 stopifnot(!anyDuplicated(d$display_label))
 d$label<-factor(d$display_label,levels=rev(d$display_label))
 d$dir<-ifelse(d$NES<0,'Lower in epilepsy','Higher in epilepsy')
 d$support<-ifelse(d$q_class<.05,'BH q < 0.05','BH q >= 0.05')
 d$stat_label<-paste0('p=',fmt(d$pval),'\nq=',fmt(d$q_class))
 ggplot(d,aes(NES,label))+geom_vline(xintercept=0,linewidth=.5,linetype='dashed',colour='#999999')+
  geom_segment(aes(x=0,xend=NES,yend=label,colour=dir),linewidth=1)+
  geom_point(aes(colour=dir,shape=support),size=3.6,stroke=1)+
  geom_text(aes(label=stat_label),x=2.55,hjust=0,size=3.4,family='Times New Roman')+
  scale_colour_manual(values=c('Lower in epilepsy'='#1965B0','Higher in epilepsy'='#CC3311'))+
  scale_shape_manual(values=c('BH q < 0.05'=16,'BH q >= 0.05'=1))+
  scale_x_continuous(breaks=c(-2,-1,0,1,2),limits=c(-2.8,4.1),expand=expansion(mult=c(0,.02)))+
  scale_y_discrete(labels=function(s)vapply(s,function(a)paste(strwrap(a,24),collapse='\n'),character(1)))+
  labs(title=title,subtitle=subtitle,x='Normalized enrichment score (NES)',y=NULL,colour=NULL,shape=NULL,
   caption='GSE241219 CA1 bulk RNA-seq | 72 h SE vs same-time control | 3 animals/group.\nDESeq2 Wald-ranked GSEA; q: BH within the named analysis class.\nBoth directions are shown. RNA programs are not measurements of lipid synthesis flux.')+
  guides(colour=guide_legend(order=1),shape=guide_legend(order=2))+
  theme(axis.text.y=element_text(size=10),legend.text=element_text(size=9),legend.box='vertical')
}
core_names<-c('REACTOME_LANOSTEROL_BIOSYNTHESIS','REACTOME_CHOLESTEROL_BIOSYNTHESIS',
 'GOBP_STEROL_BIOSYNTHETIC_PROCESS','GOBP_FATTY_ACID_BIOSYNTHETIC_PROCESS','GOBP_UNSATURATED_FATTY_ACID_BIOSYNTHETIC_PROCESS',
 'GOBP_NEUTRAL_LIPID_BIOSYNTHETIC_PROCESS','GOBP_GLYCEROLIPID_BIOSYNTHETIC_PROCESS','GOBP_PHOSPHOLIPID_BIOSYNTHETIC_PROCESS',
 'GOBP_SPHINGOLIPID_BIOSYNTHETIC_PROCESS','GOBP_CERAMIDE_BIOSYNTHETIC_PROCESS','GOBP_LIPID_BIOSYNTHETIC_PROCESS')
core<-g[match(core_names,g$pathway,nomatch=0),];core$display_label<-vapply(core$pathway,pretty,character(1))
fwrite(core,file.path(out,'tables/07_main_figure_source_data.csv'))
draw_pages(list(nes_plot(core,'72 h lipid biosynthetic programs',
 'SE versus time-matched normal control; overview of major synthesis branches')),'01_72h_lipid_synthesis_overview_square')
for(cl in unique(g$analysis_class)){
 d<-g[g$analysis_class==cl,];d$display_label<-vapply(d$pathway,pretty,character(1))
 pages<-split(seq_len(nrow(d)),ceiling(seq_len(nrow(d))/8))
 plots<-lapply(seq_along(pages),function(i)nes_plot(d[pages[[i]],],paste0('72 h: ',cl),
  paste0('Complete tested inventory | page ',i,'/',length(pages),' | ',nrow(d),' tests in this class')))
 nm<-switch(cl,'Direct biosynthetic programs'='02_all_direct_synthesis_square',
 'Related synthesis / activation'='03_related_synthesis_activation_square','Regulatory gene sets'='04_synthesis_regulatory_programs_square')
 draw_pages(plots,nm)
}
enrich<-lapply(c('REACTOME_LANOSTEROL_BIOSYNTHESIS','REACTOME_CHOLESTEROL_BIOSYNTHESIS'),function(s){
 d<-g[g$pathway==s,];p<-plotEnrichment(measured[[s]],ranks)+
 labs(title=pretty(s),subtitle=paste0('72 h SE vs normal control | NES=',sprintf('%.2f',d$NES),
 ' | p=',fmt(d$pval),' | BH q=',fmt(d$q_class)),x='Genes ranked by the SE72-Control72 Wald statistic',y='Running enrichment score')+
 theme(legend.position='none',axis.line=element_line(linewidth=.65),axis.ticks=element_line(linewidth=.5));p
})
draw_pages(list((enrich[[1]]/enrich[[2]])+plot_annotation(
 title='Sterol synthesis: negative enrichment at 72 h',
 caption='3 animals per group | Negative enrichment denotes lower transcript-level biosynthetic programs.\nInterpret together with the complete lipid-synthesis screen; no 72 h versus 36 h comparisons.',
 theme=theme(plot.title=element_text(family='Times New Roman',face='bold',size=15),
 plot.caption=element_text(family='Times New Roman',size=9)))),'05_sterol_GSEA_curves_square')
summary<-as.data.table(g)[,.(tested=.N,negative=sum(NES<0),positive=sum(NES>0),
 down_raw_p05=sum(NES<0&pval<.05),up_raw_p05=sum(NES>0&pval<.05),
 down_BH05=sum(NES<0&q_class<.05),up_BH05=sum(NES>0&q_class<.05)),by=analysis_class]
fwrite(summary,file.path(out,'tables/08_screen_summary.csv'));print(summary)
print(core[,c('pathway','NES','pval','q_class')],row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,'logs/sessionInfo.txt'))
writeLines(c('Contrast: 72 h SE vs same-time normal control only, 3 mice per group. Saved original-count DESeq2 ranks reused.',
 'Inventory: native mouse GO BP and Reactome lipid-related BIOSYNTH/SYNTHESIS names, no direction/p-value selection.',
 'Testability: 10 to 5000 expressed/ranked members. Coverage and untestable terms are retained in the inventory.',
 'Direct synthesis, regulatory sets and related synthesis/activation are interpreted separately. Regulatory NES is not synthesis flux.',
 'Primary q: BH within each named analysis class; q_all_synthesis: BH across all tested synthesis/regulatory/related terms.',
 'Old bulk GSEA code ave(..., FUN=p.adjust, method="BH") actually applied Holm, because method was a grouping argument.',
 'Corrected full old GSEA results preserve both old Holm columns; NES/raw p unchanged. Old figure BH labels should not be reused.',
 'Final dimensions 210 x 210 mm approximately; live Times New Roman text and vector marks. QA-only PNGs generated by R.',
 'User PDF-only/TNR contract overrides generic skill Arial/SVG defaults. Specific-editor import behavior not tested.',
 'No original data or old results overwritten.'),file.path(out,'README_EN.txt'))
writeLines('Complete',file.path(out,'COMPLETE.txt'))
