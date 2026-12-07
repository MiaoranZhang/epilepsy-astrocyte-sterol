options(stringsAsFactors=FALSE,warn=1)
set.seed(20261012)
root<-Sys.getenv("STUDY_ROOT")
project<-file.path(root,'analysis_astro_lipid_perturb_v1_20260914')
src<-file.path(project,'93_bulk_GSE241219_72h_manuscript_figures_20261012/statistics_rerun')
out<-file.path(project,'94_bulk_lipid_synthesis_72h_vs_control_20261012')
.libPaths(c(file.path(root,'envs/R-4.4-library'),file.path(project,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(DESeq2);library(data.table);library(ggplot2);library(patchwork)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
for(d in c('figures','tables','qa','logs'))dir.create(file.path(out,d),showWarnings=FALSE,recursive=TRUE)

panel<-list(
 'Cholesterol / mevalonate synthesis'=c('HMGCR','IDI1','HMGCS1','PMVK','MVK','MVD','FDPS','FDFT1','SQLE','LSS',
 'CYP51','MSMO1','NSDHL','HSD17B7','EBP','TM7SF2','SC5D','DHCR7','DHCR24','LBR','ACAT2'),
 'Fatty-acid synthesis / modification'=c('FASN','ACACA','ACACB','ACLY','ACSS2','ELOVL1','ELOVL2','ELOVL3','ELOVL4',
 'ELOVL5','ELOVL6','ELOVL7','SCD1','SCD2','FADS1','FADS2'),
 'Glycerolipid / lipid-droplet metabolism'=c('GPAM','GPAT3','GPAT4','AGPAT1','AGPAT2','AGPAT3','AGPAT4','AGPAT5',
 'DGAT1','DGAT2','LPIN1','LPIN2','LPIN3','PLIN2','PLIN3','PLIN5','PNPLA2','LIPE','MGLL'),
 'Phospholipid / sphingolipid metabolism'=c('CHKA','CHKB','PCYT1A','PCYT1B','PCYT2','CEPT1','CHPT1','PEMT','PISD',
 'LPCAT1','LPCAT2','LPCAT3','LPCAT4','SPTLC1','SPTLC2','CERS1','CERS2','CERS3','CERS4','CERS5','CERS6',
 'DEGS1','SGMS1','SGMS2','UGCG','SMPD1','SMPD2','SMPD3','ASAH1','ASAH2'),
 'Fatty-acid oxidation'=c('CPT1A','CPT1B','CPT1C','CPT2','SLC25A20','ACADM','ACADL','ACADVL','ACADS',
 'ACAA1A','ACAA1B','ACAA2','ECI1','ECI2','HADH','HADHA','HADHB','ACOX1','ACOX2','ACOX3','HSD17B4','EHHADH'),
 'Lipid transport / sterol sensing'=c('APOE','ABCA1','ABCG1','CLU','PLTP','LDLR','LRP1','VLDLR','SCARB1','CD36',
 'SLC27A1','SLC27A2','SLC27A3','SLC27A4','SLC27A5','SLC27A6','FABP3','FABP5','FABP7','NPC1','NPC2',
 'STARD4','SOAT1','SOAT2','LIPA','CH25H','CYP46A1','SREBF1','SREBF2','SCAP','INSIG1','INSIG2','MBTPS1','MBTPS2'))
candidates<-data.table(program=rep(names(panel),lengths(panel)),lookup=unlist(panel,use.names=FALSE))
stopifnot(!anyDuplicated(candidates$lookup))
de<-fread(file.path(src,'tables/gene_differential_expression_all.tsv.gz'))[contrast=='SE_vs_Ctrl_72h']
de[,lookup:=toupper(gene)]
audit<-merge(candidates,de,by='lookup',all.x=TRUE,sort=FALSE)
audit[,selected:=!is.na(pvalue)&pvalue<.05&!is.na(log2FoldChange)&log2FoldChange<0]
audit[,reason:=ifelse(is.na(gene),'Not retained in expression-filtered model',
 ifelse(is.na(pvalue),'No estimable DESeq2 p',ifelse(selected,'Included: raw p < 0.05 and SE72 lower',
 ifelse(log2FoldChange>=0,'Not downregulated','Raw p >= 0.05'))))]
audit[,panel_order:=match(lookup,candidates$lookup)];setorder(audit,panel_order)
fwrite(audit,file.path(out,'tables/09_key_lipid_gene_candidate_screen_72h.csv'))
selected<-audit[selected==TRUE];stopifnot(nrow(selected)>0)
fwrite(selected,file.path(out,'tables/10_selected_down_lipid_gene_statistics_72h.csv'))
dds<-readRDS(file.path(src,'tables/GSE241219_metabolism_DESeq2.rds'))
meta<-as.data.table(as.data.frame(colData(dds)),keep.rownames='matrix_sample_label')
meta<-meta[time_h==72];meta[,group:=as.character(group)]
stopifnot(nrow(meta)==6L,all(table(meta$group)==3L))
norm<-counts(dds,normalized=TRUE)[selected$gene,meta$matrix_sample_label,drop=FALSE]
stopifnot(all(is.finite(norm)),all(norm>=0))
values<-as.data.table(as.table(norm));setnames(values,c('gene','matrix_sample_label','normalized_count'))
values[,gene:=as.character(gene)];values[,matrix_sample_label:=as.character(matrix_sample_label)]
values<-merge(values,meta[,.(matrix_sample_label,biological_unit,condition,group)],by='matrix_sample_label')
values<-merge(values,selected[,.(gene,program,pvalue,padj,log2FoldChange)],by='gene')
values[,condition_label:=factor(ifelse(group=='Ctrl72','Control','Epilepsy'),levels=c('Control','Epilepsy'))]
values[,plot_expression:=log2(normalized_count+1)]
fwrite(values,file.path(out,'tables/11_down_lipid_gene_boxplot_animal_values_72h.csv'))
fmtp<-function(p)if(p<.001)formatC(p,format='e',digits=2)else formatC(p,format='f',digits=4)
theme_set(theme_classic(base_family='Times New Roman',base_size=11)+theme(
 axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),
 axis.title=element_text(face='bold'),axis.text=element_text(face='bold',colour='black'),
 plot.title=element_text(face='bold'),plot.background=element_rect(fill='white',colour=NA)))
one_gene<-function(g){
 d<-values[gene==g];s<-selected[gene==g]
 ggplot(d,aes(condition_label,plot_expression,fill=condition_label))+
 geom_boxplot(width=.55,linewidth=.7,outlier.shape=NA,alpha=.35)+
 geom_point(aes(colour=condition_label),position=position_jitter(width=.075,height=0,seed=20261012),size=2.8)+
 scale_fill_manual(values=c('Control'='#1965B0','Epilepsy'='#DC050C'))+
 scale_colour_manual(values=c('Control'='#1965B0','Epilepsy'='#DC050C'))+
 scale_y_continuous(expand=expansion(mult=c(.1,.2)))+
 labs(title=g,subtitle=paste0('p = ',fmtp(s$pvalue),'\nlog2FC = ',sprintf('%.2f',s$log2FoldChange)),
 x=NULL,y=NULL)+theme(legend.position='none',plot.title=element_text(face='bold.italic',size=13),
 plot.subtitle=element_text(size=9.5),axis.text.x=element_text(size=10),axis.text.y=element_text(size=9),
 plot.margin=margin(8,8,8,8))
}
page_plot<-function(genes,title,subtitle){
 plots<-lapply(genes,one_gene)
 wrap_plots(plots,ncol=3,nrow=3)+plot_annotation(title=title,subtitle=subtitle,
 caption='72 h SE vs same-time normal control | 3 independent mice per group; every dot is one mouse.\nY: log2(DESeq2 size-factor-normalized counts + 1). Boxes: median/IQR; whiskers: 1.5 x IQR.\nLabels: unadjusted DESeq2 Wald p from original integer counts. Exploratory p-selected genes; not independent validation.',
 theme=theme(plot.title=element_text(family='Times New Roman',face='bold',size=15),
 plot.subtitle=element_text(family='Times New Roman',size=11),
 plot.caption=element_text(family='Times New Roman',size=8.5,hjust=0),
 plot.margin=margin(12,12,12,12)))
}
export_pages<-function(plots,name){
 cairo_pdf(file.path(out,'figures',paste0(name,'.pdf')),width=8.27,height=8.27,family='Times New Roman',onefile=TRUE)
 for(p in plots)print(p);dev.off()
 for(i in seq_along(plots)){
 png(file.path(out,'qa',paste0(name,'_page',i,'.png')),width=8.27,height=8.27,units='in',res=300,type='cairo-png',bg='white')
 print(plots[[i]]);dev.off()
 }
}

main_genes<-head(selected$gene,9)
export_pages(list(page_plot(main_genes,'Downregulated key lipid-metabolism genes at 72 h',
 'Raw p < 0.05 and SE72-Control72 log2FC < 0; fixed candidate-panel order')),
 '06_72h_down_key_lipid_genes_boxplot_square')
indexes<-split(seq_len(nrow(selected)),ceiling(seq_len(nrow(selected))/9))
allpages<-lapply(seq_along(indexes),function(i)page_plot(selected$gene[indexes[[i]]],
 '72 h: all qualifying genes in the fixed lipid panel',
 paste0('Page ',i,'/',length(indexes),' | ',nrow(selected),' qualifying genes; no passing genes omitted')))
export_pages(allpages,'07_72h_all_down_key_lipid_genes_boxplot_square')
fwrite(data.table(gene=main_genes,figure='06_main',panel_order=seq_along(main_genes)),
 file.path(out,'tables/12_main_boxplot_gene_order.csv'))
print(selected[,.(gene,program,log2FoldChange,pvalue,padj)])
cat('Canonical candidates:',nrow(candidates),'; selected:',nrow(selected),'; all selected with transcriptome BH <.05:',
 sum(selected$padj<.05,na.rm=TRUE),'\n')
capture.output(sessionInfo(),file=file.path(out,'logs/boxplot_sessionInfo.txt'))
writeLines(c('Scope: 72 h SE vs time-matched saline controls only; n=3/group; all six animals shown for every selected gene.',
 'Canonical candidate lipid enzyme/transport/sensing panel defined before consulting case-control p values.',
 'Selection: DESeq2 original raw-count Wald p <0.05 and log2FC <0. No fold-change magnitude/FDR cutoff added.',
 'Display: log2(size-factor-normalized counts+1); original Wald p not recalculated on transformed plot values.',
 'Main: first nine passing genes in fixed biological order. Supplement: every passing candidate, nine per square page.',
 'Full candidate screen, exclusions, original transcriptome BH padj and all six animal values are exported.',
 'Boxplots are descriptive at n=3/group. Shown p-selected genes are exploratory, not independent validation.',
 'Final PDFs have live Times New Roman text and vector marks. PNG is QA-only. User TNR/PDF requirements override generic font/SVG defaults.',
 'Specific-editor import behavior not tested.'),file.path(out,'qa/boxplot_contract_and_selection.txt'))
writeLines('Complete',file.path(out,'BOXPLOTS_COMPLETE.txt'))
