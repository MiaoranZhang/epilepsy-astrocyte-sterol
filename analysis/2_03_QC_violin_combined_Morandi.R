options(stringsAsFactors=FALSE,warn=1)
project<-Sys.getenv("STUDY_PROJECT")
src<-file.path(project,'13_integrated_seurat_20260920/tables/cell_metadata_before_after_qc.csv.gz')
out<-file.path(project,'98_QC_violin_combined_Morandi_20261013')
for(d in c('figures','tables','source_data','qa','logs'))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(dirname(project),'envs/R-4.4-library'),file.path(project,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
q<-fread(src,select=c('cell_id','dataset','timepoint','sample_id','condition','qc_stage','nCount_RNA','nFeature_RNA','percent.mt'))
input_rows<-nrow(q)
q<-q[dataset%in%c('Dryad_4d','GSE306031_3w6w')&timepoint%in%c('4d','3w','6w')]
stopifnot(all(is.finite(q$nCount_RNA)),all(is.finite(q$nFeature_RNA)),all(is.finite(q$percent.mt)),
 all(q$nCount_RNA>=0),all(q$nFeature_RNA>=0),all(q$percent.mt>=0),!anyNA(q$sample_id),!anyNA(q$condition))
q[,sample_key:=paste(dataset,timepoint,sample_id,sep='::')]
q[,condition_label:=factor(ifelse(condition=='control','Control','Epilepsy'),levels=c('Control','Epilepsy'))]
q[,qc_stage:=factor(qc_stage,levels=c('Before QC','After QC'))]
q[,stage_order:=match(timepoint,c('4d','3w','6w'))]
samples<-unique(q[,.(sample_key,sample_id,dataset,timepoint,condition,condition_label,stage_order)])
setorder(samples,condition_label,stage_order,sample_id)
stopifnot(nrow(samples)==40L,!anyDuplicated(samples$sample_key),all(table(q$qc_stage)==c(210639L,207245L)))
before<-q[qc_stage=='Before QC',cell_id];after<-q[qc_stage=='After QC',cell_id]
stopifnot(!anyDuplicated(before),!anyDuplicated(after),all(after%in%before))
q[,sample_key:=factor(sample_key,levels=samples$sample_key)]
samples[,sample_position:=seq_len(.N),by=condition_label]
bands<-samples[,.(mid=mean(sample_position),start=min(sample_position),end=max(sample_position)),by=.(condition_label,timepoint)]
bands[,label:=c('4d'='4 d','3w'='3 w','6w'='6 w')[timepoint]]
boundaries<-bands[,.(x=end[end<max(end)]+.5),by=condition_label]

retention<-q[,.(n_nuclei=.N),by=.(dataset,timepoint,condition,sample_id,sample_key,qc_stage)]
fwrite(retention,file.path(out,'tables/01_QC_retention_per_sample.csv'))
fwrite(q[,.(n_nuclei=.N,n_samples=uniqueN(sample_key)),by=.(dataset,timepoint,condition,qc_stage)],
 file.path(out,'tables/02_QC_retention_source_condition.csv'))
fwrite(samples,file.path(out,'tables/03_sample_order_and_group_mapping.csv'))
metrics<-c('nCount_RNA','nFeature_RNA','percent.mt')
long<-melt(q,id.vars=c('cell_id','dataset','timepoint','sample_id','sample_key','condition','condition_label','qc_stage'),
 measure.vars=metrics,variable.name='metric',value.name='raw_value')
long[,plot_value:=ifelse(metric%in%c('nCount_RNA','nFeature_RNA'),log10(raw_value+1),raw_value)]
stopifnot(nrow(long)==3L*nrow(q),all(is.finite(long$plot_value)))
fwrite(long,file.path(out,'source_data/04_QC_all_cells_long.csv.gz'))
summary<-long[,.(n_nuclei=.N,median_raw=median(raw_value),median_plot=median(plot_value),
 q25_plot=quantile(plot_value,.25),q75_plot=quantile(plot_value,.75)),by=.(sample_key,sample_id,condition_label,timepoint,qc_stage,metric)]
fwrite(summary,file.path(out,'tables/05_QC_distribution_summary.csv'))
palette<-c('Before QC'='#CBC3B9','After QC'='#8FA39A')
rgb<-t(col2rgb(palette))/255
saturation<-apply(rgb,1,function(c){a<-max(c);if(a==0)0 else(max(c)-min(c))/a})
fwrite(data.table(QC_state=names(palette),hex=unname(palette),HSV_saturation=unname(saturation)),
 file.path(out,'tables/06_Morandi_palette.csv'))
stopifnot(all(saturation<.2))
theme_set(theme_classic(base_family='Times New Roman',base_size=10)+theme(
 axis.line=element_line(linewidth=.8,colour='black'),axis.ticks=element_line(linewidth=.6),
 axis.title=element_text(face='bold'),axis.text=element_text(face='bold',colour='black'),
 strip.background=element_rect(fill='#F1F0ED',colour=NA),strip.text=element_text(face='bold',size=11),
 plot.title=element_text(face='bold',size=12),plot.tag=element_text(face='bold',size=15),
 legend.position='bottom',plot.background=element_rect(fill='white',colour=NA),
 panel.spacing.x=grid::unit(5,'mm')))
labmap<-setNames(samples$sample_id,samples$sample_key)
make_row<-function(metric_name,title,ylabel){
 d<-long[metric==metric_name]
 p<-ggplot(d,aes(sample_key,plot_value,fill=qc_stage))+
  geom_violin(position=position_dodge(width=.8),width=.75,trim=TRUE,scale='width',
   linewidth=.25,colour='#393936')+
  stat_summary(fun=median,geom='point',shape=16,size=.6,colour='black',position=position_dodge(width=.8))+
  facet_grid(~condition_label,scales='free_x',space='free_x')+
  scale_fill_manual(values=palette,drop=FALSE)+
  scale_x_discrete(labels=labmap)+
  scale_y_continuous(expand=expansion(mult=c(.04,.15)),n.breaks=4)+
  geom_vline(data=boundaries,aes(xintercept=x),inherit.aes=FALSE,linewidth=.3,linetype='dotted',colour='#B4B0AA')+
  geom_text(data=bands,aes(x=mid,y=Inf,label=label),inherit.aes=FALSE,
   family='Times New Roman',fontface='bold',colour='#69665F',size=2.8,vjust=1.15)+
  labs(title=title,y=ylabel,x=NULL,fill=NULL)+
  theme(axis.text.x=element_text(size=6.3,angle=65,hjust=1,vjust=1),axis.text.y=element_text(size=9),
   axis.title.y=element_text(size=10),plot.margin=margin(7,7,4,7))
 p
}
p1<-make_row('nCount_RNA','UMI counts','log10(UMIs + 1)')
p2<-make_row('nFeature_RNA','Detected genes','log10(genes + 1)')
p3<-make_row('percent.mt','Mitochondrial fraction','Mitochondrial RNA (%)')
fig<-(p1/p2/p3)+plot_layout(guides='collect')+
 plot_annotation(title='Combined before-and-after QC',tag_levels='A',
  subtitle='Dryad 4 d + GSE306031 3/6 w | all 40 sample/library units; no cell subsampling',
  caption='Paired violins: before / after additional filtering; black dots: medians; widths normalized per violin.\nAll nuclei are retained in the plot: 210,639 before and 207,245 after QC. Public inputs may already have author QC.\nLibrary-level QC display, not an animal-level disease test. No QC thresholds or new filtering applied.',
  theme=theme(plot.title=element_text(family='Times New Roman',size=15,face='bold'),
   plot.subtitle=element_text(family='Times New Roman',size=10),
   plot.caption=element_text(family='Times New Roman',size=8.5,hjust=0))) & theme(legend.position='bottom')
grDevices::cairo_pdf(file.path(out,'figures/QC_violin_Dryad_GSE306031_combined_Morandi.pdf'),
 width=8.27,height=8.27,family='Times New Roman')
print(fig);dev.off()
grDevices::png(file.path(out,'qa/QC_violin_Dryad_GSE306031_combined_Morandi.png'),
 width=8.27,height=8.27,units='in',res=300,type='cairo-png',bg='white')
print(fig);dev.off()
writeLines(c('Layout and color revision only: no new QC, doublet filtering, normalization or inclusion changes.',
 'Same original QC data as requested files in dataset19 (copies of dataset18 figures).',
 'Only Dryad4d, GSE3060313w and6w; GSE14356012w excluded as explicitly out of scope.',
 'Three metric rows, condition columns; samples continuous4d,3w,6w within condition. Not split by dataset.',
 '40 library/sample units; all210639 pre and207245 post nuclei. No cell sampling or final layer rasterization.',
 'All post cells confirmed to belong to pre set; no duplicated cell IDs within a QC state; finite QC metrics.',
 'nCount/nFeature plot log10(value+1); mitochondrial percentage untransformed, matching original plots.',
 'Black dots median. Each violin width normalized (not proportional to sample nucleus count). No p-values.',
 'Source before QC is the available public-input baseline; Dryad counts unchanged by additional filtering.',
 'Before pale gray-beige CBC3B9, after sage8FA39A; both HSV saturation below0.2.',
 'Final square210x210mm approximately, Times New Roman, live editable text and vector marks. PNG QA only.',
 'User Morandi/TNR/PDF-only overrides skill default saturated-blue,Arial,SVG. Editor import behavior not tested.',
 paste0('Original full metadata rows=',input_rows,'; scoped rows=',nrow(q),'; long metric rows=',nrow(long)),
 'Full per-cell long source data kept on server under source_data; delivery only contains PDFs, preview and compact summaries.'),
 file.path(out,'README_EN.txt'))
capture.output(sessionInfo(),file=file.path(out,'logs/sessionInfo.txt'))
print(table(q$qc_stage));print(samples[,.(n_samples=.N),by=condition_label]);print(saturation)
writeLines('Complete',file.path(out,'COMPLETE.txt'))
