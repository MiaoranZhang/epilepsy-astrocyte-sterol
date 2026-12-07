options(stringsAsFactors=FALSE,warn=1)
project<-Sys.getenv("STUDY_PROJECT")
out<-file.path(project,'97_final_nine_gene_boxplot_layout_20261012')
for(d in c('figures','tables','qa','logs'))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(dirname(project),'envs/R-4.4-library'),file.path(project,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
genes<-c('HMGCR','IDI1','HMGCS1','SQLE','ACSS2','SMPD3','SREBF2','CYP46A1','CPT1C')
six<-genes[1:6]
bulk<-fread(file.path(project,'94_bulk_lipid_synthesis_72h_vs_control_20261012/tables/11_down_lipid_gene_boxplot_animal_values_72h.csv'))
bulk[,lookup:=toupper(gene)];bulk<-bulk[lookup%in%genes]
bulk[,condition_label:=factor(condition_label,levels=c('Control','Epilepsy'))]
bulk[,expression:=plot_expression]
bstats<-unique(bulk[,.(lookup,gene,p=pvalue,q=padj,log2FC=log2FoldChange)])
stopifnot(nrow(bstats)==9L,nrow(bulk)==54L,all(bstats$p<.05),all(bstats$log2FC<0))
prior<-file.path(project,'96_bulk_astro_six_concordant_gene_boxplots_20261012')
sc<-fread(file.path(prior,'tables/04_snRNA_six_genes_animal_logCPM.csv'))
sc[,condition_label:=factor(condition_label,levels=c('Control','Epilepsy'))]
sc[,stage:=factor(stage,levels=c('4d','3w','6w'))]
sstats<-fread(file.path(prior,'tables/06_bulk_snRNA_six_genes_statistics.csv'))[,.(lookup,gene,p=snRNA_p,q=snRNA_genome_FDR,log2FC=snRNA_log2FC)]
stopifnot(nrow(sc)==156L,all(sstats$q<.05))
fwrite(bulk,file.path(out,'tables/01_nine_bulk_animal_expression.csv'))
fwrite(bstats[match(genes,lookup)],file.path(out,'tables/02_nine_bulk_statistics.csv'))
fwrite(sc,file.path(out,'tables/03_six_astro_animal_expression.csv'))
fwrite(sstats[match(six,lookup)],file.path(out,'tables/04_six_astro_statistics.csv'))
fmt<-function(p)if(p<.001)formatC(p,format='e',digits=2)else formatC(p,format='f',digits=4)
pal<-c('Control'='#3267AD','Epilepsy'='#D42522')
theme_set(theme_classic(base_family='Times New Roman',base_size=10)+theme(
 axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),
 axis.title=element_text(face='bold'),axis.text=element_text(face='bold',colour='black'),
 plot.background=element_rect(fill='white',colour=NA)))
panel<-function(g,assay){
 if(assay=='bulk'){d<-bulk[lookup==g];s<-bstats[lookup==g]}else{d<-sc[lookup==g];s<-sstats[lookup==g]}

 statline<-paste0('p = ',fmt(s$p),if(g%in%six)paste0(' | FDR = ',fmt(s$q))else'')
 p<-ggplot(d,aes(condition_label,expression,fill=condition_label))+
  geom_boxplot(width=.55,linewidth=.65,alpha=.35,outlier.shape=NA)
 if(assay=='bulk')p<-p+geom_point(aes(colour=condition_label),
  position=position_jitter(width=.075,height=0,seed=20261012),size=2.5)
 else p<-p+geom_point(aes(colour=condition_label,shape=stage),
  position=position_jitter(width=.11,height=0,seed=20261012),size=2.2)+
  scale_shape_manual(values=c('4d'=16,'3w'=17,'6w'=15),name='Stage')
 p+scale_colour_manual(values=pal)+scale_fill_manual(values=pal)+
  scale_y_continuous(expand=expansion(mult=c(.12,.12)),n.breaks=4)+
  labs(title=s$gene,subtitle=paste0(statline,'\nlog2FC = ',sprintf('%.2f',s$log2FC)),x=NULL,y=NULL)+
  guides(fill='none',colour='none')+
  theme(plot.title=element_text(face='bold.italic',size=13),plot.subtitle=element_text(size=9),
   axis.text.x=element_text(size=10.5),axis.text.y=element_text(size=9.5),
   plot.margin=margin(7,9,7,9),legend.position='bottom',legend.text=element_text(size=9))
}
assemble<-function(gs,assay,nrows){
 p<-wrap_plots(lapply(gs,panel,assay=assay),ncol=3,nrow=nrows,guides='collect') & theme(legend.position='bottom')
 p
}
save_layout<-function(p,name,height){
 cairo_pdf(file.path(out,'figures',paste0(name,'.pdf')),width=8.27,height=height,family='Times New Roman')
 print(p);dev.off()
 png(file.path(out,'qa',paste0(name,'.png')),width=8.27,height=height,units='in',res=300,type='cairo-png',bg='white')
 print(p);dev.off()
}

save_layout(assemble(genes,'bulk',3),'01_final_nine_bulk_72h_boxplots_uniform_panels',6.8)
save_layout(assemble(six,'bulk',2),'02_six_bulk_72h_boxplots_compact_panels',4.55)
save_layout(assemble(six,'snRNA',2),'03_six_astro_snRNA_boxplots_compact_panels',4.9)
writeLines(c('Layout-only revision. Source values, animal inclusion, p-values, FDR and effects unchanged.',
 'User gene order: Hmgcr / Idi1 / Hmgcs1; Sqle / Acss2 / Smpd3; Srebf2 / Cyp46a1 / Cpt1c.',
 'Nine bulk panels in equal 3x3 grid. Top six shortened toward reference bottom-row aspect. Width 210mm, height 172.7mm.',
 'Six-panel bulk and astro views use matching compact panels; astro extra height accommodates bottom stage legend.',
 'Bulk: only72h same-time case-control, n=3/group, log2(DESeq2 normalized counts+1), original-count DESeq2 Wald p.',
 'Astro: all astrocytes, 12 control and 14 epilepsy inferred animals pooled4d/3w/6w. TMM logCPM, adjusted robust edgeR QL p.',
 'Astro model adjusts stage and RNA complexity. Points pooled/unadjusted; inference uses adjusted model.',
 'FDR is genome-wide BH; final3 bulk genes FDR is retained in statistics table, reference-matching figure labels show p only.',
 'Boxes median/IQR; whiskers1.5IQR; all animal points shown. No new hypothesis tests, exclusions or significance claims.',
 'No overall title/long footer in final figure, following the reference. Scientific caption and units are documented here.',
 'Live Times New Roman text, bold italic mouse gene titles, vector marks. UserPDF/TNR overrides genericSVG/Arial defaults.',
 'QA PNG drawn by R; specific-editor import behavior not tested.'),file.path(out,'README_EN.txt'))
capture.output(sessionInfo(),file=file.path(out,'logs/sessionInfo.txt'))
writeLines('Complete',file.path(out,'COMPLETE.txt'))
