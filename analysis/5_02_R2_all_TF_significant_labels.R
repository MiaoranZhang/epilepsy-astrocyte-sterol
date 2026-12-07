options(stringsAsFactors=FALSE,warn=1)
project<-Sys.getenv("STUDY_PROJECT")
out<-file.path(project,'110_R2_case_control_composition_Dorothea_20261014')
.libPaths(c(file.path(project,'env/R/aarch64-unknown-linux-gnu-library/4.4'),file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(ggplot2);library(ggrepel);library(data.table);library(grid)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
src<-file.path(out,'tables/20_all_TF_overview_plot_source.csv')
tf<-fread(src);stopifnot(nrow(tf)==52,all(tf$model=='stage_adjusted'),all(is.finite(tf$effect)),all(is.finite(tf$q_all_TFs)),all(tf$q_all_TFs>0))
sig<-tf[q_all_TFs<.05];sig[,label_class:=ifelse(TF%in%c('SREBF1','SREBF2'),TF,'Other significant TF')]
stopifnot(nrow(sig)==6,all(c('SREBF1','SREBF2')%in%sig$TF))
pal<-c(Lower='#9AB6C1',Higher='#E2BB91','Not significant'='#CFD1CB',SREBF1='#D5A065',SREBF2='#6D9CA3','Other significant TF'='#4E594F')
xl<-range(tf$effect);xr<-diff(xl);yl<-max(tf$minus_log10_q)
p<-ggplot(tf,aes(effect,minus_log10_q))+geom_hline(yintercept=-log10(.05),linetype=2,color='#ADAEA8')+
 geom_vline(xintercept=0,color='#DEDFD9',linewidth=.3)+geom_point(aes(color=call),size=1.7,alpha=.75)+
 geom_point(data=sig[TF%in%c('SREBF1','SREBF2')],aes(color=TF),size=3.5,show.legend=FALSE)+
 geom_text_repel(data=sig,aes(label=TF,color=label_class),family='Times New Roman',fontface='bold.italic',size=3.5,
  seed=20261014,box.padding=.55,point.padding=.45,min.segment.length=0,max.overlaps=Inf,
  force=2,max.iter=50000,max.time=5,segment.size=.35,segment.alpha=.7,show.legend=FALSE)+
 scale_color_manual(values=pal,breaks=c('Lower','Higher','Not significant'))+
 coord_cartesian(xlim=c(xl[1]-.16*xr,xl[2]+.16*xr),ylim=c(0,yl*1.28))+
 labs(title='R2 | all eligible DoRothEA transcription factors',
  subtitle='31 animals; stage adjusted; all 6 TFs with BH q < 0.05 labelled',
  x='Epilepsy - control target-score difference',y='-log10(BH q)',color=NULL,
  caption='All 52 eligible TFs retained; SREBF1/2 emphasized. Names/identifiers and all statistics are unchanged.\nInferred target-expression footprints, not protein activity. Original overview PDF preserved.')+
 theme_classic(base_family='Times New Roman',base_size=11)+
 theme(axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),axis.title=element_text(face='bold'),axis.text=element_text(face='bold'),
  plot.title=element_text(face='bold',size=14),plot.subtitle=element_text(size=10),plot.caption=element_text(size=8,hjust=0),
  legend.position='bottom',plot.margin=margin(10,12,10,10))
split_text<-function(g){if(inherits(g,'text')&&length(g$label)>1L){kids<-lapply(seq_along(g$label),function(i){k<-g;k$label<-g$label[i];for(n in c('x','y','hjust','vjust','rot'))if(length(k[[n]])>1L)k[[n]]<-k[[n]][i];if(!is.null(k$gp))for(n in names(k$gp))if(length(k$gp[[n]])>1L)k$gp[[n]]<-k$gp[[n]][i];k$name<-paste0(g$name,'_',i);k$vp<-NULL;k});return(gTree(children=do.call(gList,kids),vp=g$vp,name=paste0(g$name,'_individual')))};if(inherits(g,'gtable'))g$grobs<-lapply(g$grobs,split_text);if(inherits(g,'gTree')&&length(g$children))g$children<-do.call(gList,lapply(g$children,split_text));g}
cairo_pdf(file.path(out,'qa/06b_metric_device.pdf'),width=8.27,height=7,family='Times New Roman');g<-split_text(ggplotGrob(p));dev.off()
file<-file.path(out,'figures/06b_R2_DoRothEA_all_TF_overview_all_significant_labeled.pdf')
cairo_pdf(file,width=8.27,height=7,family='Times New Roman');grid.newpage();grid.draw(g);dev.off()
fwrite(sig,file.path(out,'tables/24_all_significant_TF_label_inventory.csv'))
fwrite(tf,file.path(out,'tables/25_all_TF_overview_labeled_source.csv'))
stopifnot(identical(fread(src),fread(file.path(out,'tables/25_all_TF_overview_labeled_source.csv'))))
writeLines(c('Label-only revision: all six BH q<0.05 TFs in the unchanged stage-adjusted 52-TF overview labelled; all points/statistics retained.','SREBF1 and SREBF2 still emphasized. Statistical threshold unchanged; no new test, no gene filtering or downsampling. Source identifiers kept as stored, including unresolved identifiers.','R-only vector PDF, live Times New Roman, italic TF labels, ggrepel 0.9.6, seed 20261014. Original file preserved.','PDF-only/TNR user requirements override generic SVG/raster/sans-serif checks. Results only on server; no local download. Structural QA does not constitute target-editor import test.'),file.path(out,'qa/06b_label_revision_notes.txt'))
message('PASS: labelled all ',nrow(sig),' significant TFs; original statistics unchanged. ',file)
