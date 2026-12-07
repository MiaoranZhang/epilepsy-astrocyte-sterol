options(stringsAsFactors=FALSE,warn=1)
project<-Sys.getenv("STUDY_PROJECT")
out<-file.path(project,'108_astro_RPCA_UMAP_DotPlot_apricot_20261014')
.libPaths(c(file.path(project,'env/R/aarch64-unknown-linux-gnu-library/4.4'),file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(ggplot2);library(grid);library(data.table)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
src<-file.path(out,'tables/07_grouped_Top5_DotPlot_source.csv')
d<-fread(src);cl<-paste0('R',0:9)
top<-fread(file.path(out,'tables/05_existing_Top10_marker_inventory.csv'))[rank<=5]
setorder(top,cluster,rank)
stopifnot(nrow(d)==500,nrow(top)==50,all(table(d$marker_panel)==50),!anyNA(d),all(is.finite(d$avg.exp.scaled)))
d[,marker_panel:=factor(marker_panel,cl)];d[,cluster:=factor(cluster,cl)]
d[,marker_id:=factor(marker_id,top$marker_id)]
p<-ggplot(d,aes(marker_id,cluster))+geom_point(aes(size=pct.exp,color=avg.exp.scaled))+
 facet_grid(.~marker_panel,scales='free_x',space='free_x')+
 scale_x_discrete(labels=setNames(top$gene,top$marker_id))+
 scale_radius(range=c(0,3.7),limits=c(0,100),breaks=c(0,25,50,75,100),name='Percent expressed')+
 scale_color_gradientn(colors=c('#F4F4F1','#FBE7C9','#FDBB78','#D58642'),limits=c(-2.5,2.5),name='Average expression\n(gene-scaled)',guide=guide_colorbar(display='rectangles',order=2))+
 guides(size=guide_legend(order=1,override.aes=list(color='#8E8E88')))+
 labs(title='Astrocyte RPCA | subcluster marker DotPlot',subtitle='Top 5 markers per subcluster; RNA assay; descriptive',x=NULL,y='RPCA subcluster')+
 theme_classic(base_family='Times New Roman',base_size=11)+
 theme(axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),axis.title=element_text(face='bold'),
 axis.text.x=element_text(face='bold.italic',size=8.5,angle=90,hjust=1,vjust=.5),axis.text.y=element_text(face='bold',size=11),
 strip.background=element_rect(fill='#FCF2E5',color='#C8C1B6',linewidth=.4),strip.text=element_text(face='bold',size=10),
 panel.spacing=unit(.10,'cm'),panel.grid.major.y=element_line(color='#ECEDEA',linewidth=.22),
 legend.title=element_text(face='bold',size=10),legend.text=element_text(size=10),legend.position='right',
 plot.title=element_text(face='bold',size=16),plot.subtitle=element_text(size=11),plot.margin=margin(10,10,10,10))
split_text<-function(g){
 if(inherits(g,'text')&&length(g$label)>1L){
  kids<-lapply(seq_along(g$label),function(i){k<-g;k$label<-g$label[i];for(n in c('x','y','hjust','vjust','rot'))if(length(k[[n]])>1L)k[[n]]<-k[[n]][i];if(!is.null(k$gp))for(n in names(k$gp))if(length(k$gp[[n]])>1L)k$gp[[n]]<-k$gp[[n]][i];k$name<-paste0(g$name,'_',i);k$vp<-NULL;k})
  return(gTree(children=do.call(gList,kids),vp=g$vp,name=paste0(g$name,'_individual')))
 }
 if(inherits(g,'gtable'))g$grobs<-lapply(g$grobs,split_text)
 if(inherits(g,'gTree')&&length(g$children))g$children<-do.call(gList,lapply(g$children,split_text))
 g
}
file<-file.path(out,'figures/05b_astro_RPCA_Top5_DotPlot_R0_R9_single_row.pdf')
cairo_pdf(file.path(out,'qa/single_row_metric_device.pdf'),width=11.7,height=6.6,family='Times New Roman')
g<-split_text(ggplotGrob(p));dev.off()
cairo_pdf(file,width=11.7,height=6.6,family='Times New Roman');grid.newpage();grid.draw(g);dev.off()
fwrite(d,file.path(out,'tables/14_single_row_Top5_DotPlot_source.csv'))
original<-fread(src);new<-fread(file.path(out,'tables/14_single_row_Top5_DotPlot_source.csv'))
stopifnot(identical(original,new))
writeLines(c('Layout-only revision: all R0-R9 marker panels in one horizontal row, 50 marker positions x 10 clusters, 500 unchanged summaries.','Core figure role: descriptive RNA marker display. Quantitative grid, R-only, editable Times New Roman vector PDF, 11.7 x 6.6 inches.','Gene ordering, normalized expression, pct.exp, gene-scaled colors, dot size and colors unchanged. No cell reanalysis, filtering or sampling. Original two-row PDF preserved.','Single-row request requires landscape canvas rather than forced square; font sizes retained for readability.','PDF-only/TNR user requirements override generic SVG/raster/sans-serif preflight checks. Cairo text remains live; tick grobs generated individually. Target-editor import has not been tested.','All data/results remain on the server; no local download.'),file.path(out,'qa/05b_single_row_revision_notes.txt'))
capture.output(sessionInfo(),file=file.path(out,'logs/108b_sessionInfo.txt'))
message('PASS: single-row PDF saved; all 500 expression summaries exactly unchanged: ',file)
