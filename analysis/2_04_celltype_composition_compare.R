options(stringsAsFactors=FALSE,warn=1)
project<-Sys.getenv("STUDY_PROJECT")
out<-file.path(project,'99_two_dataset_celltypes_independent_UMAP_20261013')
for(d in c('figures','tables','qa','logs','objects'))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(dirname(project),'envs/R-4.4-library'),file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
stopifnot(any(systemfonts::system_fonts()$family=='Times New Roman'),capabilities('cairo'))
u<-fread(file.path(project,'19_Dryad_GSE306031_integrated_20260925/tables/umap_coordinates_and_labels.csv.gz'))
stopifnot(nrow(u)==207245L,!anyDuplicated(u$cell_id))
types<-c('Excitatory_neuron','Inhibitory_neuron','Astrocyte','Oligodendrocyte','OPC',
 'Microglia','Endothelial','Pericyte_VLMC','Ependymal','Unresolved')
labels<-c('Excitatory neurons','Inhibitory neurons','Astrocytes','Oligodendrocytes','OPC',
 'Microglia','Endothelial','Pericyte / VLMC','Ependymal','Unresolved')
pal<-setNames(c('#C96F7D','#6F9E7E','#DCA49A','#6F8FAF','#9C8278','#94B5C7','#98779D','#B6A0B7','#D5AE74','#B8B3AD'),types)
alltypes<-types
displaytypes<-types[types!='Unresolved']
fwrite(data.table(celltype=types,label=labels,colour=unname(pal))[celltype!='Unresolved'],file.path(out,'tables/01_shared_celltype_palette.csv'))
fwrite(u[,.(cell_id,dataset,timepoint,condition,cluster,broad_celltype)],file.path(out,'tables/02_existing_cell_labels.csv.gz'))
group_order<-c('Dryad 4 d | Control','Dryad 4 d | Epilepsy','GSE306031 3 w | Control','GSE306031 3 w | Epilepsy',
 'GSE306031 6 w | Control','GSE306031 6 w | Epilepsy')
u[,group_label:=paste(ifelse(dataset=='Dryad_4d','Dryad 4 d',paste0('GSE306031 ',sub('w',' w',timepoint))),
 ifelse(condition=='control','Control','Epilepsy'),sep=' | ')]
count_table<-function(d,group,levels){
 t<-d[,.(n_cells=.N),by=c(group,'broad_celltype')]
 setnames(t,group,'group');den<-d[,.(denominator=.N),by=group];setnames(den,group,'group')
 t<-merge(CJ(group=levels,broad_celltype=alltypes),t,by=c('group','broad_celltype'),all.x=TRUE)
 t[is.na(n_cells),n_cells:=0L];t<-merge(t,den,by='group',all.x=TRUE)
 t[,percent:=100*n_cells/denominator]
 stopifnot(all(abs(t[,sum(percent),by=group]$V1-100)<1e-8));t
}
stage<-count_table(u,'group_label',group_order)
u[,dataset_label:=ifelse(dataset=='Dryad_4d','Dryad 4 d','GSE306031 3/6 w')]
pool<-count_table(u,'dataset_label',c('Dryad 4 d','GSE306031 3/6 w'))
fwrite(stage,file.path(out,'tables/03_celltype_stage_condition_counts_percent.csv'))
fwrite(pool,file.path(out,'tables/04_celltype_dataset_counts_percent.csv'))
sample<-u[,.(n_cells=.N),by=.(dataset,timepoint,condition,broad_celltype)]
fwrite(sample,file.path(out,'tables/05_celltype_source_stage_condition_counts.csv'))
theme_set(theme_classic(base_family='Times New Roman',base_size=10)+theme(
 axis.title=element_text(face='bold'),axis.text=element_text(face='bold',colour='black'),
 plot.title=element_text(face='bold'),plot.background=element_rect(fill='white',colour=NA),
 axis.line=element_line(linewidth=.7),axis.ticks=element_line(linewidth=.55)))
wraplabels<-setNames(vapply(labels,function(s)paste(strwrap(s,14),collapse='\n'),character(1)),types)
types<-displaytypes
pal<-pal[types]
wraplabels<-wraplabels[types]
bubbles<-function(d,ord,title){
 d<-d[broad_celltype!='Unresolved']
 d[,group:=factor(group,levels=rev(ord))];d[,broad_celltype:=factor(broad_celltype,levels=types)]
 ggplot(d,aes(broad_celltype,group))+geom_point(aes(size=percent,colour=broad_celltype))+
  scale_size_area(max_size=13.4,limits=c(0,100),breaks=c(1,5,10,25,50),name='Cell fraction (%)')+
  scale_colour_manual(values=pal,guide='none',drop=FALSE)+scale_x_discrete(labels=wraplabels,drop=FALSE)+
  labs(title=title,x='Cell type',y=NULL)+
  theme(axis.line=element_blank(),axis.ticks=element_blank(),panel.grid=element_line(colour='#E9ECEF',linewidth=.35),
   axis.text.x=element_text(angle=35,hjust=1,size=9),axis.text.y=element_text(size=10),legend.position='bottom',
   plot.title=element_text(size=12),plot.margin=margin(10,10,5,8))
}
p1<-bubbles(copy(stage),group_order,'Cell-type composition by stage and condition')
p2<-bubbles(copy(pool),c('Dryad 4 d','GSE306031 3/6 w'),'Two datasets: pooled composition')
fig<-(p1/p2)+plot_layout(heights=c(2.1,1),guides='collect')+
 plot_annotation(title='Two epilepsy datasets: shared major cell types',
  subtitle='Same cell-type colors throughout | 58,365 Dryad and 148,880 GSE306031 nuclei',
  caption='Bubble area = fraction of ALL post-QC nuclei in each row; unresolved labels hidden, denominator unchanged.\nLabels: existing harmonized broad annotation, not a new independent author-label validation.\nShared types support correspondence, not equality of composition or absence of technical/biological confounding.',
  theme=theme(plot.title=element_text(family='Times New Roman',face='bold',size=14),
   plot.subtitle=element_text(family='Times New Roman',size=10),plot.caption=element_text(family='Times New Roman',size=8.5,hjust=0))) & theme(legend.position='bottom')
export<-function(p,name,w,h){
 cairo_pdf(file.path(out,'figures',paste0(name,'.pdf')),width=w,height=h,family='Times New Roman');print(p);dev.off()
 png(file.path(out,'qa',paste0(name,'.png')),width=w,height=h,units='in',res=300,type='cairo-png',bg='white');print(p);dev.off()
}
export(fig,'01_two_dataset_celltype_composition_bubbles',8.27,7.4)
d<-copy(pool[broad_celltype!='Unresolved']);d[,broad_celltype:=factor(broad_celltype,levels=types)]
bar<-ggplot(d,aes(broad_celltype,percent,fill=broad_celltype))+geom_col(width=.7)+
 geom_text(aes(label=sprintf('%.1f%%',percent)),vjust=-.4,size=2.7,family='Times New Roman')+
 facet_wrap(~group,nrow=2)+scale_fill_manual(values=pal,guide='none',drop=FALSE)+
 scale_x_discrete(labels=wraplabels,drop=FALSE)+scale_y_continuous(limits=c(0,55),expand=expansion(mult=c(0,.02)))+
 labs(title='Cell-type fractions in each dataset',x=NULL,y='Nuclei (%)',
 caption='Denominator: all post-QC nuclei; unresolved labels hidden. Descriptive pooled fractions, not animal-level disease effects.')+
 theme(strip.text=element_text(face='bold',size=11),axis.text.x=element_text(angle=35,hjust=1,size=9))
export(bar,'02_two_dataset_celltype_fraction_bars',8.27,6.8)
print(pool[order(broad_celltype,group),.(group,broad_celltype,n_cells,percent)])
writeLines(c('User-requested Morandi palette inspired by supplied manuscript UMAP: muted rose,sage,salmon,slate blue,taupe,light blue,plum,lilac,ochre.',
 'Colors stable across bubbles/bars/UMAP; Unresolved omitted from all figures per request.',
 'Composition calculated from the existing harmonized annotation for all207245 post-QC nuclei.',
 'Cell fraction is within-row, not percent of a cell type coming from a dataset; empty combinations retained.',
 'Independent dataset UMAPs are generated by separate script from raw RNA counts, with no cross-dataset correction.',
 'Existing labels overlaid on independent embeddings are not independent annotation validation.',
 'Unresolved omitted only from plots; unchanged counts/labels and all-cell denominators retained in tables.',
 'All final figures vector PDF, Times New Roman; QA PNG generated by R. User settings override genericArial/SVG.'),file.path(out,'README_EN.txt'))
writeLines('Complete',file.path(out,'COMPOSITION_COMPLETE.txt'))
