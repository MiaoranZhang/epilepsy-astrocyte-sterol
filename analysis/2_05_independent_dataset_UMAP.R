options(stringsAsFactors=FALSE,warn=1)
set.seed(100)
project<-Sys.getenv("STUDY_PROJECT")
out<-file.path(project,'99_two_dataset_celltypes_independent_UMAP_20261013')
.libPaths(c(file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),
 file.path(dirname(project),'envs/R-4.4-library'),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(ggplot2);library(patchwork)})
stopifnot(any(systemfonts::system_fonts()$family=='Times New Roman'))
paldata<-fread(file.path(out,'tables/01_shared_celltype_palette.csv'));pal<-setNames(paldata$colour,paldata$celltype)
types<-paldata$celltype;labelmap<-setNames(paldata$label,types)
metadata<-fread(file.path(out,'tables/02_existing_cell_labels.csv.gz'))
sourcefiles<-c(Dryad_4d='Dryad_4d_qc.rds',GSE306031_3w6w='GSE306031_3w6w_qc.rds')
cat('Seurat:',as.character(packageVersion('Seurat')),'uwot:',as.character(packageVersion('uwot')),'\n')
if(!('--plot-only' %in% commandArgs(trailingOnly=TRUE))) for(ds in names(sourcefiles)){
 outputfile<-file.path(out,'tables',paste0('06_independent_UMAP_',ds,'_all_cells.csv.gz'))
 if(file.exists(outputfile)){cat('Reuse independent coordinate checkpoint',ds,'\n');next}
 cat('Read independent source RNA counts:',ds,Sys.time(),'\n')
 original<-readRDS(file.path(project,'13_integrated_seurat_20260920/objects',sourcefiles[[ds]]))
 md<-metadata[dataset==ds];ix<-match(colnames(original),md$cell_id)
 stopifnot(!anyNA(ix),ncol(original)==nrow(md));md<-md[ix]
 raw<-GetAssayData(original,assay='RNA',slot='counts')
 x<-CreateSeuratObject(counts=raw,project=ds,meta.data=as.data.frame(md[,.(dataset,timepoint,condition,cluster,broad_celltype)],row.names=md$cell_id),
  min.cells=0,min.features=0)
 rm(raw,original);gc(FALSE)
 cat('Independent LogNormalize,4000HVGs,PCA:',ds,Sys.time(),'\n')
 x<-NormalizeData(x,normalization.method='LogNormalize',scale.factor=10000,verbose=FALSE)
 x<-FindVariableFeatures(x,selection.method='vst',nfeatures=4000,verbose=FALSE)
 x<-ScaleData(x,features=VariableFeatures(x),verbose=FALSE)
 x<-RunPCA(x,features=VariableFeatures(x),npcs=50,seed.use=100,verbose=FALSE)
 fwrite(data.table(PC=seq_along(Stdev(x,'pca')),stdev=Stdev(x,'pca')),
  file.path(out,'tables',paste0('07_independent_PCA_stdev_',ds,'.csv')))
 fwrite(data.table(gene=VariableFeatures(x)),file.path(out,'tables',paste0('08_independent_HVG_',ds,'.csv')))
 cat('Independent UMAP:',ds,Sys.time(),'\n')
 pca_input<-Embeddings(x,'pca')[,1:30,drop=FALSE]
 set.seed(100)
 independent_umap<-uwot::umap(pca_input,n_neighbors=30,n_components=2,min_dist=.3,metric='cosine',
  n_threads=8,n_sgd_threads=1,verbose=TRUE)
 rownames(independent_umap)<-rownames(pca_input)
 colnames(independent_umap)<-c('UMAP_1','UMAP_2')
 x[['umap']]<-CreateDimReducObject(embeddings=independent_umap,key='UMAP_',assay='RNA')
 rm(pca_input,independent_umap)
 coord<-Embeddings(x,'umap');stopifnot(nrow(coord)==nrow(md),identical(rownames(coord),md$cell_id))
 result<-copy(md);result[,UMAP_1:=coord[,1]];result[,UMAP_2:=coord[,2]]
 fwrite(result,outputfile)
 saveRDS(list(dataset=ds,pca=Embeddings(x,'pca'),stdev=Stdev(x,'pca'),umap=coord,
  method='Independent RNA LogNormalize, HVG4000,PCA50; UMAP PCs1:30,k30,min_dist0.3,cosine,seed100; no cross-dataset integration'),
  file.path(out,'objects',paste0('independent_reductions_',ds,'.rds')))
 rm(x,result,coord);gc(FALSE)
 cat('Saved all-cell independent UMAP:',ds,Sys.time(),'\n')
}
theme_set(theme_classic(base_family='Times New Roman',base_size=11)+theme(
 axis.title=element_text(face='bold'),axis.text=element_text(face='bold',colour='black'),
 axis.line=element_line(linewidth=.7),axis.ticks=element_line(linewidth=.55),
 plot.title=element_text(face='bold'),plot.background=element_rect(fill='white',colour=NA),legend.position='bottom'))
titles<-c(Dryad_4d='Dryad 4 d',GSE306031_3w6w='GSE306031 3/6 w')
available<-names(sourcefiles)[vapply(names(sourcefiles),function(ds)file.exists(file.path(out,'tables',paste0('06_independent_UMAP_',ds,'_all_cells.csv.gz'))),logical(1))]
emb<-lapply(available,function(ds)fread(file.path(out,'tables',paste0('06_independent_UMAP_',ds,'_all_cells.csv.gz'))));names(emb)<-available
stopifnot(length(emb)>0L)
umap_plot<-function(ds,compact=FALSE){
 n_all<-nrow(emb[[ds]])
 d<-copy(emb[[ds]][broad_celltype!='Unresolved']);d[,broad_celltype:=factor(broad_celltype,levels=types)]
 centers<-d[,.(UMAP_1=median(UMAP_1),UMAP_2=median(UMAP_2)),by=broad_celltype]
 centers[,label:=vapply(as.character(broad_celltype),function(c)paste(strwrap(labelmap[c],if(compact) 12 else 16),collapse='\n'),character(1))]
 span<-max(diff(range(d$UMAP_1)),diff(range(d$UMAP_2)))*1.08
 xlim<-mean(range(d$UMAP_1))+c(-1,1)*span/2;ylim<-mean(range(d$UMAP_2))+c(-1,1)*span/2
 set.seed(100);d<-d[sample.int(nrow(d))]
 ggplot(d,aes(UMAP_1,UMAP_2,colour=broad_celltype))+
  geom_point(size=if(compact) .25 else .30,alpha=.85,stroke=0)+
  geom_label(data=centers,aes(label=label),fill='white',colour='#202020',alpha=.8,
   linewidth=0,fontface='bold',family='Times New Roman',size=if(compact) 2.3 else 3.2,show.legend=FALSE)+
  scale_colour_manual(values=pal,limits=types,labels=labelmap,drop=FALSE)+
  coord_fixed(ratio=1,xlim=xlim,ylim=ylim,expand=FALSE)+
  labs(title=titles[[ds]],subtitle=paste0(format(nrow(d),big.mark=','),' annotated nuclei shown | ',format(n_all,big.mark=','),' embedded'),
   x='UMAP 1',y='UMAP 2',colour=NULL)+
  guides(colour=guide_legend(ncol=3,override.aes=list(size=2.5,alpha=1)))+
  theme(plot.title=element_text(size=if(compact) 12 else 15),plot.subtitle=element_text(size=if(compact) 8 else 10),
   legend.text=element_text(size=if(compact) 9 else 10),plot.margin=margin(10,10,10,10))
}
saveplot<-function(p,name,w,h){
 cairo_pdf(file.path(out,'figures',paste0(name,'.pdf')),width=w,height=h,family='Times New Roman');print(p);dev.off()
 png(file.path(out,'qa',paste0(name,'.png')),width=w,height=h,units='in',res=300,type='cairo-png',bg='white');print(p);dev.off()
}
if('Dryad_4d' %in% available)saveplot(umap_plot('Dryad_4d'),'03_Dryad_independent_UMAP_celltypes',8.27,8.27)
if('GSE306031_3w6w' %in% available)saveplot(umap_plot('GSE306031_3w6w'),'04_GSE306031_independent_UMAP_celltypes',8.27,8.27)
if(length(available)==2L){
pair<-(umap_plot('Dryad_4d',TRUE)|umap_plot('GSE306031_3w6w',TRUE))+plot_layout(guides='collect')+
 plot_annotation(title='Independent dataset embeddings with matched cell-type colors',
  caption='Independent embeddings include all post-QC nuclei; unresolved labels hidden from display only.\nNo cross-dataset correction or subsampling. Colors use existing harmonized labels, not independent re-annotation.',
  theme=theme(plot.title=element_text(family='Times New Roman',face='bold',size=13),
   plot.caption=element_text(family='Times New Roman',size=8.5,hjust=0))) & theme(legend.position='bottom')
saveplot(pair,'05_two_dataset_independent_UMAP_comparison',8.27,6.1)
capture.output(sessionInfo(),file=file.path(out,'logs/sessionInfo_independent_UMAP.txt'))
writeLines('Complete',file.path(out,'UMAP_COMPLETE.txt'))
}
