options(stringsAsFactors=FALSE,warn=1)
project <- Sys.getenv("STUDY_PROJECT")
base <- file.path(project,'22_astro_nonharmony_methods_20260927')
out <- file.path(project,'108_astro_RPCA_UMAP_DotPlot_apricot_20261014')
for(d in c('figures','tables','logs','qa'))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(project,'env/R/aarch64-unknown-linux-gnu-library/4.4'),file.path(base,'25_lipid7_modules_v1_20260928/software/R_libs'),file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),file.path(dirname(project),'envs/R-4.4-library'),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(ggplot2);library(patchwork);library(grid);library(data.table)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
src <- file.path(base,'objects/astrocytes_rpca_integrated.rds')
marker_src <- file.path(base,'24_RPCA_top10_function_20260928/tables/RPCA_cluster_top10_features.csv')
annotation_src <- file.path(base,'24_RPCA_top10_function_20260928/tables/RPCA_cluster_candidate_function_annotations.csv')
Astro <- readRDS(src);DefaultAssay(Astro)<-'RNA'
cl <- paste0('R',0:9)
Astro$RPCA_subcluster <- factor(paste0('R',Astro$rpca_cluster),levels=cl)
Idents(Astro)<-'RPCA_subcluster'
md <- Astro@meta.data
emb <- Embeddings(Astro,'umap_rpca')
stopifnot(ncol(Astro)==26748,nrow(emb)==ncol(Astro),identical(rownames(emb),rownames(md)),all(table(Astro$RPCA_subcluster)>0))
pal <- setNames(c('#EAA9A4','#A6CDB9','#EAC879','#A6BDD9','#C6AED0','#90C9C7','#D8B49E','#B9C68C','#C2BDD9','#FDBB78'),cl)
fwrite(data.table(cluster=cl,hex=unname(pal)),file.path(out,'tables/01_cluster_palette.csv'))
coord <- data.table(cell_id=rownames(emb),UMAP1=emb[,1],UMAP2=emb[,2],cluster=as.character(md$RPCA_subcluster),dataset=md$dataset,timepoint=md$timepoint,condition=md$condition,sample_id=md$sample_id)
coord[,cluster:=factor(cluster,cl)];coord[,timepoint:=factor(timepoint,c('4d','3w','6w'))];coord[,condition:=factor(condition,c('control','epilepsy'))]
coord[,dataset:=factor(dataset,c('Dryad_4d','GSE306031_3w6w'))]
fwrite(coord,file.path(out,'tables/02_all_cell_UMAP_coordinates.csv'))
fwrite(coord[,.N,by=cluster],file.path(out,'tables/03_subcluster_cell_counts.csv'))
fwrite(as.data.table(read.csv(annotation_src)),file.path(out,'tables/04_existing_candidate_annotations.csv'))
stopifnot(!anyDuplicated(coord$cell_id),all(is.finite(as.matrix(coord[,.(UMAP1,UMAP2)]))))
span <- max(diff(range(coord$UMAP1)),diff(range(coord$UMAP2)))*1.08
xlim <- mean(range(coord$UMAP1))+c(-.5,.5)*span
ylim <- mean(range(coord$UMAP2))+c(-.5,.5)*span
lab <- coord[,.(UMAP1=median(UMAP1),UMAP2=median(UMAP2)),by=cluster]
set.seed(20261014);draw <- coord[sample.int(nrow(coord))]
theme_set(theme_classic(base_family='Times New Roman',base_size=11)+theme(axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),axis.title=element_text(face='bold'),axis.text=element_text(face='bold'),plot.title=element_text(face='bold',size=14),plot.subtitle=element_text(size=10),legend.title=element_text(face='bold'),strip.text=element_text(face='bold'),plot.margin=margin(9,9,9,9)))
split_text <- function(g){
 if(inherits(g,'text')&&length(g$label)>1L){
  kids<-lapply(seq_along(g$label),function(i){k<-g;k$label<-g$label[i];for(n in c('x','y','hjust','vjust','rot'))if(length(k[[n]])>1L)k[[n]]<-k[[n]][i];if(!is.null(k$gp))for(n in names(k$gp))if(length(k$gp[[n]])>1L)k$gp[[n]]<-k$gp[[n]][i];k$name<-paste0(g$name,'_',i);k$vp<-NULL;k})
  return(gTree(children=do.call(gList,kids),vp=g$vp,name=paste0(g$name,'_individual')))
 }
 if(inherits(g,'gtable'))g$grobs<-lapply(g$grobs,split_text)
 if(inherits(g,'gTree')&&length(g$children))g$children<-do.call(gList,lapply(g$children,split_text))
 g
}
save_pdf <- function(p,name,w=8.27,h=8.27){
 cairo_pdf(file.path(out,'qa/font_metric_device.pdf'),width=w,height=h,family='Times New Roman')
 g<-split_text(if(inherits(p,'patchwork'))patchworkGrob(p)else ggplotGrob(p));dev.off()
 cairo_pdf(file.path(out,'figures',paste0(name,'.pdf')),width=w,height=h,family='Times New Roman')
 grid.newpage();grid.draw(g);dev.off()
 message('Saved ',name)
}
umap <- function(d,title,subtitle,legend=TRUE){
 ggplot(d,aes(UMAP1,UMAP2,color=cluster))+geom_point(size=.38,alpha=.72,stroke=0)+
  geom_text(data=lab,aes(label=cluster),inherit.aes=TRUE,color='#383838',family='Times New Roman',fontface='bold',size=4.1,show.legend=FALSE)+
  scale_color_manual(values=pal,limits=cl,drop=FALSE)+coord_fixed(ratio=1,xlim=xlim,ylim=ylim,expand=FALSE)+
  labs(title=title,subtitle=subtitle,x='UMAP 1',y='UMAP 2',color='RPCA subcluster')+
  guides(color=guide_legend(override.aes=list(size=3.1,alpha=1),ncol=if(legend)1 else 5))+
  theme(legend.position=if(legend)'right' else 'none')
}
save_pdf(umap(draw,'Astrocyte RPCA subclusters','R0-R9; all 26,748 cells; original embedding; no cell subsampling'),'01_astro_RPCA_R0_R9_UMAP')
p_src<-ggplot(draw,aes(UMAP1,UMAP2,color=dataset))+geom_point(size=.38,alpha=.68,stroke=0)+
 coord_fixed(ratio=1,xlim=xlim,ylim=ylim,expand=FALSE)+scale_color_manual(values=c(Dryad_4d='#A6BDD9',GSE306031_3w6w='#EAA9A4'),labels=c('Dryad 4 d','GSE306031 3/6 w'))+
 labs(title='Astrocyte RPCA | dataset mixing',subtitle='All cells; same embedding; dataset and disease stage are partly confounded',x='UMAP 1',y='UMAP 2',color='Dataset')+
 guides(color=guide_legend(override.aes=list(size=3,alpha=1)))
save_pdf(p_src,'02_astro_RPCA_UMAP_by_dataset')
p_split<-ggplot(draw,aes(UMAP1,UMAP2,color=cluster))+geom_point(size=.35,alpha=.72,stroke=0)+
 facet_wrap(~dataset,nrow=1,labeller=as_labeller(c(Dryad_4d='Dryad 4 d',GSE306031_3w6w='GSE306031 3/6 w')))+
 scale_color_manual(values=pal,limits=cl,drop=FALSE)+coord_fixed(ratio=1,xlim=xlim,ylim=ylim,expand=FALSE)+
 labs(title='Astrocyte RPCA | subclusters in each dataset',subtitle='Shared coordinates and limits; all cells; not separately recalculated UMAPs',x='UMAP 1',y='UMAP 2',color='RPCA subcluster')+
 theme(legend.position='bottom',axis.text=element_text(size=9),panel.spacing=unit(.45,'cm'))+
 guides(color=guide_legend(nrow=1,override.aes=list(size=2.8,alpha=1)))
save_pdf(p_split,'03_astro_RPCA_dataset_split_UMAP',h=5.4)
p_stage<-ggplot(draw,aes(UMAP1,UMAP2,color=cluster))+geom_point(size=.33,alpha=.72,stroke=0)+
 facet_grid(timepoint~condition,labeller=labeller(timepoint=c('4d'='4 d','3w'='3 w','6w'='6 w'),condition=c(control='Control',epilepsy='Epilepsy')))+
 scale_color_manual(values=pal,limits=cl,drop=FALSE)+coord_fixed(ratio=1,xlim=xlim,ylim=ylim,expand=FALSE)+
 labs(title='Astrocyte RPCA | stage and condition',subtitle='All cells; shared coordinates; 4 d = Dryad, 3/6 w = GSE306031',x='UMAP 1',y='UMAP 2',color='RPCA subcluster')+
 theme(legend.position='bottom',axis.text=element_text(size=8),panel.spacing=unit(.18,'cm'))+
 guides(color=guide_legend(nrow=1,override.aes=list(size=2.5,alpha=1)))
save_pdf(p_stage,'04_astro_RPCA_stage_condition_UMAP',h=11.2)
top<-as.data.table(read.csv(marker_src));setorder(top,cluster,rank)
stopifnot(nrow(top)==100,all(table(top$cluster)==10),all(top$gene%in%rownames(Astro)),all(top$rank%in%1:10))
top[,marker_id:=paste(cluster,gene,sep='|')]
fwrite(top,file.path(out,'tables/05_existing_Top10_marker_inventory.csv'))

dp<-as.data.table(DotPlot(Astro,features=unique(top$gene),assay='RNA',group.by='RPCA_subcluster',scale=TRUE,scale.by='radius')$data)
setnames(dp,c('features.plot','id'),c('gene','cluster'))
dp[,cluster:=as.character(cluster)]
stopifnot(nrow(dp)==length(unique(top$gene))*10,all(is.finite(dp$avg.exp.scaled)),all(dp$pct.exp>=0&dp$pct.exp<=100))
fwrite(dp,file.path(out,'tables/06_all_Top10_DotPlot_expression.csv'))
dot <- function(selected,title,highlight=NULL){
 d<-merge(selected[,.(marker_panel=cluster,gene,rank,marker_id)],dp,by='gene',allow.cartesian=TRUE,sort=FALSE)
 d[,marker_panel:=factor(marker_panel,levels=unique(selected$cluster))]
 d[,marker_id:=factor(marker_id,levels=selected$marker_id)]
 d[,cluster:=factor(cluster,levels=cl)]
 p<-ggplot(d,aes(marker_id,cluster))
 if(!is.null(highlight))p<-p+annotate('rect',xmin=-Inf,xmax=Inf,ymin=match(highlight,cl)-.48,ymax=match(highlight,cl)+.48,fill='#FFF1DF',alpha=.8)
 p<-p+geom_point(aes(size=pct.exp,color=avg.exp.scaled))+facet_grid(.~marker_panel,scales='free_x',space='free_x')+
 scale_x_discrete(labels=setNames(selected$gene,selected$marker_id))+
 scale_radius(range=c(0,3.7),limits=c(0,100),breaks=c(0,25,50,75,100),name='Percent expressed')+
 scale_color_gradientn(colors=c('#F4F4F1','#FBE7C9','#FDBB78','#D58642'),limits=c(-2.5,2.5),name='Average expression\n(gene-scaled)',guide=guide_colorbar(raster=FALSE,order=2))+
 guides(size=guide_legend(order=1,override.aes=list(color='#8E8E88')))+
 labs(title=title,x=NULL,y='RPCA subcluster')+
 theme(axis.text.x=element_text(face='bold.italic',size=8.5,angle=90,hjust=1,vjust=.5),axis.text.y=element_text(size=11),strip.background=element_rect(fill='#FCF2E5',color='#C8C1B6',linewidth=.4),strip.text=element_text(size=10),panel.spacing=unit(.12,'cm'),panel.grid.major.y=element_line(color='#ECEDEA',linewidth=.22),legend.title=element_text(size=9),legend.text=element_text(size=9),plot.title=element_text(size=12))
 list(plot=p,data=d)
}
top5<-top[rank<=5]
upper<-dot(top5[cluster%in%cl[1:5]],'R0-R4 marker panels')
lower<-dot(top5[cluster%in%cl[6:10]],'R5-R9 marker panels')
summaryplot<-(upper$plot/lower$plot)+plot_layout(guides='collect')+plot_annotation(title='Astrocyte RPCA | subcluster marker DotPlot',subtitle='Top 5 of the previously ranked Top 10 per cluster; RNA assay; descriptive')&theme(legend.position='right')
save_pdf(summaryplot,'05_astro_RPCA_Top5_grouped_DotPlot',h=8.27)
fwrite(rbind(upper$data,lower$data),file.path(out,'tables/07_grouped_Top5_DotPlot_source.csv'))
for(k in cl){
 d<-dot(top[cluster==k],paste0(k,' | Top 10 marker expression across R0-R9'),highlight=k)
 save_pdf(d$plot+labs(subtitle='Uncorrected RNA expression; shaded row = marker-associated cluster'),paste0('06_',k,'_Top10_marker_DotPlot'),h=6.6)
 fwrite(d$data,file.path(out,'tables',paste0('08_',k,'_Top10_DotPlot_source.csv')))
}

validation<-list(Astro=c('SLC1A2','SLC1A3','ALDH1L1','AQP4','GFAP'),Lipid=c('APOE','ABCA1','HMGCR','FDFT1','SQLE'),Oligo=c('MBP','PLP1','MOG'),Micro=c('P2RY12','TMEM119','TYROBP'),Neuron=c('SNAP25','SYT1','SLC17A7','GAD1'))
inventory<-rbindlist(lapply(names(validation),function(g)data.table(panel=g,requested_gene=validation[[g]])))
inventory[,present:=requested_gene%in%rownames(Astro)]
fwrite(inventory,file.path(out,'tables/09_lineage_validation_marker_inventory.csv'))
v<-as.data.table(DotPlot(Astro,features=inventory[present==TRUE,requested_gene],assay='RNA',group.by='RPCA_subcluster',scale=TRUE,scale.by='radius')$data)
v[,panel:=factor(inventory$panel[match(features.plot,inventory$requested_gene)],names(validation))]
v[,features.plot:=factor(features.plot,inventory[present==TRUE,requested_gene])];v[,id:=factor(id,cl)]
pv<-ggplot(v,aes(features.plot,id))+geom_point(aes(size=pct.exp,color=avg.exp.scaled))+
 facet_grid(.~panel,scales='free_x',space='free_x')+scale_radius(range=c(0,3.5),limits=c(0,100),breaks=c(25,50,75,100),name='Percent expressed')+
 scale_color_gradientn(colors=c('#F4F4F1','#FBE7C9','#FDBB78','#D58642'),limits=c(-2.5,2.5),name='Average expression\n(gene-scaled)',guide=guide_colorbar(raster=FALSE,order=2))+
 guides(size=guide_legend(order=1))+labs(title='RPCA | independent lineage and lipid marker checks',subtitle='R9 and all original cells retained; candidate functions are not definitive identities',x=NULL,y='RPCA subcluster')+
 theme(axis.text.x=element_text(face='bold.italic',angle=90,hjust=1,vjust=.5,size=9),strip.background=element_rect(fill='#FCF2E5',color='#C8C1B6'),panel.spacing=unit(.1,'cm'),legend.title=element_text(size=9))
save_pdf(pv,'07_astro_RPCA_lineage_lipid_validation_DotPlot',h=6.6)
fwrite(v,file.path(out,'tables/10_lineage_validation_DotPlot_source.csv'))
groups<-c('Dryad 4 d | Control','Dryad 4 d | Epilepsy','GSE306031 3 w | Control','GSE306031 3 w | Epilepsy','GSE306031 6 w | Control','GSE306031 6 w | Epilepsy')
coord[,group:=factor(paste(ifelse(timepoint=='4d','Dryad 4 d',ifelse(timepoint=='3w','GSE306031 3 w','GSE306031 6 w')),ifelse(condition=='control','Control','Epilepsy'),sep=' | '),groups)]
composition <- function(groupcol,levels){
 counts<-coord[,.N,by=c(groupcol,'cluster')];setnames(counts,groupcol,'group')
 counts<-merge(CJ(group=levels,cluster=cl),counts,by=c('group','cluster'),all.x=TRUE,sort=FALSE);counts[is.na(N),N:=0L]
 counts[,denominator:=sum(N),by=group];counts[,fraction_percent:=100*N/denominator]
 counts[,group:=factor(group,rev(levels))];counts[,cluster:=factor(cluster,cl)];counts
}
comp<-composition('group',groups);comp_src<-composition('dataset',levels(coord$dataset))
fwrite(comp,file.path(out,'tables/11_stage_condition_composition_counts.csv'));fwrite(comp_src,file.path(out,'tables/12_dataset_composition_counts.csv'))
bubble <- function(d,title){ggplot(d,aes(cluster,group))+geom_point(aes(size=fraction_percent,color=cluster))+
 scale_color_manual(values=pal,limits=cl,drop=FALSE,guide='none')+scale_size_area(max_size=9,breaks=c(1,5,10,25,50),limits=c(0,100),name='Within-row fraction (%)')+
 labs(title=title,subtitle='Bubble area = percentage within each row; all cells retained, including R9',x='RPCA subcluster',y=NULL)+
 theme(panel.grid.major=element_line(color='#EDEEEB',linewidth=.25),axis.line=element_blank(),axis.ticks=element_blank(),axis.text.y=element_text(size=10),legend.position='bottom')}
save_pdf(bubble(comp,'RPCA | subcluster composition by stage and condition'),'08_astro_RPCA_stage_condition_composition_bubbles',h=5.7)
save_pdf(bubble(comp_src,'RPCA | subcluster composition by dataset'),'09_astro_RPCA_dataset_composition_bubbles',h=4)
stopifnot(sum(comp$N)==ncol(Astro),sum(comp_src$N)==ncol(Astro),all(abs(comp[,sum(fraction_percent),by=group]$V1-100)<1e-8))
fwrite(data.table(input=c(src,marker_src,annotation_src),md5=unname(tools::md5sum(c(src,marker_src,annotation_src)))),file.path(out,'tables/13_source_MD5.csv'))
capture.output(sessionInfo(),file=file.path(out,'logs/sessionInfo.txt'))
writeLines(c('Figure contract: descriptive display of the existing astrocyte RPCA partition and RNA marker expression, not proof of new cell identities or disease effects.','Original RPCA embedding and R0-R9 labels retained. 26,748 cells, no filtering, no subsampling, no rasterization, no renormalization and no reclustering.','UMAP uses equal x/y spans and fixed 1:1 coordinates; split panels share coordinates and limits. Full point order randomized with seed 20261014.','Palette: pastel apricot reference retained for R9; differentiated pastel hues for other clusters; DotPlot uses neutral-to-apricot orange expression scale.','Top10 genes reuse prior descriptive one-versus-rest RNA ranking, not post-clustering marker significance. Top5 grouped overview plus all ten Top10 panels provided.','Dot size: percent with nonzero normalized RNA; color: Seurat gene-wise scaled log1p(mean expm1(normalized RNA)), clamped at +/-2.5. Relative within gene across clusters, not between different genes.','R9 mixed astrocyte-neuronal signals retained for display; older candidate functions and lineage caveats exported unchanged. No new definitive functional annotations.','Bubble denominator: all cells in a source or stage-condition row; composition is descriptive, not an animal-level test. Dataset and time are partly confounded.','Requested PDF-only/TNR style overrides generic SVG/TIFF and Arial defaults. Cairo vector-only outputs with individually generated axis text grobs.','All artifacts stay on the server. No local data/results download. PDF structure checks do not establish target-editor import behavior; no editor import test.'),file.path(out,'README.txt'))
message('COMPLETE: all RPCA UMAPs and cluster DotPlots exported on server.')
