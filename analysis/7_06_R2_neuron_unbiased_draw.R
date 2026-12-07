options(stringsAsFactors=FALSE,warn=1)
root <- Sys.getenv("STUDY_PROJECT")
out <- file.path(root,'170_R2_neuron_genomewide_association_20261027')
.libPaths(c(file.path(dirname(root),'envs/R-4.4-library'),file.path(root,'60_full_CellChat_20261002/software/R_libs_4.4'),file.path(root,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(grid);library(systemfonts);library(jsonlite)})
stopifnot(file.exists(file.path(out,'ANALYSIS_COMPLETE.txt')),capabilities('cairo'),any(system_fonts()$family=='Times New Roman'))
r <- readRDS(file.path(out,'objects/combined_results.rds'))
g <- copy(r$gsea[model=='primary']);a <- copy(r$associations[model=='primary'])
ink <- '#40545E';muted <- '#7D8D94';blue <- '#7496AB';peach <- '#CD9E83'
pal <- colorRampPalette(c('#88A9BE','#FAFAF8','#D2A187'))(401)
audits <- list();tn <- 0L;pageid <- '';W<-210;H<-200
openpdf <- function(n,h){H<<-h;pageid<<-n;cairo_pdf(file.path(out,'figures',n),width=210/25.4,height=h/25.4,family='Times New Roman');grid.newpage();pushViewport(viewport(xscale=c(0,210),yscale=c(0,h),clip='off'))}
closepdf <- function(){popViewport();dev.off()}
tx <- function(s,x,y,size=10,face='plain',just='left',rot=0,col=ink){
 tn<<-tn+1L;name<-paste0('text_',tn)
 gr<-textGrob(s,unit(x,'native'),unit(y,'native'),just=c(just,'centre'),rot=rot,name=name,
              gp=gpar(fontfamily='Times New Roman',fontface=face,fontsize=size,col=col,lineheight=1.02))
 ww<-convertWidth(grobWidth(gr),'mm',TRUE);hh<-convertHeight(grobHeight(gr),'mm',TRUE)
 if(rot==0){left<-x-if(just=='centre')ww/2 else if(just=='right')ww else 0;right<-left+ww;bottom<-y-hh/2;top<-y+hh/2}

 else {left<-x-ww/2;right<-x+ww/2;bottom<-y-hh/2;top<-y+hh/2}
 stopifnot(left>=.5,right<=W-.5,bottom>=.5,top<=H-.5)
 audits[[length(audits)+1L]]<<-data.table(file=pageid,name,label=as.character(s),left,right,bottom,top,rotation=rot,size)
 grid.rect(unit(.15,'native'),unit(.15,'native'),width=unit(.01,'mm'),height=unit(.01,'mm'),gp=gpar(fill='white',col=NA));grid.draw(gr)
}
ln <- function(x,y,col=ink,lwd=1,lty=1)grid.lines(unit(x,'native'),unit(y,'native'),gp=gpar(col=col,lwd=lwd,lty=lty))
dot <- function(x,y,r=1,col=ink)grid.circle(unit(x,'native'),unit(y,'native'),r=unit(r,'mm'),gp=gpar(fill=col,col='white',lwd=.5))
fmt <- function(v)if(v<.001)formatC(v,format='e',digits=1) else sprintf('%.3f',v)
shortpath <- function(s)gsub('_',' ',sub('^(GOBP|REACTOME)_','',s))
ctlabel <- function(s)if(s=='Excitatory_neuron')'Excitatory neurons'else'Inhibitory neurons'
ctshort <- function(s)if(s=='Excitatory_neuron')'Exc. neuron'else'Inh. neuron'
preds <- c('D09','D26','Srebf2');cts<-c('Excitatory_neuron','Inhibitory_neuron')

candidate<-g[,.(best_q=min(q_global_model,na.rm=TRUE),best_p=min(pval,na.rm=TRUE),max_abs_NES=max(abs(NES),na.rm=TRUE)),by=pathway]
setorder(candidate,best_q,best_p,-max_abs_NES,pathway)
chosen <- character()
accept<-function(nm){
 genes<-r$pathways[[nm]]
 overlap<-if(length(chosen))vapply(chosen,function(k)length(intersect(genes,r$pathways[[k]]))/length(union(genes,r$pathways[[k]])),numeric(1))else 0
 all(overlap<.6)
}

for(round in 1:2)for(ct in cts)for(pr in preds){
 pool<-g[celltype==ct & predictor==pr][order(q_global_model,pval,-abs(NES),pathway)]
 for(nm in pool$pathway)if(!nm%in%chosen && accept(nm)){chosen<-c(chosen,nm);break}
}
for(nm in candidate$pathway){
 if(length(chosen)>=14)break
 if(!nm%in%chosen && accept(nm))chosen<-c(chosen,nm)
 if(length(chosen)==14)break
}
chosen<-candidate[pathway%in%chosen]$pathway
stopifnot(length(chosen)>0)
sel<-merge(data.table(pathway=chosen,display_rank=seq_along(chosen)),candidate,by='pathway',sort=FALSE)
fwrite(sel,file.path(out,'tables/17_display_pathway_selection_unrestricted.csv'))
fg<-copy(g[pathway%in%chosen]);fg[,`:=`(display_row=match(pathway,chosen),display_col=match(predictor,preds)+ifelse(celltype==cts[2],3,0))]
fwrite(fg,file.path(out,'tables/18_function_heatmap_source_data.csv'))
hh <- 85+length(chosen)*9
openpdf('01_unbiased_functional_association_heatmap.pdf',hh)
tx('R2 pathways and the neuronal transcriptome',8,H-9,17,'bold')
tx('Genome-wide ranking | disease- and stage-adjusted | no custom neuronal modules',8,H-18,10)
colx<-c(127,140,153,174,187,200)
tx('Excitatory neurons',140,H-29,11,'bold','centre');tx('Inhibitory neurons',187,H-29,11,'bold','centre')
for(j in 1:6)tx(preds[(j-1)%%3+1],colx[j],H-38,10.5,if(preds[(j-1)%%3+1]=='Srebf2')'bold.italic'else'bold','centre')
lim <- ceiling(max(abs(fg$NES),na.rm=TRUE)*2)/2
colour <- function(x)pal[1+round((pmax(-lim,pmin(lim,x))+lim)/(2*lim)*400)]
for(i in seq_along(chosen)){
 yy<-H-49-(i-1)*9
  lines<-strwrap(shortpath(chosen[i]),width=52)
  if(length(lines)>2)lines<-c(lines[1],paste0(substr(lines[2],1,48),'...'))
  label<-paste(lines,collapse='\n')
 tx(label,8,yy,9.3)
 for(j in 1:6){
  v<-fg[display_row==i & display_col==j]
  if(nrow(v)!=1||!is.finite(v$NES)){
   grid.rect(unit(colx[j],'native'),unit(yy,'native'),width=unit(11.3,'mm'),height=unit(7.6,'mm'),gp=gpar(fill='#F0F2F2',col=NA));next
  }
  grid.rect(unit(colx[j],'native'),unit(yy,'native'),width=unit(11.3,'mm'),height=unit(7.6,'mm'),gp=gpar(fill=colour(v$NES),col=NA))
  tx(sprintf('%.1f',v$NES),colx[j],yy,8.5,if(v$q_global_model<.05)'bold'else'plain','centre')
  if(v$q_global_model<.05)dot(colx[j]+4.3,yy+2.4,.38,ink)
 }
}
tx('Association enrichment (NES)',111,30,9.7,'bold','centre')
for(i in 1:180)grid.rect(unit(65+(i-.5)/180*92,'native'),unit(24,'native'),width=unit(92/180+.02,'mm'),height=unit(3,'mm'),gp=gpar(fill=colour(-lim+(i-.5)/180*2*lim),col=NA))
for(t in c(-lim,0,lim))tx(sprintf('%.1f',t),65+(t+lim)/(2*lim)*92,18,9,'bold','centre')
tx('Negative association',8,24,9);tx('Positive',164,24,9)
dot(10,9,.5,ink);tx('Global BH q < 0.05; all pathway tests retained in the full table.',13,9,8.8)
closepdf()

displaygenes <- list();points <- list();scaudit<-list()
geneformat<-function(s){if(nchar(s)>1)paste0(substr(s,1,1),tolower(substr(s,2,nchar(s))))else s}
openpdf('02_data_selected_core_gene_associations.pdf',198)
tx('R2 state and data-selected neuronal genes',8,189,17,'bold')
tx('31 author sample IDs | adjusted associations | exploratory display selection',8,180,10)
dot(134,173,1.1,blue);tx('Control',137,173,9);dot(166,173,1.1,peach);tx('Epilepsy',169,173,9)
for(i in seq_along(cts)){
 ct<-cts[i];obj<-readRDS(file.path(out,'objects',paste0(ct,'_full_analysis.rds')))
 for(j in seq_along(preds)){
  pr<-preds[j];en<-g[celltype==ct & predictor==pr][order(q_global_model,pval,-abs(NES),pathway)]
  best<-en[1];core<-strsplit(best$leadingEdge,';',fixed=TRUE)[[1]]
  choices<-a[celltype==ct & predictor==pr & gene%in%core][order(q_global_model,p,gene)]
  if(nrow(choices)==0)choices<-a[celltype==ct & predictor==pr][order(q_global_model,p,gene)]
  st<-choices[1];gene<-st$gene
  fit<-obj[[paste0('fit_',pr)]];mm<-fit$meta;X<-fit$X;X0<-X[,colnames(X)!='x',drop=FALSE]
  k<-match(gene,rownames(obj$v$E));w<-as.numeric(obj$v$weights[k,]);yv<-as.numeric(obj$v$E[k,])
  xr<-as.numeric(lm.wfit(X0,mm$x,w)$residuals);yr<-as.numeric(lm.wfit(X0,yv,w)$residuals)
  bcheck<-sum(w*xr*yr)/sum(w*xr*xr);stopifnot(abs(bcheck-st$beta)<1e-8)
  po<-data.table(celltype=ct,predictor=pr,gene,unit_id=mm$unit_id,condition=as.character(mm$condition),stage=as.character(mm$stage),dataset=mm$dataset,x_residual=xr,y_residual=yr,x_R2=mm$x,neuron_logCPM=yv,voom_weight=w)
  points[[length(points)+1L]]<-po
  displaygenes[[length(displaygenes)+1L]]<-cbind(st,data.table(selection_pathway=best$pathway,selection_pathway_q=best$q_global_model,selection_rule='Smallest gene q/p among leading-edge genes of the best unrestricted pathway; no synapse or disease-direction filter'))
  left<-16+(j-1)*66;right<-left+48;bottom<-if(i==1)100 else 16;top<-bottom+44
  ptop<-top+21
  tx(geneformat(gene),(left+right)/2,ptop,12,'bold.italic','centre')
  tx(paste(ctshort(ct),'|',if(pr=='Srebf2')'R2 mRNA'else pr),(left+right)/2,ptop-6,9.8,'bold','centre')
  tx(paste0('b = ',sprintf('%.2f',st$beta),'; P = ',fmt(st$p)),(left+right)/2,ptop-12,8.5,just='centre')
  tx(paste0('Global q = ',fmt(st$q_global_model)),(left+right)/2,ptop-17,8.2,just='centre')
  xb<-pretty(range(xr),n=3);yb<-pretty(range(yr),n=3)
  xl<-range(c(xr,xb));yl<-range(c(yr,yb));xl<-xl+c(-1,1)*diff(xl)*.04;yl<-yl+c(-1,1)*diff(yl)*.05
  mx<-function(x)left+(x-xl[1])/diff(xl)*(right-left)
  my<-function(y)bottom+(y-yl[1])/diff(yl)*(top-bottom)
  if(0>xl[1]&&0<xl[2])ln(rep(mx(0),2),c(bottom,top),'#E3E8E8',.65)
  if(0>yl[1]&&0<yl[2])ln(c(left,right),rep(my(0),2),'#E3E8E8',.65)

  line_x<-xl
  if(abs(st$beta)>1e-12){allowed<-sort(yl/st$beta);line_x<-c(max(xl[1],allowed[1]),min(xl[2],allowed[2]))}
  if(line_x[1]<line_x[2])ln(mx(line_x),my(st$beta*line_x),ink,1.6)
  for(h in seq_len(nrow(po)))dot(mx(xr[h]),my(yr[h]),1.05,if(mm$condition[h]=='control')blue else peach)
  ln(c(left,right),rep(bottom,2),lwd=2.1);ln(rep(left,2),c(bottom,top),lwd=2.1)
  for(v in xb){ln(rep(mx(v),2),c(bottom,bottom-1.2),lwd=1.5);tx(format(v,trim=TRUE),mx(v),bottom-3.7,8.2,'bold','centre')}
  for(v in yb){ln(c(left,left-1.2),rep(my(v),2),lwd=1.5);tx(format(v,trim=TRUE),left-2,my(v),8.2,'bold','right')}
  xlabel<-if(pr=='Srebf2')expression('R2 '*italic(Srebf2)*' residual')else paste0('R2 ',pr,' residual')
  tx(xlabel,(left+right)/2,bottom-8.6,9,'bold','centre')
  tx('Neuronal expression residual',left-10,(top+bottom)/2,8.8,'bold','centre',rot=90)
  scaudit[[length(scaudit)+1L]]<-data.table(celltype=ct,predictor=pr,gene,n=nrow(po),plotted_points=nrow(po),FWL_beta=bcheck,reported_beta=st$beta)
 }
}
closepdf()
dg<-rbindlist(displaygenes);pp<-rbindlist(points)
dg<-merge(dg,r$disease[model=='stage_adjusted',.(celltype,gene,disease_log2FC,disease_p=p,disease_q=q_global_model)],by=c('celltype','gene'),all.x=TRUE,sort=FALSE)
fwrite(dg,file.path(out,'tables/19_data_selected_core_gene_statistics.csv'))
fwrite(pp,file.path(out,'tables/20_all_core_gene_scatter_points.csv'))
fwrite(rbindlist(scaudit),file.path(out,'qa/core_gene_model_reconstruction.csv'))
ta<-rbindlist(audits);fwrite(ta,file.path(out,'qa/figure_text_geometry.csv'))
overlaps<-list()
for(fi in unique(ta$file)){
 d<-ta[file==fi]
 for(i in seq_len(nrow(d)-1))for(j in (i+1):nrow(d)){
  dx<-min(d$right[i],d$right[j])-max(d$left[i],d$left[j]);dy<-min(d$top[i],d$top[j])-max(d$bottom[i],d$bottom[j])
  if(dx>.2&&dy>.2)overlaps[[length(overlaps)+1L]]<-data.table(file=fi,label1=d$label[i],label2=d$label[j],dx,dy)
 }
}
collision_table<-if(length(overlaps))rbindlist(overlaps,fill=TRUE)else data.table(file=character(),label1=character(),label2=character(),dx=numeric(),dy=numeric())
fwrite(collision_table,file.path(out,'qa/text_collisions.csv'))
write_json(list(status=if(length(overlaps))'REPAIR_REQUIRED'else'PASS_R_GEOMETRY',figure_count=2,
  selected_pathways=length(chosen),core_gene_panels=6,scatter_points=nrow(pp),text_collisions=length(overlaps),
  source_data_complete=TRUE,manual_visual_review=FALSE,editor_import_test=FALSE,server_only=TRUE),
  file.path(out,'qa/figure_geometry_QA.json'),pretty=TRUE,auto_unbox=TRUE)
if(length(overlaps))stop('Text geometry collisions found; repair before delivery.')
writeLines('FIGURES_COMPLETE',file.path(out,'FIGURES_COMPLETE.txt'))
cat('FIGURES COMPLETE\n');print(dg[,.(celltype,predictor,gene,beta,p,q_global_model,selection_pathway)])
