options(stringsAsFactors=FALSE,warn=1)
root <- Sys.getenv("STUDY_PROJECT")
.libPaths(c(file.path(root,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(grid);library(systemfonts)})
out <- file.path(root,'132_YY1_neuron_and_R2_evidence_20261018')
o <- readRDS(file.path(out,'objects/evidence_plot_data.rds'))
stopifnot(any(system_fonts()$family=='Times New Roman'),capabilities('cairo'))
ink <- '#344B56';axiscol <- '#263D46';faint <- '#E1E6E7'
fills <- c(control='#C3D5DD',epilepsy='#F0D1BF')
pts <- c(control='#7496AB',epilepsy='#CD9E83')
aud <- list();points_aud <- list();current <- '';ni <- 0L
tx <- function(s,x,y,size=10,face='plain',just='centre',col=ink,rot=0) {
  ni <<- ni+1L
  g <- textGrob(s,x,y,rot=rot,just=just,name=paste0('label_',ni),gp=gpar(fontfamily='Times New Roman',fontsize=size,fontface=face,col=col))
  w <- convertWidth(grobWidth(g),'npc',TRUE);h <- convertHeight(grobHeight(g),'npc',TRUE)
  shift <- if(just=='left')0 else if(just=='right')1 else .5
  aud[[length(aud)+1L]] <<- data.table(file=current,text=s,left=x-shift*w,right=x+(1-shift)*w,y=y,height=h,fontsize=size,rotation=rot)

  if(rot==0)grid.rect(x+(.5-shift)*w,y,width=w+.0005,height=h+.0005,gp=gpar(fill='white',col=NA))
  if(rot!=0)grid.rect(x,y,width=w+.0005,height=h+.0005,gp=gpar(fill='white',col=NA))
  grid.draw(g)
}
ln <- function(x,y,col=axiscol,lwd=1,lty=1)grid.lines(x,y,gp=gpar(col=col,lwd=lwd,lty=lty))
fmt <- function(v)ifelse(is.na(v),'NA',ifelse(v<.001,formatC(v,digits=2,format='e'),formatC(v,digits=3,format='f')))
op <- function(name,w,h) {
  current <<- name
  cairo_pdf(file.path(out,'figures',name),width=w/25.4,height=h/25.4,family='Times New Roman',onefile=TRUE)
  grid.newpage()
}
boxpanel <- function(d,y,left,right,bottom,top,ylab,panel,title,subtitle,stat1,stat2,extra='',ylabx=NULL) {
  mid <- (left+right)/2;v <- d[[y]];rr <- range(v);pad <- diff(rr)*.13
  if(pad==0)pad <- .1
  rr <- rr+c(-pad,pad);ym <- function(z)bottom+(z-rr[1])/diff(rr)*(top-bottom)
  titley <- top+.137
  tx(panel,left-.04,titley,13,'bold','left');tx(title,mid,titley,13,'bold')
  tx(subtitle,mid,top+.105,9.3);tx(stat1,mid,top+.072,9.5,'bold');tx(stat2,mid,top+.043,9.2)
  ln(c(left,left,right),c(top,bottom,bottom),lwd=1.9)
  tt <- pretty(rr,n=4);tt <- tt[tt>rr[1]&tt<rr[2]]
  for(t in tt){ln(c(left-.005,left),rep(ym(t),2),lwd=1.5);tx(format(t,trim=TRUE),left-.012,ym(t),9,'bold','right')}
  tx(ylab,if(is.null(ylabx))left-.067 else ylabx,(bottom+top)/2,9.8,'bold',rot=90)
  for(g in 1:2) {
    cnd <- c('control','epilepsy')[g];dd <- d[condition==cnd];x <- left+diff(c(left,right))*c(.29,.76)[g]
    bw <- (right-left)*.28;b <- boxplot.stats(dd[[y]],coef=1.5)$stats
    ln(rep(x,2),ym(b[c(1,5)]),lwd=1.1)
    for(j in c(1,5))ln(x+c(-.015,.015),rep(ym(b[j]),2),lwd=1.1)
    grid.rect(x,mean(ym(b[c(2,4)])),bw,diff(ym(b[c(2,4)])),gp=gpar(fill=fills[cnd],col=axiscol,lwd=1.35))
    ln(x+c(-bw/2,bw/2),rep(ym(b[3]),2),lwd=2)
    xx <- x+runif(nrow(dd),-.022,.022)
    for(j in seq_len(nrow(dd)))grid.points(xx[j],ym(dd[[y]][j]),pch=21,size=unit(2,'mm'),gp=gpar(fill=pts[cnd],col='white',lwd=.3))
    points_aud[[length(points_aud)+1L]] <<- data.table(file=current,panel=panel,unit_id=dd$unit_id,x=xx,y=ym(dd[[y]]),value=dd[[y]])
    tx(c('Control','Epilepsy')[g],x,bottom-.026,10.5,'bold');tx(paste0('n = ',nrow(dd)),x,bottom-.050,9)
  }
  if(nchar(extra))tx(extra,mid,bottom-.078,9)
}
set.seed(20261018)

op('01_neuronal_YY1_mRNA_case_control.pdf',210,160)
tx('Neuronal YY1 mRNA | pooled case-control comparison',.045,.96,15,'bold','left')
tx('Original RNA counts aggregated within each neuronal type and animal/sample unit',.045,.923,10,'plain','left')
for(k in 1:2) {
  ty <- c('Excitatory_neuron','Inhibitory_neuron')[k]
  d <- o$neuron_plot[celltype==ty&cohort=='all40']
  s <- o$neuron_statistics[celltype==ty&cohort=='all40'&model=='stage_complexity']
  boxpanel(d,'YY1_TMM_voom_logCPM',c(.12,.61)[k],c(.47,.96)[k],.23,.70,'YY1 TMM log2 CPM',letters[k],
    c('Excitatory neurons','Inhibitory neurons')[k],'40 units | stage + RNA complexity',
    paste0('p = ',fmt(s$p),' | BH(2 types) = ',fmt(s$q_BH_two_neuronal_types)),
    sprintf('log2FC = %.3f [%.3f, %.3f]',s$log2FC,s$ci_low,s$ci_high),
    paste0('Transcriptome FDR = ',fmt(s$q_BH_all_tested_genes)))
}
tx('One point per animal/sample unit; 19 control and 21 epilepsy. No cell-level testing.',.045,.108,9.5,'plain','left')
tx('Boxes: median and IQR; whiskers: 1.5 x IQR. All observations are shown.',.045,.080,9.5,'plain','left')
tx('TMM/voom/limma; adjusted model statistics annotate unadjusted pooled expression distributions.',.045,.052,9.2,'plain','left')
tx('YY1 mRNA abundance is not YY1 protein activity, and is not the R2 activity estimate.',.045,.024,9.2,'plain','left')
dev.off()

op('02_R2_YY1_SREBF2_evidence.pdf',210,205)
tx('R2 | YY1 as an upstream candidate, not a proven mechanism',.045,.970,14,'bold','left')
tx('31 paired animal/sample units | 14 control, 17 epilepsy | 4,812 R2 nuclei',.045,.940,10,'plain','left')
d <- copy(o$R2_units);d[,YY1_score_z:=as.numeric(scale(YY1_independent_ULM))]
s <- o$R2_originalDE
boxpanel(d,'YY1_score_z',.12,.47,.590,.755,'YY1 footprint (z)','a','YY1 transcriptional footprint',
 'CollecTRI ULM | 56 non-overlap targets',paste0('p = ',fmt(s$p),' | original FDR = ',fmt(s$q_BH)),
 sprintf('Disease effect = %.2f SD [%.2f, %.2f]',s$beta,s$ci_low,s$ci_high),ylabx=.041)
s <- o$R2_mRNA[model=='primary_stage_complexity']
boxpanel(d,'YY1_mRNA_logCPM',.61,.96,.590,.755,'YY1 TMM log2 CPM','b','YY1 mRNA in the same R2 cohort',
 'Gene expression, not inferred activity',paste0('p = ',fmt(s$p),' | transcriptome FDR = ',fmt(s$q_BH_all_5827_genes)),
 sprintf('log2FC = %.2f [%.2f, %.2f]',s$log2FC,s$CI_low,s$CI_high),ylabx=.538)

res <- o$R2_residuals;a <- o$R2_originalASS[endpoint=='Doro_full_SREBF2']
left <- .12;right <- .47;bottom <- .155;top <- .385
tx('c',left-.04,.488,13,'bold','left');tx('Within-R2 conditional association',.295,.488,12,'bold')
tx(paste0('Standardized beta = ',sprintf('%.3f',a$beta),' | p = ',fmt(a$p)),.295,.458,9.5,'bold')
tx(paste0('Original FDR = ',fmt(a$q_BH),' | HC3 p = ',fmt(a$p_HC3)),.295,.430,9.3)
xr <- range(res$YY1_residual);xr <- xr+c(-.12,.12);yr <- range(res$SREBF2_residual);yr <- yr+c(-.12,.12)
xm <- function(x)left+(x-xr[1])/diff(xr)*(right-left);ym <- function(y)bottom+(y-yr[1])/diff(yr)*(top-bottom)
ln(c(left,left,right),c(top,bottom,bottom),lwd=1.9)
for(t in pretty(xr,4)){if(t>xr[1]&t<xr[2]){ln(rep(xm(t),2),c(bottom,bottom-.004),lwd=1.4);tx(format(t,trim=TRUE),xm(t),bottom-.016,9,'bold')}}
for(t in pretty(yr,4)){if(t>yr[1]&t<yr[2]){ln(c(left-.004,left),rep(ym(t),2),lwd=1.4);tx(format(t,trim=TRUE),left-.010,ym(t),9,'bold','right')}}
f <- lm(SREBF2_residual~YY1_residual,res);xx <- seq(xr[1],xr[2],length.out=200);yp <- predict(f,data.frame(YY1_residual=xx));ii <- yp>=yr[1]&yp<=yr[2]
ln(xm(xx[ii]),ym(yp[ii]),col='#8395A0',lwd=1.5)
for(i in seq_len(nrow(res)))grid.points(xm(res$YY1_residual[i]),ym(res$SREBF2_residual[i]),pch=21,size=unit(2.1,'mm'),gp=gpar(fill=pts[as.character(res$condition[i])],col='white',lwd=.3))
points_aud[[length(points_aud)+1L]] <- data.table(file=current,panel='c',unit_id=res$unit_id,x=xm(res$YY1_residual),y=ym(res$SREBF2_residual),value=res$SREBF2_residual)
tx('R2 YY1 footprint residual',.295,bottom-.043,9.8,'bold');tx('R2 SREBF2 footprint residual',.041,mean(c(bottom,top)),9.8,'bold',rot=90)
tx('Adjusted for stage, disease and R2 RNA complexity',.295,.090,8.6)

left <- .66;right <- .94;bottom <- .155;top <- .385
tx('d',.57,.488,13,'bold','left');tx('R2 common-network coefficients',.79,.488,12,'bold')
tx('CellOracle ridge GRN | 155 technical partitions',.79,.458,9.2)
tx('31 biological units; no edge-specific causal test',.79,.430,9)
nw <- fread(file.path(out,'tables/08_YY1_R2_network_and_observational_evidence.csv'))
xm <- function(x)left+(x+.17)/.36*(right-left)
ln(rep(xm(0),2),c(bottom,top),col='#A8B4B9',lwd=1,lty=2)
for(k in 1:2) {
 s <- nw[target==c('SREBF2','SREBF1')[k]];y <- c(.327,.216)[k]
 tx(c('YY1 to SREBF2','YY1 to SREBF1')[k],.597,y+.035,9.5,'bold','left')
 ln(xm(c(s$existing_raw_coef,s$existing_adjusted_coef)),rep(y,2),col='#C4CFD1',lwd=1.5)
 grid.points(xm(s$existing_raw_coef),y,pch=1,size=unit(2.9,'mm'),gp=gpar(col='#A896B2',lwd=1.5))
 grid.points(xm(s$existing_adjusted_coef),y,pch=16,size=unit(2.4,'mm'),gp=gpar(col='#67978E'))
 tx(sprintf('Raw %+.3f | adjusted %+.3f',s$existing_raw_coef,s$existing_adjusted_coef),.79,y-.026,8.8)
}
ln(c(left,right),rep(bottom,2),lwd=1.9)
for(t in c(-.1,0,.1)){ln(rep(xm(t),2),c(bottom,bottom-.004),lwd=1.4);tx(format(t,trim=TRUE),xm(t),bottom-.016,9,'bold')}
tx('Inferred signed regression weight',.79,bottom-.043,9.8,'bold')
tx('Raw: open circle. Covariate-adjusted: filled circle.',.79,.090,8.6)
tx('a,b: epilepsy minus control, stage + RNA complexity. c: same-unit association, not neuron-to-R2 signalling.',.045,.049,8.6,'plain','left')
tx('Full-family FDR is retained. No direct binding, YY1 protein activity or SREBP2 processing is established.',.045,.023,8.6,'plain','left')
dev.off()

op('03_R2_YY1_all_downstream_checks.pdf',210,160)
tx('R2 YY1 | complete downstream association audit',.045,.962,15,'bold','left')
tx('Same 31 units | stage + disease + RNA complexity | positive slope is not causality',.045,.925,10,'plain','left')
dd <- copy(o$R2_originalASS)
eps <- c('Doro_full_SREBF2','Doro_full_SREBF1','SCENIC_SREBF2_non_synthesis_non_Doro1',
 'D09_Cholesterol_sterol_synthesis','D26_Mevalonate_precursor_synthesis','SREBF2_mRNA','SREBF1_mRNA')
labs <- c('SREBF2 RNA footprint','SREBF1 RNA footprint','Non-overlap SCENIC-target score','D09 sterol synthesis UCell','D26 mevalonate UCell','SREBF2 mRNA','SREBF1 mRNA')
dd <- dd[match(eps,endpoint)];xx <- function(x).405+(x+.35)/1.5*.285
tx('Outcome',.045,.851,10,'bold','left');tx('beta [95% CI]',.55,.851,10,'bold')
for(j in 1:3)tx(c('Raw p','Original q','HC3 p')[j],c(.747,.843,.940)[j],.851,9.5,'bold')
ln(rep(xx(0),2),c(.22,.81),col='#B1BDC1',lty=2)
for(i in 1:7) {
 y <- .78-(i-1)*.081
 tx(labs[i],.045,y,9.8,'plain','left');a <- dd[i]
 ln(xx(c(a$ci_low,a$ci_high)),rep(y,2),col='#9AAFB5',lwd=1.6)
 grid.points(xx(a$beta),y,pch=16,size=unit(2.5,'mm'),gp=gpar(col=if(i==1)'#739F96'else'#9AAFB5'))
 for(j in 1:3)tx(fmt(c(a$p,a$q_BH,a$p_HC3)[j]),c(.747,.843,.940)[j],y,9.4)
}
ln(c(.405,.69),c(.22,.22),lwd=1.9)
for(t in c(0,.5,1)){ln(rep(xx(t),2),c(.22,.213),lwd=1.3);tx(format(t,trim=TRUE),xx(t),.191,9,'bold')}
tx('Standardized conditional association',.55,.157,10,'bold')
tx('Points: standardized OLS coefficients; bars: model-based 95% CI. HC3: robust-SE sensitivity.',.045,.109,9.3,'plain','left')
tx('Original FDR families are retained separately for TF footprints, secondary programs and TF mRNA.',.045,.081,9.1,'plain','left')
tx('The non-overlap SCENIC check is a target-expression score, not motif binding or AUCell validation.',.045,.053,9.1,'plain','left')
tx('Several checks do not retain nominal support; they are not omitted or replaced by favourable models.',.045,.025,9.1,'plain','left')
dev.off()

ta <- rbindlist(aud);fwrite(ta,file.path(out,'qa/figure_text_geometry.csv'))
fwrite(rbindlist(points_aud),file.path(out,'qa/figure_all_point_positions.csv'))
stopifnot(all(ta[rotation==0]$left>=0),all(ta[rotation==0]$right<=1),all(ta$fontsize>=8.6),
 nrow(rbindlist(points_aud))==80+62+31)
writeLines(c('R/grid-only vector PDFs; live Times New Roman text; every tick a separate text grob.',
 'User style override: Times New Roman, bold axes, muted colours, PDF-only. No raster previews or local downloads.',
 'All original animal/sample units retained. No gene/animal/stage removed to obtain smaller p values.',
 'Original full-family FDR retained; neuronal BH2 is separately identified and not substituted for transcriptome FDR.',
 'Automated text-boundary and object QA only; actual target-editor import and visual review not claimed.'),file.path(out,'qa/figure_contract.txt'))
file.copy(file.path(root,'6_01_YY1_evidence_figures.R'),file.path(out,'scripts/6_01_YY1_evidence_figures.R'),overwrite=TRUE)
message('THREE_YY1_PDF_FIGURES_COMPLETE')
