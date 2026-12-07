options(stringsAsFactors=FALSE)
root<-Sys.getenv("STUDY_PROJECT")
out<-file.path(root,'197_Figure5CD_exact31_20261105')
suppressPackageStartupMessages({library(grid);library(data.table);library(jsonlite);library(systemfonts)})
stopifnot(any(system_fonts()$family=='Times New Roman'))
s<-readRDS(file.path(out,'objects/exact31_results.rds'));eff<-s$effects;pts<-s$points
stopifnot(nrow(eff)==4,nrow(pts)==124,all(eff$n==31))
ink<-'#40545E';rule<-'#DFE5E6';cc<-c(control='#8EAABB',epilepsy='#CEA58F')
nc<-c(Excitatory_neuron='#7596A7',Inhibitory_neuron='#A08EA8')
audit<-list();tick_audit<-list();file_id<-'';W<-210;H<-100;ni<-0
tx<-function(label,x,y,size=7.5,face='plain',just='left',col=ink,rot=0){
 ni<<-ni+1;g<-textGrob(label,unit(x,'native'),unit(y,'native'),just=c(just,'centre'),rot=rot,name=paste0('text_',ni),gp=gpar(fontfamily='Times New Roman',fontface=face,fontsize=size,col=col))
 q<-editGrob(g,rot=0);ww<-convertWidth(grobWidth(q),'mm',TRUE);hh<-convertHeight(grobHeight(q),'mm',TRUE)
 if(rot==90){tmp<-ww;ww<-hh;hh<-tmp;left<-x-ww/2}else left<-x-if(just=='centre')ww/2 else if(just=='right')ww else 0
 stopifnot(left>=.2,left+ww<=W-.2,y-hh/2>=.1,y+hh/2<=H-.1)
 audit[[length(audit)+1]]<<-data.table(file=file_id,label,left,right=left+ww,bottom=y-hh/2,top=y+hh/2,size)
 grid.rect(unit(.05,'native'),unit(.05,'native'),width=unit(.01,'mm'),height=unit(.01,'mm'),gp=gpar(fill='white',col=NA))
 grid.draw(g)
}
ln<-function(x,y,col=ink,lwd=1,lty=1)grid.lines(unit(x,'native'),unit(y,'native'),gp=gpar(col=col,lwd=lwd,lty=lty))
pt<-function(x,y,col,stage='4d',r=.8){
 gp<-gpar(fill=col,col='white',lwd=.4)
 if(stage=='4d')grid.circle(unit(x,'native'),unit(y,'native'),r=unit(r,'mm'),gp=gp)
 if(stage=='3w'){aa<-pi/2+2*pi*(0:2)/3;grid.polygon(unit(x+r*1.4*cos(aa),'native'),unit(y+r*1.4*sin(aa),'native'),gp=gp)}
 if(stage=='6w')grid.rect(unit(x,'native'),unit(y,'native'),width=unit(r*1.75,'mm'),height=unit(r*1.75,'mm'),gp=gp)
}
fmtp<-function(p)if(p<.001)formatC(p,format='e',digits=1)else trimws(formatC(p,format='g',digits=3))
start<-function(id,w){file_id<<-id;W<<-w;grDevices::cairo_pdf(file.path(out,'figures',paste0(id,'.pdf')),width=w/25.4,height=H/25.4,family='Times New Roman');grid.newpage();pushViewport(viewport(xscale=c(0,w),yscale=c(0,H)))}
finish<-function(){popViewport();dev.off()}
drawC<-function(){
 tx('(C)',2,96,10,'bold');tx('R2 biosynthesis and neuronal programs',11,96,9,'bold')
 tx('31 complete sample IDs | raw P values',4,88,7)
 tx('Neuronal program',4,82,7.5,'bold');tx('Association',68,82,7.5,'bold','centre');tx('P value',97,82,7.5,'bold','centre')
 tx('Excitatory neurons',4,76,7.8,'bold',col=nc[1]);tx('Inhibitory neurons',4,43,7.8,'bold',col=nc[2])
 xlim<-range(c(0,eff$ci_lo,eff$ci_hi));xlim<-xlim+c(-1,1)*.05*diff(xlim)
 mx<-function(v)53+(v-xlim[1])/diff(xlim)*30
 for(yy in list(c(51,73),c(18,40)))ln(rep(mx(0),2),yy,col='#ABB7BA',lwd=.7,lty=2)
 ypos<-c(68,54,35,21)
 for(i in 1:4){e<-eff[i];y<-ypos[i];cl<-nc[e$celltype]
  tx(if(e$program=='Synaptic vesicle')e$program else 'Glutamatergic /\nplasticity',4,y,7.4,'bold')
  ln(mx(c(e$ci_lo,e$ci_hi)),c(y,y),cl,1.4)
  for(v in c(e$ci_lo,e$ci_hi))ln(rep(mx(v),2),c(y-1.0,y+1.0),cl,1.2)
  pt(mx(e$beta),y,cl,r=1.0)
  tx(sprintf('%.3f [%.3f, %.3f]',e$beta,e$ci_lo,e$ci_hi),68,y-4.9,6.4,just='centre')
  tx(fmtp(e$p),97,y,7.3,'bold','centre')
 }
 ln(c(53,83),c(12,12),lwd=1.7)
 ticks<-pretty(xlim,3);ticks<-ticks[ticks>=xlim[1]&ticks<=xlim[2]]
 for(v in ticks){xx<-mx(v);ln(c(xx,xx),c(12,10.6),lwd=1.3);tx(sprintf('%.1f',v),xx,8,7,'bold','centre')}
 tx('Standardized association',68,3,7.3,'bold','centre')
}
drawD<-function(off=0){
 T<-function(label,x,y,...)tx(label,x+off,y,...)
 L<-function(x,y,...)ln(x+off,y,...)
 P<-function(x,y,...)pt(x+off,y,...)
 T('(D)',2,96,10,'bold');T('Adjusted neuronal associations',11,96,9,'bold')
 T('Synaptic vesicle',31,88,7.7,'bold','centre');T('Glutamatergic / plasticity',80,88,7.7,'bold','centre')
 T('Excitatory neurons',11,81,7.5,'bold',col=nc[1]);T('Inhibitory neurons',11,46,7.5,'bold',col=nc[2])
 xr<-range(pts$x_residual);xr<-xr+c(-1,1)*.08*diff(xr)
 yr<-range(pts$y_residual);yr<-yr+c(-1,1)*.08*diff(yr)
 xt<-pretty(xr,3);xt<-xt[xt>=xr[1]&xt<=xr[2]];yt<-pretty(yr,3);yt<-yt[yt>=yr[1]&yt<=yr[2]]
 for(i in 1:4){e<-eff[i];d<-pts[id==e$id];colid<-if(i%%2==1)1 else 2
  xb<-c(15,64)[colid];yb<-if(i<=2)53 else 18;pw<-33;ph<-21
  px<-function(v)xb+(v-xr[1])/diff(xr)*pw;py<-function(v)yb+(v-yr[1])/diff(yr)*ph
  T(sprintf('beta = %.3f | P = %s',e$beta,fmtp(e$p)),xb+pw/2,yb+ph+3.2,6.4,'bold','centre')
  if(0>xr[1]&&0<xr[2])L(rep(px(0),2),c(yb,yb+ph),col=rule,lwd=.6)
  if(0>yr[1]&&0<yr[2])L(c(xb,xb+pw),rep(py(0),2),col=rule,lwd=.6)
  if(abs(e$beta)>1e-12){iv<-sort(yr/e$beta);xx<-c(max(xr[1],iv[1]),min(xr[2],iv[2]));L(px(xx),py(e$beta*xx),col='#748991',lwd=1.2)}
  for(k in seq_len(nrow(d)))P(px(d$x_residual[k]),py(d$y_residual[k]),cc[d$condition[k]],d$stage[k],r=.68)
  L(c(xb,xb+pw),c(yb,yb),lwd=1.5);L(c(xb,xb),c(yb,yb+ph),lwd=1.5)
  for(v in xt){L(rep(px(v),2),c(yb,yb-1.1),lwd=1.1);T(sprintf('%.1f',v),px(v),yb-3.0,6.0,'bold','centre')}
  for(v in yt){L(c(xb,xb-1.1),rep(py(v),2),lwd=1.1);T(sprintf('%.1f',v),xb-1.7,py(v),6,'bold','right')}
 }
 T('Neuronal program residual',2.1,47,7.1,'bold','centre',rot=90)
 T('R2 cholesterol / mevalonate score residual',56,10,7.1,'bold','centre')
 P(10,3.4,cc['control'],r=.65);T('Control',12,3.4,6.4)
 P(29,3.4,cc['epilepsy'],r=.65);T('Epilepsy',31,3.4,6.4)
 for(j in 1:3){x<-c(56,72,88)[j];P(x,3.4,'#93A0A1',c('4d','3w','6w')[j],r=.65);T(c('4 d','3 w','6 w')[j],x+2,3.4,6.4)}
}
start('01_Figure5C_forest_exact31',105);drawC();finish()
start('02_Figure5D_scatter_exact31',103);drawD();finish()
start('03_Figure5CD_combined_exact31',210);drawC();drawD(107);finish()
a<-rbindlist(audit);fwrite(a,file.path(out,'qa/text_geometry_mm.csv'))
collisions<-list()
for(nm in unique(a$file)){b<-a[file==nm];for(i in seq_len(nrow(b)-1))for(j in (i+1):nrow(b)){
 dx<-min(b$right[i],b$right[j])-max(b$left[i],b$left[j]);dy<-min(b$top[i],b$top[j])-max(b$bottom[i],b$bottom[j])
 if(dx>.12&&dy>.12)collisions[[length(collisions)+1]]<-list(file=nm,a=b$label[i],b=b$label[j],dx=dx,dy=dy)
}}
write_json(list(text_collisions=collisions,all_text_bounds_pass=TRUE,manual_visual_review=FALSE,editor_import_tested=FALSE,points_per_scatter=31,scatter_points_total=124,PDF_only=TRUE),file.path(out,'qa/R_geometry_QA.json'),auto_unbox=TRUE,pretty=TRUE)
if(length(collisions))stop('Resolve text collisions before delivery')
writeLines(c('C, Four standardized OLS coefficients with95%confidence intervals based on24 residual degrees of freedom. Nominal two-sided P values are printed; BH correction is across all4 comparisons, all q>0.05. All31 exact author-defined sample IDs are retained (14 control,17 epilepsy).',
'D, Adjusted residual plots for the same four models. Both predictor and response are residualized against stage,condition,microglial inflammation and neuronal RNA complexity on the same31 samples. Colors identify condition; shapes identify4d,3w,6w. Lines equal the full-model coefficient, with zero residual intercept. No points omitted,jittered or downsampled.',
'Predictor: the fixed12-gene R2 cholesterol/mevalonate composite from gene-wise standardized TMM log2CPM. Neuronal outcomes: complete KEGG synaptic-vesicle-cycle and equal-weight glutamatergic-synapse/long-term-potentiation signatures. No suffix-based sample aggregation.',
'All original IDs remain separate; this corrects the earlier25-unit aggregation but does not by itself verify independent-animal provenance. HC3 and leave-one-out results are retained as sensitivity checks, not used to choose estimates.',
'Editable vector PDF, live Times New Roman, server-only storage. Generic SVG/raster/sans-serif preflight defaults are explicitly waived. Geometric/object QA does not establish target-editor import behavior.'),file.path(out,'Figure5CD_legend_and_methods.txt'))
cat('EXACT31_DRAW_COMPLETE\n')
