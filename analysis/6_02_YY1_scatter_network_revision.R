options(stringsAsFactors=FALSE)
root <- Sys.getenv("STUDY_PROJECT")
.libPaths(c(file.path(root,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(grid);library(systemfonts)})
src <- file.path(root,'132_YY1_neuron_and_R2_evidence_20261018')
out <- file.path(root,'133_YY1_c_d_visual_revision_20261018')
for(s in c('figures','tables','scripts','qa','logs'))dir.create(file.path(out,s),recursive=TRUE,showWarnings=FALSE)
o <- readRDS(file.path(src,'objects/evidence_plot_data.rds'))
d <- copy(o$R2_residuals);a <- o$R2_originalASS[endpoint=='Doro_full_SREBF2']
nw <- fread(file.path(src,'tables/08_YY1_R2_network_and_observational_evidence.csv'))
stopifnot(nrow(d)==31,uniqueN(d$unit_id)==31,sum(d$condition=='control')==14,sum(d$condition=='epilepsy')==17,
          all(is.finite(d$YY1_residual)),all(is.finite(d$SREBF2_residual)),any(system_fonts()$family=='Times New Roman'))
pal <- c(control='#7496AB',epilepsy='#CD9E83');ink <- '#334B55';pos <- '#749D94';neg <- '#AA94B5'
aud <- list();marks <- list();edges <- list();file <- '';number <- 0L
tx <- function(s,x,y,size=10,face='plain',just='centre',col=ink,rot=0) {
 number <<- number+1L
 g <- textGrob(s,x,y,just=just,rot=rot,gp=gpar(fontfamily='Times New Roman',fontsize=size,fontface=face,col=col),name=paste0('text_',number))
 w <- convertWidth(grobWidth(g),'npc',TRUE);h <- convertHeight(grobHeight(g),'npc',TRUE)
 sh <- if(just=='left')0 else if(just=='right')1 else .5
 aud[[length(aud)+1L]] <<- data.table(file,text=s,left=x-sh*w,right=x+(1-sh)*w,y,height=h,rotation=rot,size)
 grid.rect(x+if(rot==0)(.5-sh)*w else 0,y,width=w+.0005,height=h+.0005,gp=gpar(fill='white',col=NA))
 grid.draw(g)
}
ln <- function(x,y,col=ink,lwd=1,lty=1)grid.lines(x,y,gp=gpar(col=col,lwd=lwd,lty=lty,lineend='round'))
dot <- function(x,y,cnd,r=1.6)grid.circle(x,y,r=unit(r,'mm'),gp=gpar(fill=pal[as.character(cnd)],col='#FFFFFF',lwd=.65))
openpdf <- function(name,w,h) {
 file <<- name;cairo_pdf(file.path(out,'figures',name),width=w/25.4,height=h/25.4,family='Times New Roman');grid.newpage()
}
scatter <- function(left,right,bottom,top,titley) {
 mid <- mean(c(left,right))
 tx('c',left-.055,titley,14,'bold','left');tx('Within-R2 conditional association',mid,titley,12.5,'bold')
 tx('Same 31 animal/sample units',mid,titley-.038,10)
 tx(sprintf('Standardized beta = %.3f | OLS p = %.3f',a$beta,a$p),mid,titley-.076,10.5,'bold')
 tx(sprintf('Original FDR = %.3f | HC3 p = %.3f',a$q_BH,a$p_HC3),mid,titley-.109,10)
 xr <- range(d$YY1_residual)+c(-.22,.22);yr <- range(d$SREBF2_residual)+c(-.22,.22)
 xm <- function(x)left+(x-xr[1])/diff(xr)*(right-left)
 ym <- function(y)bottom+(y-yr[1])/diff(yr)*(top-bottom)
 if(0>xr[1]&0<xr[2])ln(rep(xm(0),2),c(bottom,top),col='#E5E9E9',lwd=.8)
 if(0>yr[1]&0<yr[2])ln(c(left,right),rep(ym(0),2),col='#E5E9E9',lwd=.8)
 f <- lm(SREBF2_residual~YY1_residual,d);stopifnot(abs(coef(f)[2]-a$beta)<1e-10)
 xx <- seq(xr[1],xr[2],length.out=200);yy <- predict(f,data.frame(YY1_residual=xx));ii <- yy>=yr[1]&yy<=yr[2]
 ln(xm(xx[ii]),ym(yy[ii]),col='#879BA4',lwd=1.6)
 for(i in seq_len(nrow(d)))dot(xm(d$YY1_residual[i]),ym(d$SREBF2_residual[i]),d$condition[i],r=1.45)
 marks[[length(marks)+1L]] <<- data.table(file,unit_id=d$unit_id,condition=d$condition,x=xm(d$YY1_residual),y=ym(d$SREBF2_residual),fill=pal[as.character(d$condition)])
 ln(c(left,left,right),c(top,bottom,bottom),lwd=2.2)
 for(t in pretty(xr,4))if(t>xr[1]&t<xr[2]){ln(rep(xm(t),2),c(bottom,bottom-.006),lwd=1.6);tx(format(t,trim=TRUE),xm(t),bottom-.024,10,'bold')}
 for(t in pretty(yr,4))if(t>yr[1]&t<yr[2]){ln(c(left-.006,left),rep(ym(t),2),lwd=1.6);tx(format(t,trim=TRUE),left-.014,ym(t),10,'bold','right')}
 tx('R2 YY1 footprint residual',mid,bottom-.063,10.5,'bold')
 tx('R2 SREBF2 footprint residual',left-.078,mean(c(top,bottom)),10.5,'bold',rot=90)
 tx('Adjusted for stage, disease and R2 RNA complexity',mid,bottom-.100,9.1)
 dot(mid-.13,bottom-.145,'control',1.3);tx('Control (n = 14)',mid-.106,bottom-.145,9.4,just='left')
 dot(mid+.073,bottom-.145,'epilepsy',1.3);tx('Epilepsy (n = 17)',mid+.097,bottom-.145,9.4,just='left')
}
network <- function(left,right,bottom,top,titley,compact=FALSE) {

 W <- right-left;H <- top-bottom;X <- function(z)left+z*W;Y <- function(z)bottom+z*H
 tx('d',left-.025,titley,14,'bold','left');tx('R2 inferred regulatory network',mean(c(left,right)),titley,if(compact)12 else 15,'bold')
 tx('Common CellOracle ridge model',mean(c(left,right)),titley-.038,if(compact)10 else 11)
 tx('31 units | 155 technical partitions',mean(c(left,right)),titley-.073,if(compact)9.5 else 10.5)
 nodes <- data.table(gene=c('YY1','SREBF2','SREBF1'),x=X(c(.16,.79,.79)),y=Y(c(.50,.79,.21)),
                     fill=c('#E9EEF0','#E7F0EA','#F0EAF3'))
 node_w <- if(compact).29*W else .24*W;node_h <- .145*H
 for(k in 1:2) {
  target <- c('SREBF2','SREBF1')[k];r <- nw[nw$target==c('SREBF2','SREBF1')[k]]
  stopifnot(nrow(r)==1)
  sx <- X(.16)+node_w/2;sy <- Y(.50);ex <- X(.79)-node_w/2;ey <- Y(c(.79,.21)[k]);co <- c(pos,neg)[k]
  grid.lines(c(sx,ex),c(sy,ey),arrow=if(k==1)arrow(angle=24,length=unit(2.2,'mm'),type='closed')else NULL,
    gp=gpar(col=co,lwd=2.2,lty=2,fill=co))
  if(k==2){dx<-ex-sx;dy<-ey-sy;nn<-sqrt(dx*dx+dy*dy);ln(ex+c(-1,1)*(-dy/nn)*.013,ey+c(-1,1)*(dx/nn)*.013,col=co,lwd=2.2)}
  labelx <- X(.50);labely <- Y(c(.88,.10)[k])
  tx(sprintf('Adjusted: %+.3f',r$existing_adjusted_coef),labelx,labely,if(compact)10.2 else 12,'bold',col=co)
  tx(sprintf('Raw: %+.3f',r$existing_raw_coef),labelx,labely-.033,if(compact)9.5 else 11,col=co)
  edges[[length(edges)+1L]] <<- data.table(file,source='YY1',target,raw=r$existing_raw_coef,adjusted=r$existing_adjusted_coef,edge_sign=if(k==1)'positive'else'negative')
 }
 for(i in 1:3){grid.roundrect(nodes$x[i],nodes$y[i],node_w,node_h,r=unit(2,'mm'),gp=gpar(fill=nodes$fill[i],col='#A9BABF',lwd=1.1));tx(nodes$gene[i],nodes$x[i],nodes$y[i],if(compact)12 else 16,'bold.italic')}
 tx('Dashed edges: model-inferred, not experimentally confirmed',mean(c(left,right)),bottom-.055,if(compact)8.9 else 10)
 tx('Edge labels are regression weights, not p values or fold changes',mean(c(left,right)),bottom-.088,if(compact)8.8 else 10)
}

openpdf('01_R2_YY1_c_scatter_d_network_revised.pdf',210,160)
tx('R2 YY1 | animal-level association and inferred network',.045,.965,15,'bold',just='left')
scatter(.13,.48,.270,.704,.881)
network(.58,.96,.300,.704,.881,compact=TRUE)
tx('HC3 changes the standard error, not the fitted slope. It is not a multiple-testing correction.',.045,.076,9.5,just='left')
tx('No samples removed; original p and FDR unchanged. Positive/negative edges do not establish causality.',.045,.043,9.2,just='left')
dev.off()

openpdf('02_R2_YY1_d_inferred_network_standalone.pdf',180,150)
network(.10,.94,.26,.74,.92,compact=FALSE)
tx('Green arrow: positive model coefficient. Purple blunt edge: negative model coefficient.',.06,.105,10,just='left')
tx('Raw and covariate-adjusted networks use the same R2 cohort; they are not independent replications.',.06,.065,9.5,just='left')
dev.off()

fwrite(d,file.path(out,'tables/01_all31_animal_scatter_source.csv'))
fwrite(a,file.path(out,'tables/02_association_statistics_unchanged.csv'))
fwrite(nw,file.path(out,'tables/03_network_edge_source.csv'))
fwrite(rbindlist(aud),file.path(out,'qa/text_geometry.csv'))
fwrite(rbindlist(marks),file.path(out,'qa/all31_visible_vector_circle_positions.csv'))
fwrite(rbindlist(edges),file.path(out,'qa/network_drawn_edge_values.csv'))
ta <- rbindlist(aud)
stopifnot(all(ta[rotation==0]$left>=0),all(ta[rotation==0]$right<=1),all(ta$size>=8.8),nrow(rbindlist(marks))==31)
writeLines(c('图形修订说明：原始31个动物残差完整；截图仅见拟合线，具体外部显示/编辑环节的原因尚未确定。',
 'c图重绘31个显式矢量圆点：蓝灰为14个对照、浅陶土为17个癫痫；未删动物或更改统计。',
 'd图为模型推断网络，不是已证实机制图。正/负边均保留，标注原始与校正模型系数；未给模型边添加不存在的p值。',
 'HC3：heteroskedasticity-consistent covariance estimator, type 3。用残差平方/(1-h_ii)^2修正回归参数协方差。',
 'HC3不改变OLS系数、拟合线或原始数据，仅改变标准误、置信区间和p值；不是删异常值或多重比较校正。',
 '本例OLS p=0.037994；HC3 p=0.013037；原始OLS完整范围FDR=0.200688；原始HC3完整范围FDR=0.306369。不能选HC3 p代替FDR声称整体筛选显著。',
 '使用R/grid、Times New Roman和可编辑矢量PDF。无PNG预览或本地下载。',
 'QA仅含数值、文本边界与PDF绘图对象结构；未宣称人工视觉验图或目标编辑器导入测试。'),file.path(out,'HC3解释与图形修订说明.txt'),useBytes=TRUE)
file.copy(file.path(root,'6_02_YY1_scatter_network_revision.R'),file.path(out,'scripts/6_02_YY1_scatter_network_revision.R'),overwrite=TRUE)
message('YY1_C_D_REVISION_COMPLETE')
