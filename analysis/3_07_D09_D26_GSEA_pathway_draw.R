options(stringsAsFactors=FALSE,warn=1)
project<-Sys.getenv("STUDY_PROJECT")
base<-file.path(project,'22_astro_nonharmony_methods_20260927')
out<-file.path(project,'107_D09_D26_GSEA_pathway_boxes_20261014')
.libPaths(c(file.path(project,'env/R/aarch64-unknown-linux-gnu-library/4.4'),file.path(base,'25_lipid7_modules_v1_20260928/software/R_libs'),file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),file.path(dirname(project),'envs/R-4.4-library'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(grid)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
pdata<-readRDS(file.path(out,'objects/verified_plot_inputs.rds'))
fillpal<-c(control='#C9E8DC',epilepsy='#F9E5BE');dotpal<-c(control='#98CAB5',epilepsy='#E6C78C')
sage<-'#729B8B';textcol<-'#304C43'
fmt<-function(x)if(x<.001)formatC(x,format='e',digits=2)else formatC(x,format='f',digits=4)
split_text<-function(g){
 if(inherits(g,'text')&&length(g$label)>1L){
  kids<-lapply(seq_along(g$label),function(i){k<-g;k$label<-g$label[i];for(n in c('x','y','hjust','vjust','rot'))if(length(k[[n]])>1L)k[[n]]<-k[[n]][i];if(!is.null(k$gp))for(n in names(k$gp))if(length(k$gp[[n]])>1L)k$gp[[n]]<-k$gp[[n]][i];k$name<-paste0(g$name,'_',i);k$vp<-NULL;k})
  return(gTree(children=do.call(gList,kids),vp=g$vp,name=paste0(g$name,'_individual')))
 }
 if(inherits(g,'gtable'))g$grobs<-lapply(g$grobs,split_text)
 if(inherits(g,'gTree')&&length(g$children))g$children<-do.call(gList,lapply(g$children,split_text))
 g
}
export_plot<-function(p,file,w=8.27,h=7.2){
 cairo_pdf(file.path(out,'qa/font_metric_device.pdf'),width=w,height=h,family='Times New Roman')
 gt<-split_text(patchworkGrob(p));dev.off()
 cairo_pdf(file.path(out,'figures',file),width=w,height=h,family='Times New Roman');grid.newpage();grid.draw(gt);dev.off()
}
theme_set(theme_classic(base_family='Times New Roman',base_size=11)+theme(axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),axis.title=element_text(face='bold'),axis.text=element_text(face='bold',colour='black')))
modnames<-c('D09 | Cholesterol / sterol synthesis','D26 | Mevalonate precursor synthesis')
N<-length(pdata$ranks)
for(i in 1:2){
 mod<-pdata$modules[i];d<-pdata$curves[module==mod];h<-pdata$hits[module==mod];s<-pdata$GSEA[module==mod]
 xs<-scale_x_continuous(limits=c(1,N),breaks=c(1,3000,6000,9000,N),expand=expansion(mult=0))
 a<-ggplot(d,aes(rank_position,running_ES))+
  annotate('rect',xmin=s$peak_rank,xmax=N,ymin=-Inf,ymax=Inf,fill=fillpal['epilepsy'],alpha=.3)+
  geom_hline(yintercept=0,colour='#AAB4AF',linewidth=.4)+geom_line(colour=sage,linewidth=1)+
  geom_vline(xintercept=s$peak_rank,linetype=2,colour='#A2AEA7',linewidth=.45)+
  geom_point(data=data.table(rank_position=s$peak_rank,running_ES=s$ES),colour=sage,size=2)+xs+
  labs(y='Running enrichment score',x=NULL)+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),plot.margin=margin(4,8,4,8))
 b<-ggplot(h,aes(x=rank_position,xend=rank_position,y=0,yend=1,colour=leading_edge))+
  geom_segment(linewidth=.6)+scale_colour_manual(values=c('FALSE'='#729B8B','TRUE'='#C6A764'),guide='none')+xs+
  scale_y_continuous(limits=c(0,1),expand=expansion(mult=0))+
  labs(x=NULL,y='Gene-set hits')+theme(axis.line.y=element_blank(),axis.text=element_blank(),axis.ticks=element_blank(),plot.margin=margin(3,8,3,8))
 c<-ggplot(d,aes(rank_position,rank_metric))+
  geom_ribbon(aes(ymin=0,ymax=pmax(rank_metric,0)),fill=fillpal['control'])+
  geom_ribbon(aes(ymin=pmin(rank_metric,0),ymax=0),fill=fillpal['epilepsy'])+
  geom_hline(yintercept=0,colour='#AAB4AF',linewidth=.4)+xs+
  labs(y='Moderated t',x='Genes ranked by the stage-adjusted epilepsy - control contrast')+
  theme(plot.margin=margin(4,8,4,8),axis.title.x=element_text(size=10))
 p<-wrap_plots(a,b,c,ncol=1,heights=c(3.3,.5,1.4))+plot_annotation(title=modnames[i],
  subtitle=paste0('NES = ',sprintf('%.2f',s$NES),' | gene-set permutation p = ',fmt(s$nominal_p),
   ' | BH18 q = ',fmt(s$FDR_BH_18_tested),'\n',s$n_genes,' genes | 40 animals: 19 control / 21 epilepsy | ranks: ',N,' genes'),
  caption=paste0('Left: higher in epilepsy; right: higher in control. Shading / ochre ticks: negative leading edge.\nTMM + voom + limma; condition adjusted for stage. Original 20,000 gene-set permutations; BH over 18 modules.\nAnimal-label sensitivity check (different rank statistic): p = ',fmt(s$mouse_label_perm_p_unweighted),
   '; BH18 q = ',fmt(s$mouse_label_perm_BH_FDR_18_unweighted),'.\nSame-cohort exploratory method check; gene-set permutations do not preserve intergene correlation.'),
  theme=theme(plot.title=element_text(family='Times New Roman',face='bold',size=15),plot.subtitle=element_text(family='Times New Roman',size=10),plot.caption=element_text(family='Times New Roman',size=8.5,hjust=0)))
 export_plot(p,sprintf('%02d_%s_pooled_case_control_GSEA.pdf',i,substr(mod,1,3)))
}

W<-8.27*72;H<-11.2*72;cx<-W/2;cardw<-196;cardh<-100
card_positions<-points<-edges<-list()
gtxt<-function(label,x,y,size=10,face='plain',colour=textcol,just='left',rot=0,name=NULL){
 grid.text(label,x=unit(x,'pt'),y=unit(H-y,'pt'),just=just,rot=rot,
  gp=gpar(fontfamily='Times New Roman',fontsize=size,fontface=face,col=colour),name=name)
}
gline<-function(x,y,col=sage,lwd=1.1,lty=1,arrow=FALSE,both=FALSE){
 grid.lines(x=unit(x,'pt'),y=unit(H-y,'pt'),gp=gpar(col=col,lwd=lwd,lty=lty),
  arrow=if(arrow)grid::arrow(length=unit(3,'pt'),type='open',ends=if(both)'both'else 'last')else NULL)
}
node<-function(label,y,x=cx,w=150,h=30){
 grid.roundrect(x=unit(x,'pt'),y=unit(H-y,'pt'),width=unit(w,'pt'),height=unit(h,'pt'),r=unit(8,'pt'),
  gp=gpar(fill='#F1F6F3',col='#A8C1B6',lwd=.8))
 gtxt(label,x,y,size=11,face='bold',just='centre')
}
connector<-function(side,y,target=cx){
 if(side=='left')gline(c(18+cardw+3,target-4),c(y,y),lwd=.8,lty=2)
 else gline(c(W-18-cardw-3,target+4),c(y,y),lwd=.8,lty=2)
}
card<-function(gene,side,cy,module){
 x<-if(side=='left')18 else W-18-cardw;y<-cy-cardh/2
 target_gene<-gene
 ex<-pdata$expression[gene==target_gene];s<-pdata$gene_statistics[gene==target_gene]
 stopifnot(nrow(ex)==40,nrow(s)==1,sum(ex$condition=='control')==19,sum(ex$condition=='epilepsy')==21)
 connector(side,cy,if(module=='D09'&&gene%in%c('DHCR7','DHCR24'))if(gene=='DHCR7')cx-50 else cx+50 else cx)
 grid.roundrect(x=unit(x,'pt'),y=unit(H-y,'pt'),width=unit(cardw,'pt'),height=unit(cardh,'pt'),just=c('left','top'),r=unit(6,'pt'),gp=gpar(fill='white',col='#CCD8D1',lwd=.9))
 gtxt(gene,x+cardw/2,y+11,size=13,face='bold.italic',just='centre')
 gtxt(paste0('p=',fmt(s$P.Value),' | q=',fmt(s$adj.P.Val)),x+cardw/2,y+27,size=8.5,colour='#566760',just='centre')
 q<-range(ex$TMM_log2CPM);r<-diff(q);lim<-q+c(-.13,.13)*r
 ticks<-pretty(lim,n=2);ticks<-ticks[ticks>=lim[1]&ticks<=lim[2]]
 pl<-x+34;pr<-x+cardw-12;pt<-y+38;pb<-y+79
 yp<-function(z)pb-(z-lim[1])/diff(lim)*(pb-pt)
 gline(c(pl,pl),c(pt,pb),col='#30483D',lwd=1.2);gline(c(pl,pr),c(pb,pb),col='#30483D',lwd=1.2)
 for(j in seq_along(ticks)){
  yy<-yp(ticks[j]);gline(c(pl-3,pl),c(yy,yy),col='#30483D',lwd=1)
  gtxt(formatC(ticks[j],format='f',digits=1),pl-5,yy,size=7.5,face='bold',just='right',name=paste0(gene,'_y_tick_',j))
 }
 for(k in 1:2){
  cond<-c('control','epilepsy')[k];z<-ex[condition==cond];vals<-z$TMM_log2CPM
  at<-pl+c(.26,.76)[k]*(pr-pl);b<-quantile(vals,c(.25,.5,.75),names=FALSE)
  iqr<-b[3]-b[1];whisk<-range(vals[vals>=b[1]-1.5*iqr&vals<=b[3]+1.5*iqr])
  gline(c(at,at),yp(whisk),col='#71877B',lwd=.7)
  for(wv in whisk)gline(c(at-6,at+6),rep(yp(wv),2),col='#71877B',lwd=.7)
  grid.rect(x=unit(at,'pt'),y=unit(H-(yp(b[3])+yp(b[1]))/2,'pt'),width=unit(20,'pt'),height=unit(max(.25,abs(yp(b[3])-yp(b[1]))),'pt'),gp=gpar(fill=fillpal[cond],col='#71877B',lwd=.8))
  gline(c(at-10,at+10),rep(yp(b[2]),2),col='#557064',lwd=1.3)
  set.seed(107+match(gene,pdata$expression$gene)+k)
  xp<-at+runif(length(vals),-7,7)
  grid.points(x=unit(xp,'pt'),y=unit(H-yp(vals),'pt'),pch=16,size=unit(.8,'mm'),gp=gpar(col=dotpal[cond],fill=dotpal[cond]))
  gtxt(c('Control','Epilepsy')[k],at,y+92,size=8.2,face='bold',just='centre',name=paste0(gene,'_',cond,'_tick'))
  points[[length(points)+1]]<<-data.table(module=module,gene=gene,unit_id=z$unit_id,condition=cond,expression=vals,x_pt=xp,y_pt=yp(vals))
 }
 card_positions[[length(card_positions)+1]]<<-data.table(module=module,gene=gene,x_pt=x,y_pt=y,width_pt=cardw,height_pt=cardh)
}
header<-function(label){
 gtxt(label,cx,22,size=15,face='bold',just='centre')
 gtxt('Key enzyme RNA expression | Animal pseudobulk TMM log2CPM',cx,44,size=10.5,just='centre',colour='#61796D')
 gtxt('Control n = 19; Epilepsy n = 21 | Stage-adjusted p / genome-wide BH q',cx,60,size=9.5,just='centre',colour='#61796D')
}
footer<-function(){
 gtxt('Boxes: median / IQR; whiskers: 1.5 IQR. Every original animal point is retained.',18,758,size=8.2,colour='#61796D')
 gtxt('p / q: stage-adjusted limma-voom; q across all 11,806 tested genes. Scores use all eligible astrocytes except R9.',18,774,size=8.1,colour='#61796D')
 gtxt('KEGG-derived simplified reaction schematic. RNA does not measure enzyme activity, metabolite abundance or flux.',18,790,size=8.1,colour='#61796D')
}

cairo_pdf(file.path(out,'figures/03_D09_KEGG_pathway_key_gene_boxes.pdf'),width=8.27,height=11.2,family='Times New Roman')
grid.newpage();header('D09 | Cholesterol / sterol biosynthesis (mmu00100)')
for(j in 1:3)gline(c(cx,cx),c(c(85,175,265)[j]+18,c(175,265,355)[j]-18),arrow=TRUE)
gline(c(cx,cx),c(373,477),arrow=TRUE)
for(j in 1:5)node(c('Farnesyl diphosphate\n(FPP; from D26)','Squalene','(S)-2,3-Epoxysqualene','Lanosterol','Sterol intermediates')[j],c(85,175,265,355,495)[j],h=if(j==1)34 else 30)
gtxt('Multi-step\nsterol processing',cx+12,425,size=8.5,colour='#698A7A',just='left')
card('FDFT1','left',130,'D09');card('SQLE','right',220,'D09');card('LSS','left',310,'D09')
card('CYP51','left',425,'D09');card('MSMO1','right',425,'D09')
gline(c(cx,cx,cx-50,cx-50),c(513,528,528,540),arrow=TRUE)
gline(c(cx,cx,cx+50,cx+50),c(513,528,528,540),arrow=TRUE)
gtxt('KR route',cx-92,520,size=8,just='centre');gtxt('Bloch route',cx+95,520,size=8,just='centre')
node('7-Dehydro-\ncholesterol',555,x=cx-50,w=92,h=32);node('Desmosterol',555,x=cx+50,w=92,h=32)
gline(c(cx-50,cx-50,cx),c(573,700,700))
gline(c(cx+50,cx+50,cx),c(573,700,700));gline(c(cx,cx),c(700,714),arrow=TRUE)
card('DHCR7','left',625,'D09');card('DHCR24','right',625,'D09');node('Cholesterol',730,w=145,h=28)
gtxt('Additional collapsed enzymes:',18,706,size=8,colour='#61796D')
gtxt('TM7SF2 / LBR / NSDHL / HSD17B7 / EBP / SC5D',18,719,size=8,face='italic',colour='#61796D')
footer();dev.off()

cairo_pdf(file.path(out,'figures/04_D26_KEGG_pathway_key_gene_boxes.pdf'),width=8.27,height=11.2,family='Times New Roman')
grid.newpage();header('D26 | Mevalonate precursor biosynthesis (mmu00900)')
labels<-c('Acetyl-CoA','Acetoacetyl-CoA','HMG-CoA','Mevalonate','Mevalonate 5-\nphosphate','Mevalonate 5-\ndiphosphate','Isopentenyl diphosphate\n(IPP)','Dimethylallyl diphosphate\n(DMAPP)','Farnesyl diphosphate\n(FPP; links to D09)')
ys<-seq(80,720,by=80)
for(j in 1:8)gline(c(cx,cx),c(ys[j]+18,ys[j+1]-18),arrow=TRUE,both=j==7)
for(j in seq_along(labels))node(labels[j],ys[j],h=if(j>=5)34 else 28)
for(j in 1:8)card(pdata$boxed$D26[j],if(j%%2==1)'left'else 'right',(ys[j]+ys[j+1])/2,'D26')
gtxt('+ Acetyl-CoA',cx+7,207,size=8,just='left',colour='#61796D')
gtxt('+ IPP; via GPP',cx+7,690,size=8,just='left',colour='#61796D')
footer();dev.off()

fwrite(rbindlist(card_positions),file.path(out,'qa/02_gene_card_coordinates.csv'))
fwrite(rbindlist(points),file.path(out,'tables/11_all_boxed_gene_point_coordinates.csv'))
stopifnot(nrow(rbindlist(points))==600,nrow(rbindlist(card_positions))==15)
reaction<-data.table(module=c(rep('D26',8),rep('D09',6)),
 gene=c('ACAT2','HMGCS1','HMGCR','MVK','PMVK','MVD','IDI1','FDPS','FDFT1','SQLE','LSS','CYP51 / MSMO1','DHCR7','DHCR24'),
 step=c('2 acetyl-CoA -> acetoacetyl-CoA','Acetoacetyl-CoA + acetyl-CoA -> HMG-CoA','HMG-CoA -> mevalonate','Mevalonate -> mevalonate5P','Mevalonate5P -> mevalonate5PP','Mevalonate5PP -> IPP','IPP <-> DMAPP','DMAPP + IPP -> GPP; GPP + IPP -> FPP',
 '2 FPP -> squalene (via presqualene diphosphate)','Squalene -> (S)-2,3-epoxysqualene','Epoxysqualene -> lanosterol','Lanosterol -> sterol intermediates (multiple steps collapsed)','7-dehydrocholesterol -> cholesterol','Desmosterol -> cholesterol'),
 source=c(rep('https://www.kegg.jp/module/M00095',7),'https://www.kegg.jp/module/M00367',rep('https://www.kegg.jp/module/M00101',4),'https://www.kegg.jp/entry/R01451','https://www.kegg.jp/entry/R01457'))
fwrite(reaction,file.path(out,'tables/12_schematic_reaction_sources.csv'))
writeLines(c('# D09/D26 GSEA与路径箱线图',
 '四张主图：两张独立GSEA；两张原创KEGG-derived路径图，各包含关键酶的动物水平RNA箱线图。不是KEGG完整地图截图。',
 '同一40个作者动物（19control/21epilepsy）；All_astro_except_R9，counts按动物汇总。GSEA与箱图均整体case-control，不按时期拆图。',
 'GSEA原排序：TMM + voom + limma，~timepoint+condition；11,806保留基因；排序与原记录在1e-8内一致。D09/D26分别13/8基因。',
 '经典加权pre-ranked GSEA exponent1：20,000基因集标签置换；沿用原18模块BH。该置换不保留基因相关性。',
 '999动物标签分层置换为不同普通t排序构建的敏感性结果，只作为单独标注，不把其p与主GSEA的NES混用。两者都来自同一批数据，不是独立验证。',
 'GSEA两套p/q全部保留。曲线负NES表示集合集中在癫痫组下调端，不代表代谢通量下降已被直接测定。',
 '基因盒图展示未经协变量残差化的每只动物TMM log2CPM。标注p/q来自stage-adjusted limma-voom，q为全11,806基因BH，未缩小到15个展示基因。',
 'D09盒图7基因：FDFT1/SQLE/LSS/CYP51/MSMO1/DHCR7/DHCR24；D26盒图8基因：ACAT2/HMGCS1/HMGCR/MVK/PMVK/MVD/IDI1/FDPS。按生化步骤选择，不按显著性选择。',
 'PMVK q>=0.05仍展示。所有21个模块成员的动物表达和基因p/q均导出。箱体IQR，中位线，须线1.5IQR，所有独立动物散点保留，不删除离群值。',
 '路径图中箭头只说明参考生化反应。中间代谢物是未测量的命名节点，不编码任何代谢物含量或变化方向。D09内部多步骤和两条末端路线作简化，不能据此判断哪条路线实际通量更强。',
 'DHCR24箱图置于Bloch末端是代表性定位，不表示DHCR24仅能作用于desmosterol；KEGG也注释其作用于其他甾醇中间体。',
 'D26 cytosolic HMGCS1不是HMGCS2；ACAT2是acetyl-CoA acetyltransferase，不是SOAT2胆固醇酯化酶。',
 '实际RNA feature ID CYP51等保持对象记录，英文基因符号斜体，字体Times New Roman。可编辑文字、矢量反应箭头及箱图。',
 '用户PDF/TNR与服务器保存要求覆盖generic Nature SVG/TIFF/Arial默认。无分析结果下载到本地。服务器PDF结构QA不宣称目视验证或编辑器导入测试。',
 '静态validator的runif提示仅来自横向散点抖动；纵轴expression完全取自原始动物TMM log2CPM，600项逐一核对，无模拟测量。',
 'KEGG来源和每个反应的对应基因/页面见表12；参考图仅借鉴白底、浅绿色反应线、嵌入箱图结构，不复用其中数据或疾病结论。'),file.path(out,'README_ZH.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'logs/draw_sessionInfo.txt'))
writeLines('Four PDFs rendered; structural QA pending.',file.path(out,'RENDER_COMPLETE.txt'))
