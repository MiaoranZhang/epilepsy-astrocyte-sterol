options(stringsAsFactors=FALSE,warn=1)
set.seed(105)
sunny<-'--sunny'%in%commandArgs(trailingOnly=TRUE)
project<-Sys.getenv("STUDY_PROJECT")
base<-file.path(project,'22_astro_nonharmony_methods_20260927')
out<-file.path(project,if(sunny)'106_D09_D26_stage_boxplots_sunny_20261014'else '105_D09_D26_stage_case_control_boxplots_20261014')
for(z in c('figures','tables','qa','logs'))dir.create(file.path(out,z),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(dirname(project),'envs/R-4.4-library'),file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(grid)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
scorefile<-file.path(project,'100_fullKEGG10_pooled_case_control_20261013/tables/03_independent_sample_scores_40.csv')
statfile<-file.path(base,'26_KEGG_directional_UCell_20260928/tables/animal_level_case_control_statistics_ALL.csv')
a<-fread(scorefile);allstats<-fread(statfile)
mods<-c('D09_Cholesterol_sterol_synthesis','D26_Mevalonate_precursor_synthesis')
titles<-c('D09 | Cholesterol / sterol synthesis','D26 | Mevalonate precursor synthesis')
stages<-c('4d','3w','6w');stagenames<-setNames(c('4 d','3 w','6 w'),stages)
stopifnot(nrow(a)==40,!anyDuplicated(a$unit_id),all(a$scope=='All_astro_except_R9'),all(mods%in%names(a)))
a[,condition:=factor(condition,levels=c('control','epilepsy'))]
a[,condition_label:=factor(ifelse(condition=='control','Control','Epilepsy'),levels=c('Control','Epilepsy'))]
a[,batch_verified:=factor(batch_verified)]
s<-copy(allstats[module%in%mods]);stopifnot(nrow(s)==6,all(is.finite(s$p)))
for(f in unique(allstats$family)){
 z<-allstats[family==f&is.finite(p)]
 stopifnot(max(abs(z$q_BH-p.adjust(z$p,'BH')))<1e-12)
 s[family==f,q_family_n:=nrow(z)]
}
long<-melt(a,id.vars=c('unit_id','dataset','sample_id','timepoint','condition_label','n_cells'),measure.vars=mods,variable.name='module',value.name='score')
stopifnot(nrow(long)==80,all(is.finite(long$score)))
for(mod in mods)for(st in stages){
 d<-as.data.frame(a[timepoint==st]);d$y<-d[[mod]]
 if(st=='4d'){
  tt<-t.test(d$y[d$condition=='epilepsy'],d$y[d$condition=='control']);pv<-tt$p.value
  eff<-mean(d$y[d$condition=='epilepsy'])-mean(d$y[d$condition=='control'])
 }else{
  fit<-lm(y~condition+factor(batch_verified),data=d);cf<-summary(fit)$coefficients
  pv<-cf['conditionepilepsy',4];eff<-cf['conditionepilepsy',1]
 }
 r<-s[module==mod&timepoint==st]
 stopifnot(nrow(r)==1,abs(r$p-pv)<1e-10,abs(r$effect-eff)<1e-10,
  r$n_control==sum(d$condition=='control'),r$n_case==sum(d$condition=='epilepsy'))
}
fwrite(long,file.path(out,'tables/01_animal_UCell_source_data.csv'))
fwrite(s,file.path(out,'tables/02_stage_specific_statistics_unchanged.csv'))
fwrite(a[,.(n=.N,n_nuclei=sum(n_cells)),by=.(timepoint,condition)],file.path(out,'tables/03_sample_sizes.csv'))
fwrite(data.table(file=c(scorefile,statfile),md5=unname(tools::md5sum(c(scorefile,statfile)))),file.path(out,'tables/04_source_checksums.csv'))
fillpal<-if(sunny)c(Control='#C9E8DC',Epilepsy='#F9E5BE')else c(Control='#92B0AA',Epilepsy='#C3AF92')
dotpal<-if(sunny)c(Control='#98CAB5',Epilepsy='#E6C78C')else c(Control='#527E79',Epilepsy='#927C5A')
theme_set(theme_classic(base_family='Times New Roman',base_size=11)+theme(
 axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),axis.title=element_text(face='bold'),
 axis.text=element_text(face='bold',colour='black'),plot.background=element_rect(fill='white',colour=NA)))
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
for(i in seq_along(mods)){
 mod<-mods[i];ranges<-range(long[module==mod]$score);delta<-diff(ranges)
 lim<-ranges+c(-.08,.12)*delta
 panels<-lapply(seq_along(stages),function(j){
  st<-stages[j];d<-copy(long[module==mod&timepoint==st]);r<-s[module==mod&timepoint==st]
  ggplot(d,aes(condition_label,score,fill=condition_label))+
   geom_boxplot(width=.53,linewidth=.65,colour=if(sunny)'#737D79'else '#3C4442',alpha=if(sunny)1 else .85,outlier.shape=NA)+
   geom_point(aes(colour=condition_label),position=position_jitter(width=.095,height=0,seed=105+j),size=2.1)+
   scale_fill_manual(values=fillpal,guide='none')+scale_colour_manual(values=dotpal,guide='none')+
   scale_y_continuous(limits=lim,n.breaks=4,expand=expansion(mult=0))+
   labs(title=stagenames[st],subtitle=paste0('p = ',fmt(r$p),' | q = ',fmt(r$q_BH),'\nControl n = ',r$n_control,'; Epilepsy n = ',r$n_case),
    x=NULL,y=if(j==1)'Animal mean UCell'else NULL)+
   theme(plot.title=element_text(face='bold',size=14,hjust=.5),plot.subtitle=element_text(size=9.3,lineheight=1.05),
    axis.text.x=element_text(size=10.8),axis.text.y=element_text(size=10),axis.title.y=element_text(size=11),
    plot.margin=margin(7,8,7,8))
 })
 qn<-unique(s[module==mod]$q_family_n);stopifnot(length(qn)==1)
 p<-wrap_plots(panels,ncol=3)+plot_annotation(title=titles[i],
  subtitle='Stage-specific case-control comparisons | One point per animal / author sample',
  caption=paste0('Boxes: median and IQR; whiskers: 1.5 IQR. All original animal points retained.\n4 d: two-sided Welch test. 3 / 6 w: disease contrast adjusted for author batch.\nq retains original BH across ',qn,' tests in this module family over all stages, not just the displayed tests.\nRaw animal scores shown; eligible astrocytes except R9. Different cohorts, not longitudinal tracking.'),
  theme=theme(plot.title=element_text(family='Times New Roman',face='bold',size=15),
   plot.subtitle=element_text(family='Times New Roman',size=10.3),plot.caption=element_text(family='Times New Roman',size=8.5,hjust=0)))
 name<-sprintf('%02d_%s_4d_3w_6w_case_control_boxplots_%s.pdf',i,substr(mod,1,3),if(sunny)'SunnyPastel'else 'Morandi')
 cairo_pdf(file.path(out,'qa/font_metric_device.pdf'),width=8.27,height=6.3,family='Times New Roman')
 gt<-split_text(patchworkGrob(p));dev.off()
 cairo_pdf(file.path(out,'figures',name),width=8.27,height=6.3,family='Times New Roman')
 grid.newpage();grid.draw(gt);dev.off()
}
writeLines(c('# D09/D26分时期箱线图',
 '两张独立PDF，每张按4d、3w、6w横向排列，每个时期Control与Epilepsy共同展示。',
 if(sunny)'配色：Control箱体#C9E8DC，点#98CAB5；Epilepsy箱体#F9E5BE，点#E6C78C。浅薄荷/奶油杏黄，中灰#737D79边框；仅配色改变。'else '配色：Control箱体#92B0AA，点#527E79；Epilepsy箱体#C3AF92，点#927C5A。低饱和度灰青/暖沙。',
 '箱体Q1-Q3，中位线，须线1.5IQR；所有原始独立动物点均保留，未删除离群值或细胞/动物。',
 '同一模块三个时期纵轴范围完全一致，不同模块可不同。横轴固定Control左、Epilepsy右。',
 '沿用40个作者动物/样本，All_astro_except_R9，至少20个合格星形胶质细胞。4d=4/5，3w=7/8，6w=8/8（control/epilepsy）。',
 '图上p/q为既有分时期分析，不是pooled结果。4d双侧Welch；3w/6w score~condition+factor(batch_verified)。',
 '每个时期的效应/p和样本量由同一动物得分复核，在1e-10内一致。原q家族亦用p.adjust复核。',
 'D09继承primary家族60项可检验stage×module比较的BH；D26继承secondary家族14项可检验比较的BH。未只在展示两条或各三时期内缩小家族。',
 '箱图展示原始分数，GSE统计为批次调整，不是直接对箱图中位数进行检验。',
 '4d与3w/6w来自不同研究，不能把横向分期展示解释为同一批动物的纵向轨迹。',
 'R/Cairo可编辑矢量PDF、Times New Roman字体和独立刻度。用户PDF/TNR要求优先于generic Nature SVG/TIFF/Arial默认。',
 '全部图/表/日志仅服务器；QA为结构/文字几何检查，不宣称编辑器导入测试或本地目视查看。'),file.path(out,'README_ZH.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'logs/sessionInfo.txt'))
if(sunny){
 prior<-file.path(project,'105_D09_D26_stage_case_control_boxplots_20261014/tables')
 for(z in c('01_animal_UCell_source_data.csv','02_stage_specific_statistics_unchanged.csv'))
  stopifnot(isTRUE(all.equal(as.data.frame(fread(file.path(out,'tables',z))),as.data.frame(fread(file.path(prior,z))),check.attributes=FALSE,tolerance=0)))
 writeLines('PASS: all animal scores and stage effects/p/q are identical to the preceding version. Only fill, dot, outline colours and fill opacity changed.',file.path(out,'qa/00_colour_only_reproduction.txt'))
}
print(s[,.(module,timepoint,n_control,n_case,p,q_BH,q_family_n)])
writeLines('Render complete; PDF QA pending.',file.path(out,'RENDER_COMPLETE.txt'))
