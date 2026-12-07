options(stringsAsFactors=FALSE,warn=1)
root<-Sys.getenv("STUDY_PROJECT")
src<-file.path(root,'118_R2_scTenifoldKnk_single_double_KO_20261016')
out<-file.path(src,'single_KO_focus_20261016')
for(d in c('figures','tables','qa','logs','scripts'))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(root,'env/R/aarch64-unknown-linux-gnu-library/4.4'),file.path(root,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(ggplot2);library(data.table);library(grid)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
kord<-c('SREBF1_KO','SREBF2_KO');klab<-c(SREBF1_KO='SREBF1',SREBF2_KO='SREBF2')
mods<-c('D26_Mevalonate_precursor_synthesis','D09_Cholesterol_sterol_synthesis')
mlab<-c('Mevalonate precursors | D26','Sterol biosynthesis | D09');names(mlab)<-mods
pal<-c(SREBF1='#B7A1C1',SREBF2='#80ADB3')
defs<-fread(file.path(src,'tables/02_fixed_D09_D26_gene_definitions.csv'));gene_order<-defs$gene
d<-fread(file.path(src,'tables/05_complete_D09_D26_gene_perturbations.csv'))[intervention%in%kord]
qa<-fread(file.path(src,'qa/all_gene_numerical_floor_audit.csv'))[intervention%in%kord]
d<-merge(d,qa,by=c('condition','network_seed','intervention','gene'),sort=FALSE)
stopifnot(nrow(d)==168,uniqueN(d$gene)==21,all(d$distance>0),all(d$software_noise_threshold>0))
d[,distance_to_numerical_floor:=distance/software_noise_threshold]
z<-d[,.(mean_percentile=mean(percentile),min_percentile=min(percentile),max_percentile=max(percentile),
 mean_distance=mean(distance),above_floor_seeds=sum(!below_software_noise_threshold),
 mean_floor_ratio=mean(distance_to_numerical_floor),min_floor_ratio=min(distance_to_numerical_floor),max_floor_ratio=max(distance_to_numerical_floor),n_technical_seeds=.N),by=.(condition,intervention,program,gene)]
stopifnot(nrow(z)==84,all(z$n_technical_seeds==2))

z[,qualifies_for_focus:=min_percentile>=.9&above_floor_seeds==2]
key<-gene_order[gene_order%in%z[qualifies_for_focus==TRUE]$gene]
stopifnot(setequal(key,c('HMGCS1','HMGCR','MSMO1','NSDHL')))
fwrite(d,file.path(out,'tables/01_single_KO_all21_gene_by_seed.csv'))
fwrite(z,file.path(out,'tables/02_single_KO_gene_summary_and_selection_audit.csv'))
fwrite(data.table(gene=key,rule='Union across single-KO/condition contexts: >=90th percentile in BOTH seeds AND above package numerical floor in BOTH seeds; post-hoc descriptive selection'),file.path(out,'tables/03_focus_gene_selection.csv'))
pstat<-fread(file.path(src,'tables/06_program_matched_background_tests.csv'))[intervention%in%kord]
fwrite(pstat,file.path(out,'tables/04_single_KO_pathway_tests_original_correction.csv'))

theme_set(theme_classic(base_family='Times New Roman',base_size=11)+theme(
 axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),axis.title=element_text(face='bold'),
 axis.text=element_text(face='bold',color='#35464B'),plot.title=element_text(face='bold',size=15,color='#354D55'),
 plot.subtitle=element_text(size=10.5,color='#65777A'),plot.caption=element_text(size=8.5,hjust=0,lineheight=1.12,color='#647478'),
 strip.text=element_text(face='bold',size=11),strip.background=element_rect(fill='#F7F1E7',color='#DED9CF'),
 legend.position='bottom',legend.title=element_text(face='bold'),plot.margin=margin(13,15,12,13)))
gene_text<-c('SREBF1','SREBF2',gene_order)
split_text<-function(g){
 if(inherits(g,'text')&&length(g$label)>1L){kids<-lapply(seq_along(g$label),function(i){k<-g;k$label<-g$label[i];for(n in c('x','y','hjust','vjust','rot'))if(length(k[[n]])>1L)k[[n]]<-k[[n]][i];if(!is.null(k$gp))for(n in names(k$gp))if(length(k$gp[[n]])>1L)k$gp[[n]]<-k$gp[[n]][i];k$name<-paste0(g$name,'_',i);k$vp<-NULL;split_text(k)});return(gTree(children=do.call(gList,kids),vp=g$vp,name=paste0(g$name,'_individual')))}
 if(inherits(g,'text')&&is.character(g$label)&&length(g$label)==1L&&g$label%in%gene_text)g$gp$font<-4L
 if(inherits(g,'gtable'))g$grobs<-lapply(g$grobs,split_text)
 if(inherits(g,'gTree')&&length(g$children))g$children<-do.call(gList,lapply(g$children,split_text))
 g
}
save_pdf<-function(p,name,h){
 cairo_pdf(file.path(out,'qa/metric_device.pdf'),width=8.27,height=h,family='Times New Roman');g<-split_text(ggplotGrob(p));dev.off()
 cairo_pdf(file.path(out,'figures',paste0(name,'.pdf')),width=8.27,height=h,family='Times New Roman');grid.newpage();grid.draw(g);dev.off();message('SAVED ',name)
}
disp<-function(x){x<-copy(x);x[,`:=`(KO=factor(klab[intervention],klab[kord]),Condition=factor(condition,c('control','epilepsy'),c('Control','Epilepsy')),Program=factor(mlab[program],mlab),gene=factor(gene,rev(gene_order)))];x}

h<-disp(z);h[,label:=as.character(round(100*mean_percentile))]
p1<-ggplot(h,aes(KO,gene,fill=mean_percentile))+geom_tile(color='white',linewidth=.8)+
 geom_tile(data=h[above_floor_seeds==2],fill=NA,color='#617B73',linewidth=.85,width=.95,height=.94)+
 geom_text(aes(label=label),family='Times New Roman',size=3.15,color='#3A525B')+
 facet_grid(Program~Condition,scales='free_y',space='free_y')+
 scale_fill_gradientn(colours=c('#FBFAF5','#E6EEEB','#C6DAD7','#91B6B7','#648F98'),values=c(0,.5,.7,.9,1),limits=c(0,1),
 name='Mean perturbation\nrank percentile',labels=scales::label_percent(accuracy=1),breaks=c(0,.5,.7,.9,1),guide=guide_colorbar(display='rectangles',nbin=40))+
 labs(title='R2 single-gene virtual knockout',subtitle='Mevalonate and sterol synthesis | complete 21-gene panels',x='Virtual knockout target',y=NULL,
 caption='Numbers: mean distance-rank percentile across two technical network seeds, not expression change.\nOutlined cells: raw distance exceeds the conservative numerical floor in both seeds; not a significance symbol.\nExploratory scTenifoldKnk sensitivity; pathway-level matched-background tests did not pass FDR < 0.05.')+
 theme(axis.text.y=element_text(face='bold.italic',size=10.5),axis.text.x=element_text(face='bold.italic',size=12),
 axis.line=element_blank(),axis.ticks=element_blank(),legend.position='right',strip.text.y=element_text(size=10.5),panel.spacing=unit(.65,'lines'))
save_pdf(p1,'01_R2_single_KO_synthesis_gene_sensitivity',h=8.8)

kd<-disp(d[gene%in%key]);kd[,Seed:=factor(network_seed,1:2,c('Seed 1','Seed 2'))]
ks<-disp(z[gene%in%key])
fwrite(kd,file.path(out,'tables/05_focus_gene_amplitude_source_data.csv'))
p2<-ggplot(kd,aes(distance_to_numerical_floor,gene,color=KO,group=KO))+
 geom_vline(xintercept=1,color='#A8B4AC',linetype=2,linewidth=.6)+
 geom_errorbar(data=ks,aes(x=mean_floor_ratio,xmin=min_floor_ratio,xmax=max_floor_ratio),orientation='y',width=.16,linewidth=.7,position=position_dodge(width=.5))+
 geom_point(aes(shape=Seed),size=3.3,position=position_dodge(width=.5))+
 facet_grid(Program~Condition,scales='free_y',space='free_y')+
 scale_x_log10(breaks=c(.01,.1,1,10,100),labels=c('0.01','0.1','1','10','100'),expand=expansion(mult=c(.1,.12)))+
 scale_color_manual(values=pal,name='Virtual KO')+scale_shape_manual(values=c(16,17),name='Technical seed')+
 labs(title='Repeatedly high-ranked synthesis genes',subtitle='Four-gene descriptive focus | raw perturbation amplitudes remain visible',
 x='Distance / conservative numerical floor (log scale)',y=NULL,
 caption='Vertical line: software numerical floor, not biological or statistical significance. Bars: technical seed ranges, not CIs.\nPost-hoc display rule: top 10% rank AND above numerical floor in both seeds in at least one KO/condition context.\nThe rule selects these four genes; all contexts are shown. Same-cohort selection is not independent validation.\nUnsigned network sensitivity cannot establish expression direction or prove causal TF regulation.')+
 theme(axis.text.y=element_text(face='bold.italic',size=12),axis.text.x=element_text(size=10),strip.text.y=element_text(size=10.5),
 panel.spacing=unit(.75,'lines'),legend.text=element_text(size=10))
save_pdf(p2,'02_R2_single_KO_four_gene_amplitude_focus',h=7.3)

writeLines(c('# R2单基因虚拟敲除：两张精简图','',
 '本次仅修改既有单敲结果的展示，删除新图中的联合敲除；没有删除历史文件、重建网络、调整参数、改变距离或重新挑选统计方法。',
 '默认用户所说SREBF指SREBF1。两个数据库和三个时期在每个condition内合并；仍分别展示control与epilepsy，以免混合两个不同的WT网络。',
 '', '## 图1：主图',
 '01_R2_single_KO_synthesis_gene_sensitivity.pdf：完整D26的8个基因与D09的13个基因，全21基因保留。颜色/数字是两个技术种子的平均扰动距离百分位；不是RNA变化百分比。',
 '边框表示两个种子的原始距离都超过软件保守数值阈值。高排名与稳定幅度分开编码，避免把接近数值阈值的深色格子当成强生物学反应。没有显著性星号。',
 '', '## 图2：关键候选摘要',
 '02_R2_single_KO_four_gene_amplitude_focus.pdf：事后展示规则为在任一单敲/condition场景中，两次排名均至少第90百分位，且两次原始距离均超过软件保守数值阈值；自动得到HMGCS1、HMGCR、MSMO1、NSDHL。',
 '第二张保留这4个基因在两种单敲、两个condition中的所有结果，不只截取支持最强的场景。横轴为原始距离除以对应网络的数值阈值，采用对数轴；竖线1只是数值阈值，不是生物效应阈值或显著性阈值。',
 '候选选择源于同一批数据，是探索性摘要而非独立验证。圆/三角是技术种子，不是动物；横线是技术范围，不是动物95%CI。',
 '', '## 可支持与不可支持的结论',
 '可描述：SREBF1/2单敲模拟中，部分甲羟戊酸/甾醇合成基因呈较高的网络扰动敏感性，提示它们可能参与R2生物合成程序的调控。',
 '不能改写成：证明SREBF1/2是关键因果调控因子；证明敲除导致基因表达下降、胆固醇合成下降或疾病改善。完整通路匹配背景检验仍未通过FDR<0.05，许多基因原始位移较小。',
 '未因为删除联合敲除图而缩小既有多重校正家族；表04保留原始p/q及原12项家族字段。没有以当前四基因选择重新做更容易显著的富集检验。',
 '', '## 保存与导出',
 '只有两张最终PDF，低饱和配色、Times New Roman、可编辑矢量图元。源数据、候选筛选规则、脚本和日志均在本目录。全部仅在服务器，未下载到本地。',
 '通用Nature预检中的Arial/SVG/raster默认要求由用户TNR/PDF-only要求覆盖。执行PDF结构检查，不声称完成人工视觉审查或编辑器导入测试。'),file.path(out,'README_CN.md'))
writeLines(c('Archetype: quantitative grid with full-panel heatmap hero plus four-gene amplitude support.',
 'Style-only inheritance from previous R figure helpers; biological contrast and source metrics unchanged.',
 'No joint KO in deliverable data or panels; all21 single-KO program genes preserved in main figure.',
 'Four-gene focus is explicitly post-hoc, algorithmically selected, and displayed in every single-KO/condition context.',
 'No new p/q computation. No animal-level inferential test, significance star, direct-target or causal proof claim.',
 'All exports are live Times New Roman vector PDF; individual label grobs; no image output or local preview.'),file.path(out,'qa/figure_contract.txt'))
capture.output(sessionInfo(),file=file.path(out,'logs/sessionInfo.txt'))
message('FOCUS_FIGURES_COMPLETE')
