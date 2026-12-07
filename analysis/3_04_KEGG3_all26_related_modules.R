options(stringsAsFactors=FALSE,warn=1)
project <- Sys.getenv("STUDY_PROJECT")
base <- file.path(project,'22_astro_nonharmony_methods_20260927')
out <- file.path(project,'103_KEGG3_all26_related_modules_20261014')
for(z in c('figures','tables','logs','qa'))dir.create(file.path(out,z),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(dirname(project),'envs/R-4.4-library'),file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(grid)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
oldfile<-file.path(base,'27_pooled_KEGG_case_control_20260929/pooled_ALL_models_statistics.csv')
fullfile<-file.path(project,'100_fullKEGG10_pooled_case_control_20261013/tables/07_FULL10_all_models_statistics.csv')
defdir<-file.path(base,'26_KEGG_directional_UCell_20260928/definitions')
deffile<-file.path(defdir,'directional_gene_definitions_and_mapping.csv')
setfile<-file.path(defdir,'KEGG_directional_and_full_gene_sets.rds')
animalfile<-file.path(project,'100_fullKEGG10_pooled_case_control_20261013/tables/03_independent_sample_scores_40.csv')
old<-fread(oldfile);full<-fread(fullfile);defs<-fread(deffile);sets<-readRDS(setfile);animals<-fread(animalfile)
paths<-c('mmu01040','mmu00100','mmu00900')
titles<-c(mmu01040='Unsaturated fatty acid biosynthesis',mmu00100='Steroid biosynthesis',mmu00900='Terpenoid backbone biosynthesis')
models<-c('pooled_Welch','stage_adjusted','author_batch_plus_complexity')
fullmodels<-c('pooled_Welch','pooled_stage_adjusted','pooled_author_batch_plus_complexity')
modelnames<-c('Raw pooled Welch','Stage-adjusted','Author batch + RNA complexity')
mods<-names(sets)[grepl('^D[0-9]{2}_',names(sets))]
stopifnot(length(mods)==26,nrow(animals)==40)

audit<-rbindlist(lapply(paths,function(pth){rbindlist(lapply(mods,function(m){
 g<-sets[[m]];pg<-sets[[paste0('FULL_',pth)]];shared<-intersect(g,pg)
 def<-unique(defs[module==m,.(pathway,label)])
 stopifnot(nrow(def)==1)
 data.table(pathway=pth,module=m,label=def$label,original_parent=def$pathway,
 n_module_genes=length(g),n_shared=length(shared),shared_fraction=length(shared)/length(g),
 relation=if(!length(shared))'No overlap'else if(length(shared)==length(g))'Fully contained'else 'Partial overlap',
 original_parent_match=def$pathway==pth,shared_genes=paste(shared,collapse=';'),
 outside_parent_genes=paste(setdiff(g,pg),collapse=';'),complete_module_genes=paste(g,collapse=';'))
}))}))
stopifnot(nrow(audit)==78,audit[pathway=='mmu01040'&n_shared>0,.N]==3,
 audit[pathway=='mmu00100'&n_shared>0,.N]==3,audit[pathway=='mmu00900'&n_shared>0,.N]==1)
fwrite(audit,file.path(out,'tables/01_all26_vs_3pathways_gene_membership_audit.csv'))
selected<-audit[n_shared>0]
fwrite(selected,file.path(out,'tables/02_displayed_modules_and_overlap.csv'))
for(m in models)for(fam in c('directional_primary','directional_secondary')){
 d<-old[model==m&family==fam&is.finite(p)]
 stopifnot(max(abs(d$q_BH-p.adjust(d$p,'BH')))<1e-12)
}
fr<-rbindlist(lapply(paths,function(pth){rbindlist(lapply(seq_along(models),function(k){
 f<-full[pathway==pth&model==fullmodels[k]];stopifnot(nrow(f)==1)
 parent<-data.table(pathway=pth,module=paste0('FULL_',pth),level='Full KEGG',label='Full KEGG pathway',model=models[k],
 n_genes=f$n_RNA_genes,n_shared=f$n_RNA_genes,relation='Full pathway',original_parent=pth,effect=f$effect,
 CI_low=f$CI_low,CI_high=f$CI_high,p=f$p,q=f$q_BH_10,q_family_n=10L,q_family='10 full KEGG pathways')
 kids<-rbindlist(lapply(selected[pathway==pth]$module,function(mod){
  s<-old[module==mod&model==models[k]];a<-selected[pathway==pth&module==mod];stopifnot(nrow(s)==1,nrow(a)==1)
  famn<-old[model==models[k]&family==s$family&is.finite(p),.N]
  data.table(pathway=pth,module=mod,level='Original directional module',label=s$label,model=models[k],
   n_genes=s$n_genes,n_shared=a$n_shared,relation=a$relation,original_parent=a$original_parent,
   effect=s$effect,CI_low=s$CI_low,CI_high=s$CI_high,p=s$p,q=s$q_BH,q_family_n=famn,q_family=s$family)
 }))
 rbind(parent,kids)
}))}))
stopifnot(nrow(fr)==30,all(is.finite(fr$CI_low)))
animals[,condition:=factor(condition,levels=c('control','epilepsy'))]
animals[,stage:=factor(timepoint,levels=c('4d','3w','6w'))]
animals[,batch_verified:=factor(batch_verified)]
for(mod in unique(selected$module))for(m in models){
 d<-as.data.frame(animals);d$y<-d[[mod]]
 if(m=='pooled_Welch'){
  tt<-t.test(d$y[d$condition=='epilepsy'],d$y[d$condition=='control']);pv<-tt$p.value
  eff<-mean(d$y[d$condition=='epilepsy'])-mean(d$y[d$condition=='control'])
 }else{
  fit<-lm(if(m=='stage_adjusted')y~condition+stage else y~condition+batch_verified+mean_log1p_nFeature,data=d)
  cf<-summary(fit)$coefficients;eff<-cf['conditionepilepsy',1];pv<-cf['conditionepilepsy',4]
 }
 s<-fr[module==mod&model==m];stopifnot(all(abs(s$effect-eff)<1e-10),all(abs(s$p-pv)<1e-10))
}
fr[,support:=factor(ifelse(q<.05,'FDR-supported',ifelse(p<.05&q>=.05&q<.10,'Nominal / borderline','Not FDR-supported')),
 levels=c('FDR-supported','Nominal / borderline','Not FDR-supported'))]
fr[,model_plot:=factor(model,levels=models,labels=modelnames)]
fr[,q_note:=paste0('BH',q_family_n)]
fwrite(fr,file.path(out,'tables/03_forest_statistics_unchanged_p_q.csv'))
fwrite(animals[,c('unit_id','dataset','sample_id','timepoint','condition','batch_verified','mean_log1p_nFeature',unique(selected$module)),with=FALSE],file.path(out,'tables/04_selected_module_animal_scores.csv'))
fwrite(data.table(file=c(oldfile,fullfile,deffile,setfile,animalfile),md5=unname(tools::md5sum(c(oldfile,fullfile,deffile,setfile,animalfile)))),file.path(out,'tables/05_source_checksums.csv'))
pal<-c('FDR-supported'='#D42522','Nominal / borderline'='#D5A72D','Not FDR-supported'='#8F969C')
theme_set(theme_classic(base_family='Times New Roman',base_size=11)+theme(axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),axis.title=element_text(face='bold'),axis.text=element_text(face='bold',colour='black'),plot.background=element_rect(fill='white',colour=NA)))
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
export<-function(p,name,h){
 cairo_pdf(file.path(out,'qa/font_metric_device.pdf'),width=8.27,height=h,family='Times New Roman')
 gt<-split_text(patchworkGrob(p));dev.off()
 cairo_pdf(file.path(out,'figures',name),width=8.27,height=h,family='Times New Roman')
 grid.newpage();grid.draw(gt);dev.off()
}
for(i in seq_along(paths)){
 pth<-paths[i];d<-copy(fr[pathway==pth]);u<-d[model==models[1]]
 u[,row_label:=vapply(seq_len(.N),function(j){
  s<-u[j]
  if(s$level=='Full KEGG')return(paste0('Full KEGG | ',s$n_genes,' genes'))
  paste0(substr(s$module,1,3),' | ',paste(strwrap(s$label,width=27),collapse='\n'),
   '\n',if(s$relation=='Partial overlap')paste0('Partial overlap: ',s$n_shared,'/',s$n_genes,' genes')else paste0('Fully contained: ',s$n_genes,' genes'))
 },character(1))]
 d[,row_label:=factor(u$row_label[match(module,u$module)],levels=rev(u$row_label))]
 d[,stat_label:=paste0('p = ',vapply(p,fmt,character(1)),'\n',q_note,' q = ',vapply(q,fmt,character(1)))]
 left<-min(d$CI_low);right<-max(0,max(d$CI_high));span<-right-left
 p<-ggplot(d,aes(effect,row_label,colour=support))+
 geom_vline(xintercept=0,linetype=2,colour='#999999',linewidth=.45)+
 geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation='y',width=.18,linewidth=.7)+geom_point(aes(shape=relation),size=2.6)+
 geom_text(aes(label=stat_label),x=Inf,hjust=-.13,colour='black',family='Times New Roman',size=3.2,lineheight=1.1,show.legend=FALSE)+
 facet_wrap(~model_plot,ncol=1)+
 scale_x_continuous(limits=c(left-.07*span,right+.06*span),n.breaks=4,expand=expansion(mult=0))+
 scale_y_discrete(expand=expansion(add=.6))+
 scale_colour_manual(values=pal,drop=FALSE,name=NULL)+
 scale_shape_manual(values=c('Full pathway'=16,'Fully contained'=16,'Partial overlap'=17),guide='none')+coord_cartesian(clip='off')+
 labs(title=paste(pth,titles[pth],sep=' | '),subtitle='Related original modules from the 26-module panel | pooled case-control',x='Epilepsy - control difference in animal mean UCell',y=NULL)+
 theme(plot.title=element_text(face='bold',size=12.5),plot.subtitle=element_text(size=10),strip.text=element_text(face='bold',size=11),axis.text.y=element_text(size=9.5,lineheight=.95),axis.text.x=element_text(size=9),axis.title.x=element_text(size=10),legend.position='bottom',legend.text=element_text(size=8.5),plot.margin=margin(8,101,6,8))+
 guides(colour=guide_legend(ncol=3))
 caption<-paste0('Control n = 19; Epilepsy n = 21. All eligible astrocytes except R9. Ordinary 95% CI.\nFull KEGG: BH10. Existing modules: original BH20 primary / BH5 secondary families.\nRed: q < 0.05; yellow: p < 0.05 and 0.05 <= q < 0.10; grey: otherwise.\nTriangles: partial overlap; their scores retain the complete original module genes,\nnot just the genes inside this parent pathway. Selection used gene membership, not p values.')
 export(p+plot_annotation(caption=caption,theme=theme(plot.caption=element_text(family='Times New Roman',size=8.3,hjust=0))),sprintf('%02d_%s_all26_related_modules_forest.pdf',i,pth),if(nrow(u)>2)8.8 else 7.2)
}
writeLines(c('# 26个既有模块在三条通路下的完整关联展示',
 '不新增模块、不重新拆分基因集。逐一审计26个既有模块与三条完整KEGG通路的实际RNA映射基因交集，78项审计全部导出。',
 '原始定义的单一parent仍保留在表中；本次还展示跨通路共享关系。Fully contained表示整个既有模块都包含于此通路，不代表其原始parent被改写。',
 'mmu01040: D04(13/13), D05(6/6), D08(4/6). mmu00100: D09(13/13), D21(2/2), D22(1/2). mmu00900: D26(8/8).',
 'D08原属mmu00071，D22原属mmu04979，仅部分共享。三角标记，完整原模块分数照常展示，不能称为此parent内独立完整亚通路。',
 'D04原属mmu00062，D21原属mmu04979，但其整个基因集都包含在新展示parent中。',
 '仍有完整parent成员未被既有26模块覆盖，例如mmu00100维生素D酶、mmu00900蛋白异戊二烯化等。本次不新增这些模块，不能将本图称为覆盖全部parent生化反应。',
 '保留原始40个作者动物/样本，19control、21epilepsy；All_astro_except_R9；继承至少20细胞规则，未新增排除。',
 '三种模型：双侧Welch；score~condition+stage；score~condition+batch_verified+mean_log1p_nFeature。未按stage或dataset拆分。',
 '每个展示模块效应和p复算核对既有结果在1e-10内一致。原q不变：parent BH10，primary20个可检验模块BH，secondary5个BH；没有缩小到展示模块家族。',
 '原始q已逐家族复核与p.adjust一致。横轴是UCell差异，不是log2FC；评分不能证明代谢通量、蛋白活性或反应方向。',
 '分属判断与是否显著无关。父子和跨通路基因重叠不提供独立验证。黄色只表探索性支持。',
 '用户PDF/Times New Roman要求覆盖generic Nature SVG/TIFF/Arial默认。所有PDF/表格/日志仅服务器保存。PDF结构QA不宣称编辑器导入测试或目视检查。',
 'KEGG来源：https://www.kegg.jp/pathway/mmu01040 ; https://www.kegg.jp/pathway/mmu00100 ; https://www.kegg.jp/pathway/mmu00900 ; 基因membership复用20260928快照以保证统计可比。'),file.path(out,'README_ZH.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'logs/sessionInfo.txt'))
print(selected[,.(pathway,module,original_parent,n_shared,n_module_genes,relation)])
writeLines('Render complete; PDF QA pending.',file.path(out,'RENDER_COMPLETE.txt'))
