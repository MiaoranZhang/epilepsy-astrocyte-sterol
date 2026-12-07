options(stringsAsFactors=FALSE,warn=1)
root<-Sys.getenv("STUDY_PROJECT")
src<-file.path(root,'116_R2_identity_function_evidence_20261015')
out<-file.path(src,'pooled_20261016')
for(d in c('figures','tables','qa','logs','scripts'))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(root,'env/R/aarch64-unknown-linux-gnu-library/4.4'),file.path(root,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(ggplot2);library(data.table);library(grid);library(patchwork)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))

pooled_colour<-'#7B9F95'
cond_pal<-c(control='#95B8CA',epilepsy='#E3AAA3')
cluster_order<-paste0('R',0:9)
theme_set(theme_classic(base_family='Times New Roman',base_size=10)+theme(
 axis.line=element_line(linewidth=.7),axis.ticks=element_line(linewidth=.6),
 axis.title=element_text(face='bold'),axis.text=element_text(face='bold',color='#303B40'),
 plot.title=element_text(face='bold',size=14,color='#344650'),plot.subtitle=element_text(size=10,color='#53666D'),
 plot.caption=element_text(size=8,hjust=0,color='#536068',lineheight=1.1),strip.text=element_text(face='bold',size=10),
 strip.background=element_rect(fill='#F7F2E9',color='#DDD8CE'),legend.position='bottom',
 legend.title=element_text(face='bold'),plot.margin=margin(12,14,12,12)))
split_text<-function(g){
 if(inherits(g,'text')&&length(g$label)>1L){kids<-lapply(seq_along(g$label),function(i){k<-g;k$label<-g$label[i];for(n in c('x','y','hjust','vjust','rot'))if(length(k[[n]])>1L)k[[n]]<-k[[n]][i];if(!is.null(k$gp))for(n in names(k$gp))if(length(k$gp[[n]])>1L)k$gp[[n]]<-k$gp[[n]][i];k$name<-paste0(g$name,'_',i);k$vp<-NULL;split_text(k)});return(gTree(children=do.call(gList,kids),vp=g$vp,name=paste0(g$name,'_individual')))}
 if(inherits(g,'gtable'))g$grobs<-lapply(g$grobs,split_text)
 if(inherits(g,'gTree')&&length(g$children))g$children<-do.call(gList,lapply(g$children,split_text))
 g
}
save_pdf<-function(p,name,h=8.27,w=8.27){
 cairo_pdf(file.path(out,'qa/metric_device.pdf'),width=w,height=h,family='Times New Roman')
 g<-split_text(if(inherits(p,'patchwork'))patchworkGrob(p)else ggplotGrob(p));dev.off()
 cairo_pdf(file.path(out,'figures',paste0(name,'.pdf')),width=w,height=h,family='Times New Roman')
 grid.newpage();grid.draw(g);dev.off();message('SAVED ',name)
}
tab<-function(n)fread(file.path(src,'tables',n))
fmt<-function(p)ifelse(is.na(p),'NA',ifelse(p<.0001,formatC(p,format='e',digits=1),formatC(p,format='f',digits=3)))
reg<-tab('02b_primary_program_registry.csv');pn<-reg$program
pretty<-c('Glutamate clearance','Water / ion homeostasis','Endfoot scaffold (no AQP4)',
 'Synaptogenic secreted factors','Sterol biosynthesis | D09','Mevalonate precursors | D26',
 'Efflux / lipoprotein transport','Lysosomal lipid handling','Cytosolic lipolysis (2 genes)',
 'Mitochondrial fatty-acid oxidation','Oxidative phosphorylation','Reactive-associated genes')
names(pretty)<-pn
eff<-tab('09_program_R2_specificity_paired_effects.csv')
sens<-tab('10_program_robustness_effects.csv')
ann<-eff[scenario=='Pooled'&program%in%pn]
ann<-ann[match(pn,program)]
elig<-tab('01_unit_cell_inventory.csv')[primary_unit==TRUE]$unit_id
stopifnot(length(elig)==31,nrow(ann)==12,all(ann$n_units==31))
fwrite(ann,file.path(out,'tables/primary_12_pooled_program_effects.csv'))

u<-tab('05_full_UMAP_coordinates.csv');u[,state:=ifelse(cluster=='R2','R2','Other retained astrocyte candidates')]
cent<-u[,.(UMAP_1=median(UMAP_1),UMAP_2=median(UMAP_2)),by=cluster]
span<-max(diff(range(u$UMAP_1)),diff(range(u$UMAP_2)))*1.06
ux<-mean(range(u$UMAP_1))+c(-.5,.5)*span;uy<-mean(range(u$UMAP_2))+c(-.5,.5)*span
p1<-ggplot()+geom_point(data=u[cluster!='R2'],aes(UMAP_1,UMAP_2),color='#DFE1DF',size=.28,alpha=.7)+
 geom_point(data=u[cluster=='R2'],aes(UMAP_1,UMAP_2),color='#8EBAAC',size=.4,alpha=.85)+
 geom_label(data=cent,aes(UMAP_1,UMAP_2,label=cluster),family='Times New Roman',fontface='bold',size=3.2,
 fill='white',color='#40555C',label.size=0,label.padding=unit(.12,'lines'))+
 coord_equal(xlim=ux,ylim=uy,expand=FALSE)+labs(title='R2 within the astrocyte RPCA atlas',subtitle='Existing RPCA embedding | all 26,748 nuclei retained',
 x='UMAP 1',y='UMAP 2',caption='R2: 4,865 nuclei; 4,812 contribute to the eligible 31 animal/sample-unit cohort.\nGrey: all other retained candidates, including mixed-lineage R9. No cells are subsampled.\nEmbedding proximity is not a functional, spatial-localization or lineage-trajectory measurement.')+
 theme(panel.border=element_rect(fill=NA,color='#5D676A',linewidth=.5),axis.line=element_blank())
save_pdf(p1,'01_R2_full_atlas_UMAP',h=8.27)

d0<-tab('06b_animal_cluster_marker_expression.csv')[n_cells>=10&unit_id%in%elig]
d<-d0[,.(mean_log1p_CP10K=mean(mean_log1p_CP10K),pct_detected=mean(pct_detected),n_units=uniqueN(unit_id)),by=.(cluster,gene)]
panels<-list('Astrocyte core'=c('ALDH1L1','SOX9','SLC1A3','GLUL'),
 'Water / ion'=c('AQP4','KCNJ10','MLC1','SLC4A4'),'Scaffold'=c('DMD','SNTA1','DTNA','DAG1'),
 'Neuron RNA'=c('RBFOX3','SNAP25','SYT1','SLC17A7'),'Oligo RNA'=c('MBP','PLP1','MOG'),
 'Myeloid RNA'=c('P2RY12','TMEM119','C1QA'))
gmap<-rbindlist(lapply(names(panels),function(k)data.table(gene=panels[[k]],panel=k)))
d<-merge(d,gmap,by='gene');d[,panel:=factor(panel,names(panels))]
d[,cluster:=factor(cluster,rev(cluster_order))];d[,gene:=factor(gene,unlist(panels))]
d[,z:=if(sd(mean_log1p_CP10K)>0)as.numeric(scale(mean_log1p_CP10K))else 0,by=gene]
fwrite(d,file.path(out,'tables/figure02_lineage_DotPlot_source_data.csv'))
p2<-ggplot(d,aes(gene,cluster))+geom_tile(data=unique(d[cluster=='R2',.(gene,cluster,panel)]),fill='#EAF2ED',height=.92,width=.96)+
 geom_point(aes(size=pct_detected,fill=z),shape=21,color='#8D9999',stroke=.2)+
 facet_grid(.~panel,scales='free_x',space='free_x')+
 scale_size_area(max_size=4.4,limits=c(0,100),breaks=c(0,25,50,75,100),name='Detected (%)')+
 scale_fill_gradient2(low='#C6D8E0',mid='#FAF8F3',high='#CC9B85',midpoint=0,limits=c(-2.5,2.5),oob=scales::squish,name='Expression z-score',guide=guide_colorbar(display='rectangles',nbin=40))+
 labs(title='R2 identity | lineage and functional markers',subtitle='Pooled datasets | equal animal-cluster weights | RNA assay',x=NULL,y=NULL,
 caption='Colour: gene-scaled mean log1p(CP10K) across pooled clusters; size: equal-unit mean detection rate.\nEligible units have >=10 nuclei per cluster profile; R2 is shaded. No database-specific rows or scales.\nNeuronal RNA alone cannot distinguish ambient RNA, doublets or biological co-expression.')+
 theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,face='bold.italic',size=8),axis.text.y=element_text(size=8),
 strip.text.x=element_text(size=8),strip.text.y=element_text(size=9),panel.spacing.x=unit(.12,'cm'))
save_pdf(p2,'02_R2_lineage_and_independent_markers_DotPlot_pooled',h=6.8,w=8.8)

genes<-c('MYOC','AQP4','ALDH1A1','DISP3','ME3','UNC5C','RGS6','KCNJ3','CADPS','GRIN3A','NRP2','KCNQ3','ADAMTS9','PDGFD','ROBO2')
de<-tab('12b_pseudobulk_marker_evidence.csv')[gene%in%genes&scenario=='Pooled']
de[,gene:=factor(gene,rev(genes))]
de[,evidence:=ifelse(adj.P.Val<.05,'Transcriptome q < 0.05','q >= 0.05')]
fwrite(de,file.path(out,'tables/figure03_pooled_pseudobulk_marker_source_data.csv'))
p3<-ggplot(de,aes(logFC,gene))+geom_vline(xintercept=0,linetype=2,color='#B0B7B5')+
 geom_errorbar(aes(xmin=CI.L,xmax=CI.R),orientation='y',width=.17,linewidth=.65,color=pooled_colour)+
 geom_point(aes(shape=evidence),size=2.8,color=pooled_colour)+
 scale_shape_manual(values=c('Transcriptome q < 0.05'=16,'q >= 0.05'=1),name=NULL)+
 labs(title='R2 marker enrichment | pooled pseudobulk',subtitle='Pooled datasets | 31 paired animal/sample units',
 x='R2 - other astrocytes (log2 fold change)',y=NULL,
 caption='Raw RNA counts aggregated per unit and state; TMM, voom/limma and unit fixed effects.\nPoints: pooled R2 effects; bars: moderated 95% confidence intervals.\nq: BH across the tested transcriptome. These are post-clustering exploratory tests.\nThe historical 15-marker panel is unchanged, including neuronal-associated genes.')+
 theme(axis.text.y=element_text(face='bold.italic',size=11))
save_pdf(p3,'03_R2_pooled_pseudobulk_marker_forest',h=8.27)

f<-eff[program%in%pn&scenario=='Pooled'];f[,program_label:=factor(pretty[program],rev(pretty))]
f[,pos:=as.numeric(program_label)]
a4<-f[scenario=='Pooled'];a4[,label:=paste0('p=',fmt(p),'  q=',fmt(q_BH_12_programs))]
ran<-range(c(f$CI_low,f$CI_high),na.rm=TRUE);step<-diff(ran);tx<-ran[2]+.06*step
p4<-ggplot(f,aes(effect,pos))+geom_vline(xintercept=0,linetype=2,color='#ADB6B3')+
 geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation='y',width=.15,linewidth=.7,color=pooled_colour)+
 geom_point(shape=16,size=3,color=pooled_colour)+
 geom_text(data=a4,aes(x=tx,y=as.numeric(program_label),label=label),inherit.aes=FALSE,hjust=0,size=2.7,family='Times New Roman',color='#52616A')+
 scale_y_continuous(breaks=seq_along(pretty),labels=rev(pretty),expand=expansion(add=.6))+
 scale_x_continuous(expand=expansion(mult=c(.03,.02)),limits=c(ran[1]-.04*step,tx+.55*step))+
 labs(title='Which functions distinguish R2?',subtitle='Pooled datasets | R2 - other retained astrocytes',
 x='Mean UCell score difference (95% CI)',y=NULL,
 caption='n=31 paired animal/sample units; >=10 nuclei per state. Points: pooled effects; bars: 95% confidence intervals.\nTwo-sided paired t test; BH q corrected within all 12 predefined programs.\nPositive = enriched in R2, not increased in epilepsy. Enrichment does not establish physiological flux.\nThe 2-gene cytosolic lipolysis panel is narrower than a complete lipolysis pathway.')+
 theme(axis.text.y=element_text(size=9.5),axis.text.x=element_text(size=9))
save_pdf(p4,'04_R2_functional_program_animal_paired_forest_pooled',h=7.6,w=8.8)

pr<-tab('07_animal_cluster_program_scores.csv');elig<-tab('01_unit_cell_inventory.csv')[primary_unit==TRUE]$unit_id
heat<-melt(pr[n_cells>=10&unit_id%in%elig],id.vars=c('unit_id','dataset','cluster'),measure.vars=pn,variable.name='program')
heat<-heat[,.(mean_score=mean(value),n_units=uniqueN(unit_id)),by=.(cluster,program)]
heat[,z:=if(sd(mean_score)>0)as.numeric(scale(mean_score))else 0,by=program]
heat[,program_label:=factor(pretty[as.character(program)],rev(pretty))];heat[,cluster:=factor(cluster,cluster_order)]
fwrite(heat,file.path(out,'tables/figure05_function_heatmap_source_data.csv'))
p5<-ggplot(heat,aes(cluster,program_label,fill=z))+geom_tile(color='white',linewidth=.6)+
 geom_tile(data=heat[cluster=='R2'],fill=NA,color='#5B8375',linewidth=.8)+
 scale_fill_gradient2(low='#A7C0D0',mid='#FAF8F2',high='#DCB7A1',limits=c(-2.5,2.5),oob=scales::squish,name='Within-program z',guide=guide_colorbar(display='rectangles',nbin=40))+
 labs(title='R2 functions in the R0-R9 context',subtitle='Pooled datasets | equal animal-cluster weights',x=NULL,y=NULL,
 caption='Colour: descriptive z-score across the ten pooled cluster means, calculated separately per program.\nIt is not a disease effect or statistical significance. R2 is outlined.\nOnly >=10-cell profiles from the 31 eligible units contribute; missing profiles are not imputed.')+
 theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.y=element_text(size=8.5),legend.position='right')
save_pdf(p5,'05_R0_R9_functional_program_heatmap_pooled',h=7.3,w=8.6)

sel<-pn[c(1,2,3,4,5,6,7,10,11)]
pa<-tab('08_R2_other_animal_paired_program_scores.csv')[program%in%sel]
pa[,label:=factor(pretty[program],pretty[sel])]
pl<-melt(pa,id.vars=c('unit_id','dataset','condition','program','label'),measure.vars=c('other','R2'),variable.name='state',value.name='score')
pl[,state:=factor(state,c('other','R2'),c('Other','R2'))]
aa<-ann[program%in%sel];aa[,label:=factor(pretty[program],pretty[sel])];aa[,text:=paste0('p=',fmt(p),' | q=',fmt(q_BH_12_programs))]
p6<-ggplot(pl,aes(state,score))+geom_line(aes(group=unit_id),color='#C9CFCD',linewidth=.3,alpha=.75)+
 geom_boxplot(aes(group=state),fill='#F3EFE5',color='#6D7C80',width=.4,outlier.shape=NA,linewidth=.45)+
 geom_point(aes(color=condition),size=1.25,alpha=.85)+facet_wrap(~label,ncol=3,scales='free_y')+
 geom_text(data=aa,aes(x=1.5,y=Inf,label=text),inherit.aes=FALSE,vjust=1.4,size=2.55,family='Times New Roman')+
 scale_y_continuous(expand=expansion(mult=c(.08,.23)))+scale_color_manual(values=cond_pal,labels=c(control='Control',epilepsy='Epilepsy'),name=NULL)+
 labs(title='R2 function | animal-paired score profiles',subtitle='Each line joins two states from the same animal/sample unit',x=NULL,y='Animal mean UCell score',
 caption='Pooled identity comparison: 31 units, including 14 control and 17 epilepsy units. Colours identify condition only.\nBoxes: median and IQR; whiskers: 1.5 IQR. Points are unit means, not individual cells.\nTwo-sided paired t tests; q is BH within all 12 primary programs, not only the nine panels shown.')+
 theme(strip.text=element_text(size=8.3),axis.text=element_text(size=8.5),panel.spacing=unit(.65,'lines'))
save_pdf(p6,'06_R2_animal_paired_functional_profiles',h=8.5,w=9.1)

extra<-c('S01_Water_ion_without_AQP4','S02_Transport_without_APOE')
names_extra<-c('Water / ion without AQP4','Transport without APOE');names(names_extra)<-extra
rr<-rbind(eff[scenario=='Pooled'],sens,fill=TRUE)[program%in%c(pn,extra)]
sens_order<-c('Pooled','Exclude R9','Remove high neuronal RNA','Control animals only','Epilepsy animals only','RNA complexity sensitivity')
rr[,scenario:=factor(scenario,sens_order,labels=c('Primary','No R9','Lower neuron RNA','Controls','Epilepsy','Complexity adjusted'))]
rr[,program_label:=factor(c(pretty,names_extra)[program],rev(c(pretty,names_extra)))]
rr[,label:=ifelse(is.na(effect),'NA',sprintf('%+.3f',effect))]
fwrite(rr,file.path(out,'tables/figure07_robustness_source_data.csv'))
mx<-max(abs(rr$effect),na.rm=TRUE)
p7<-ggplot(rr,aes(scenario,program_label,fill=effect))+geom_tile(color='white',linewidth=.65)+
 geom_text(aes(label=label),family='Times New Roman',size=2.7,color='#35474E')+
 scale_fill_gradient2(low='#A7C0D0',mid='#FAF8F2',high='#DCB7A1',limits=c(-mx,mx),name='R2 - other\nUCell difference',guide=guide_colorbar(display='rectangles',nbin=40))+
 labs(title='R2 functional identity | robustness audit',subtitle='All predefined functional programs; direction and magnitude, not a significance filter',x=NULL,y=NULL,
 caption='All columns pool datasets; numbers are paired R2-minus-other effects, not database-specific results.\nLower neuron RNA: original top-decile exclusion sensitivity, not validated doublet removal.\nComplexity adjusted: effect at zero paired log1p(nFeature) difference. Exact p/q and n are retained in source data.\nTwo single-gene-dependence checks are secondary and outside the 12-program primary BH family.')+
 theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.y=element_text(size=8.7),
 axis.text.x=element_text(angle=30,hjust=1,size=8.5),legend.position='right')
save_pdf(p7,'07_R2_functional_evidence_robustness',h=8.27,w=9.1)

loo<-eff[scenario=='Pooled'&grepl('_LOO_',program)]
loo[,omitted:=sub('.*_LOO_','',program)];loo[,branch:=ifelse(grepl('F05_',program),'Sterol biosynthesis | D09','Mevalonate precursors | D26')]
loo[,omitted:=factor(omitted,rev(unique(omitted)))];loo[,ypos:=as.numeric(omitted)]
whole<-eff[scenario=='Pooled'&program%in%pn[5:6]];whole[,branch:=ifelse(program==pn[5],'Sterol biosynthesis | D09','Mevalonate precursors | D26')]
p8<-ggplot(loo,aes(effect,omitted))+geom_vline(xintercept=0,linetype=2,color='#B0B7B5')+
 geom_vline(data=whole,aes(xintercept=effect),color='#E1C49E',linewidth=.85)+
 geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation='y',width=.17,color='#8CA8A3',linewidth=.55)+
 geom_point(color='#75978B',size=2.2)+facet_wrap(~branch,ncol=1,scales='free_y')+
 labs(title='Is R2 biosynthesis enrichment single-gene driven?',subtitle='Full D09 (13 genes) and D26 (8 genes) | one gene omitted per row',
 x='Paired R2 - other UCell difference (95% CI)',y='Omitted gene',
 caption='Each row rescores all nuclei after omitting the named gene, using the same UCell settings and 31 paired units.\nGold line: corresponding complete-program effect. These sensitivity estimates are not independent replications.\nDirection stability supports a multi-gene signature, not measured metabolic flux or SREBP2 processing.')+
 theme(axis.text.y=element_text(face='bold.italic',size=8.8),panel.spacing=unit(.8,'lines'))
save_pdf(p8,'08_R2_D09_D26_leave_one_gene_out',h=8.8,w=8.27)

ind<-list('Water / ion'=c('AQP4','KCNJ10','MLC1','HEPACAM','SLC4A4'),
 'Endfoot scaffold'=c('DMD','SNTA1','DTNA','DAG1'),
 'Glutamate clearance'=c('SLC1A2','SLC1A3','GLUL'),
 'Synaptogenic factors'=c('SPARCL1','THBS1','THBS2','THBS4','GPC4','GPC5','GPC6','CHRDL1'))
ig<-rbindlist(lapply(names(ind),function(k)data.table(gene=ind[[k]],panel=k)))
ide<-merge(ig,tab('12_pseudobulk_all_gene_R2_vs_other.csv')[scenario=='Pooled'],by='gene',all.x=TRUE)
ide[,panel:=factor(panel,names(ind))];ide[,gene:=factor(gene,rev(unlist(ind)))]
ide[,evidence:=ifelse(is.na(adj.P.Val),'Not tested',ifelse(adj.P.Val<.05,'Transcriptome q < 0.05','q >= 0.05'))]
fwrite(ide,file.path(out,'tables/figure09_independent_gene_pseudobulk_evidence.csv'))
f09<-ide[!is.na(logFC)]
p9<-ggplot(f09,aes(logFC,gene))+geom_vline(xintercept=0,linetype=2,color='#AEB7B4')+
 geom_errorbar(aes(xmin=CI.L,xmax=CI.R),orientation='y',width=.2,color='#9CAAA8',linewidth=.6)+
 geom_point(aes(fill=evidence),shape=21,size=2.8,color='#667D79',stroke=.5)+
 facet_wrap(~panel,ncol=2,scales='free')+
 scale_fill_manual(values=c('Transcriptome q < 0.05'='#92B8A8','q >= 0.05'='#FAF8F1'),name=NULL)+
 labs(title='Independent functional genes | R2 vs other states',subtitle='Complete predefined panels, not restricted to positive or significant genes',
 x='Paired pseudobulk log2 fold change (95% CI)',y=NULL,
 caption='Pooled n=31 animal/sample units; TMM/voom/limma with unit fixed effects. q: BH across the tested transcriptome.\nAll predefined panel genes are retained in the source table; genes below the pseudobulk filter are not imputed.\nNot every constituent gene is enriched. Endfoot-related transcription does not establish perivascular localization.')+
 theme(axis.text.y=element_text(face='bold.italic',size=10),panel.spacing=unit(.9,'lines'))
save_pdf(p9,'09_R2_independent_functional_gene_evidence',h=8.27,w=8.6)

writeLines(c('Figure conclusion contract: pooled functional identity of existing R2; no disease effect inferred from R2-minus-other contrasts.',
 'Source data: tables/ and source-generating R analysis script. All raw cells preserved for UMAP; profiles require >=10 nuclei for equal-unit quantitative panels.',
 'Primary family: 12 predefined functional programs; paired animal/sample-unit inference and per-scenario BH. All exact p/q and intervals retained, without threshold-based plot removal.',
 'No raster or local previews. PDF live text uses Times New Roman; text vectors split into independently editable grobs. Bold axes/ticks and italic marker labels.',
 'User overrides generic Nature guide: Times New Roman, PDF-only, larger near-square presentation size. Final production resizing requires journal-specific review.',
 'No visual inspection claimed without opening the PDF on server. Automated PDF/font/geometry checks are structural QA only.'),file.path(out,'qa/figure_contract_and_exceptions.txt'))
writeLines(c('# R2功能图：合并数据库版本（2026-10-16）','',
 '本目录为两个数据库合并展示版，原版保留不覆盖。全部结果仅在服务器。',
 '02 DotPlot直接从每动物-亚群的RNA表达/检出率重新汇总，动物等权，再跨R0–R9作基因z-score；不是将两个来源的z-score平均。',
 '03 marker森林图采用既有31个动物/样本单位的pooled pseudobulk效应，不再分别显示数据库。',
 '04 功能森林图仅显示12项pooled效应；原始p、q和置信区间不变，BH家族仍为12项。',
 '05 功能热图从每动物-亚群UCell均值重新合并，动物等权，再跨R0–R9作每程序z-score。',
 '01/06/07/08/09本身已是pooled分析，本版统一收录；07的列是稳健性场景而不是数据库。',
 '合并数据库不等于把动物混成一个样本，也不改变统计单位。R2-minus-other身份比较不等同于epilepsy-minus-control。',
 '没有重新积分、聚类、修改标签、重新选择基因或重新计算UCell；原始对象、分来源审计和原图不覆盖。',
 '风格继承：低饱和度、Times New Roman、可编辑矢量PDF；源数据在tables/。',
 '原版详细方法/功能解释仍见上级RESULTS_CN.md，新的DotPlot/热图使用本目录所述pooled汇总定义。'),file.path(out,'README_CN.md'))
capture.output(sessionInfo(),file=file.path(out,'logs/figure_sessionInfo.txt'))
message('FIGURES_COMPLETE')
