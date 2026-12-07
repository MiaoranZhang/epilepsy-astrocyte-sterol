options(stringsAsFactors=FALSE,warn=1)
project<-Sys.getenv("STUDY_PROJECT")
base<-file.path(project,'22_astro_nonharmony_methods_20260927');out<-file.path(project,'110_R2_case_control_composition_Dorothea_20261014')
.libPaths(c(file.path(project,'env/R/aarch64-unknown-linux-gnu-library/4.4'),file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(ggplot2);library(data.table);library(patchwork);library(grid)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
x<-readRDS(file.path(out,'objects/verified_plot_inputs.rds'))
cl<-paste0('R',0:8);mods<-c('D09_Cholesterol_sterol_synthesis','D26_Mevalonate_precursor_synthesis')
mlab<-setNames(c('Cholesterol biosynthesis | D09','Mevalonate precursors | D26'),mods)
pal<-setNames(c('#EAA9A4','#A6CDB9','#EAC879','#A6BDD9','#C6AED0','#90C9C7','#D8B49E','#B9C68C','#C2BDD9'),cl)
condfill<-c(control='#C9E8DC',epilepsy='#F9E5BE');conddot<-c(control='#91BDA9',epilepsy='#DAB57A')
tfpal<-c(SREBF2='#6D9CA3',SREBF1='#D5A065',Other='#A6AAA5')
theme_set(theme_classic(base_family='Times New Roman',base_size=11)+theme(axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),axis.title=element_text(face='bold'),axis.text=element_text(face='bold'),plot.title=element_text(face='bold',size=14),plot.subtitle=element_text(size=10),plot.caption=element_text(size=8,hjust=0),strip.text=element_text(face='bold',size=11),strip.background=element_rect(fill='#FCF5E9',color='#CCC5B9',linewidth=.45),legend.title=element_text(face='bold'),plot.margin=margin(10,12,10,10)))
split_text<-function(g){if(inherits(g,'text')&&length(g$label)>1L){kids<-lapply(seq_along(g$label),function(i){k<-g;k$label<-g$label[i];for(n in c('x','y','hjust','vjust','rot'))if(length(k[[n]])>1L)k[[n]]<-k[[n]][i];if(!is.null(k$gp))for(n in names(k$gp))if(length(k$gp[[n]])>1L)k$gp[[n]]<-k$gp[[n]][i];k$name<-paste0(g$name,'_',i);k$vp<-NULL;k});return(gTree(children=do.call(gList,kids),vp=g$vp,name=paste0(g$name,'_individual')))};if(inherits(g,'gtable'))g$grobs<-lapply(g$grobs,split_text);if(inherits(g,'gTree')&&length(g$children))g$children<-do.call(gList,lapply(g$children,split_text));g}
save_pdf<-function(p,name,h=8.27,w=8.27){cairo_pdf(file.path(out,'qa/metric_device.pdf'),width=w,height=h,family='Times New Roman');g<-split_text(if(inherits(p,'patchwork'))patchworkGrob(p)else ggplotGrob(p));dev.off();cairo_pdf(file.path(out,'figures',paste0(name,'.pdf')),width=w,height=h,family='Times New Roman');grid.newpage();grid.draw(g);dev.off();message('Saved ',name)}
boxplot_condition<-function(d,annotation,title,subtitle,ytitle){
 ggplot(d,aes(condition,value,fill=condition))+geom_boxplot(width=.52,outlier.shape=NA,color='#69716B',linewidth=.65)+
 geom_point(aes(color=condition),position=position_jitter(width=.10,height=0,seed=20261014),size=2.25,alpha=.9)+
 facet_wrap(~panel,nrow=1,scales='free_y')+scale_fill_manual(values=condfill,guide='none')+scale_color_manual(values=conddot,guide='none')+
 scale_x_discrete(labels=c(control='Control',epilepsy='Epilepsy'))+scale_y_continuous(expand=expansion(mult=c(.05,.27)))+
 geom_text(data=annotation,aes(x=1.5,y=Inf,label=text),inherit.aes=FALSE,vjust=1.3,family='Times New Roman',size=3.15,lineheight=1.12)+
 labs(title=title,subtitle=subtitle,x=NULL,y=ytitle,caption='One point = one animal. Boxes: median/IQR; whiskers: 1.5 IQR. Statistics are stage-adjusted, not raw box differences.')+
 theme(axis.text.x=element_text(size=12),panel.spacing=unit(.45,'cm'))
}
d<-melt(x$r2,id.vars=c('unit_id','condition','stage'),measure.vars=mods,variable.name='module',value.name='value');d[,module:=as.character(module)];d[,panel:=factor(mlab[module],mlab)]
ann<-x$program[model=='stage_adjusted'];ann[,panel:=factor(mlab[module],mlab)];ann[,text:=sprintf('p = %.3g | q = %.3g\nControl n = %d; Epilepsy n = %d',p,q_BH2,n_control,n_case)]
save_pdf(boxplot_condition(d,ann,'R2 synthesis programs | epilepsy versus control','Pooled 4 d / 3 w / 6 w; 31 animals; BH correction within the two programs','Animal mean UCell score'),'01_R2_D09_D26_case_control_boxplots',h=6.4)
fwrite(d,file.path(out,'tables/14_R2_program_boxplot_source.csv'))

c<-copy(x$composition);c[,cluster:=factor(cluster,cl)];c[,condition:=factor(condition,c('control','epilepsy'))]
codes<-x$codes$display_code;c[,display_code:=factor(display_code,codes)]
p2<-ggplot(c,aes(display_code,percentage,fill=cluster))+geom_col(width=.88,color='white',linewidth=.1)+
 facet_grid(condition~.,scales='free_x',space='free_x',labeller=labeller(condition=c(control='Control | 19 animals',epilepsy='Epilepsy | 21 animals')))+
 scale_fill_manual(values=pal,drop=FALSE)+scale_y_continuous(limits=c(0,100),breaks=c(0,25,50,75,100),expand=c(0,0))+
 labs(title='Astrocyte subcluster composition by animal',subtitle='Observed R0-R8 nuclei; pooled stages; animals ordered by stage within each condition',x='Animal code (mapping in Source Data)',y='Fraction of R0-R8 (%)',fill='Subcluster',caption='Direct cell counts, not deconvolution. Each animal sums to 100%; zero clusters retained. R9 excluded from denominator.')+
 theme(legend.position='bottom',axis.text.x=element_text(size=9),panel.spacing=unit(.4,'cm'))+guides(fill=guide_legend(nrow=1))
save_pdf(p2,'02_R0_R8_case_control_animal_stacked_composition',h=8.27)
fwrite(c,file.path(out,'tables/15_animal_stacked_composition_plot_source.csv'))
s<-copy(x$composition_summary);s[,cluster:=factor(cluster,cl)];s[,condition:=factor(condition,c('control','epilepsy'))]
tot<-s[,.(total=sum(n_cells)),by=condition]
pcount<-ggplot(s,aes(condition,n_cells,fill=cluster))+geom_col(width=.52,color='white',linewidth=.3)+scale_fill_manual(values=pal)+scale_x_discrete(labels=c(control='Control',epilepsy='Epilepsy'))+scale_y_continuous(expand=expansion(mult=c(0,.13)))+
 geom_text(data=tot,aes(condition,total,label=paste0('N = ',format(total,big.mark=','))),inherit.aes=FALSE,vjust=-.8,family='Times New Roman',fontface='bold',size=3.6)+labs(title='Captured cell counts',x=NULL,y='Number of nuclei',fill='Subcluster')
pmean<-ggplot(s,aes(condition,mean_animal_percent,fill=cluster))+geom_col(width=.52,color='white',linewidth=.3)+scale_fill_manual(values=pal)+scale_x_discrete(labels=c(control='Control',epilepsy='Epilepsy'))+scale_y_continuous(limits=c(0,100),breaks=c(0,25,50,75,100),expand=c(0,0))+labs(title='Equal-animal mean composition',x=NULL,y='Mean animal fraction (%)',fill='Subcluster')
p3<-(pcount+pmean)+plot_layout(guides='collect')+plot_annotation(title='R0-R8 | case-control counts and composition',subtitle='Raw captured counts and equal-animal proportions answer different questions',caption='Control: 19 animals; epilepsy: 21 animals. Counts depend on cell recovery and do not estimate absolute tissue abundance.')&theme(legend.position='bottom')
save_pdf(p3,'03_R0_R8_case_control_count_and_mean_composition',h=6.4)
fwrite(s,file.path(out,'tables/16_group_summary_plot_source.csv'))
ps<-copy(x$proportion_statistics);ps[,cluster:=factor(cluster,rev(cl))];ps[,call:=ifelse(q_BH9<.05,'BH9 q < 0.05','Not significant')]
p4<-ggplot(ps,aes(estimate,cluster,color=cluster))+geom_vline(xintercept=0,linetype=2,color='#A3A59F')+geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation='y',width=.17,linewidth=.7)+geom_point(aes(shape=call),size=3)+scale_color_manual(values=pal,guide='none')+scale_shape_manual(values=c('BH9 q < 0.05'=18,'Not significant'=16))+labs(title='R0-R8 | animal-level composition shifts',subtitle='Epilepsy - control; 40 animals; stage adjusted; 95% CI; BH across 9 subclusters',x='Adjusted composition difference (percentage points)',y=NULL,shape=NULL,caption='Fractions are relative to sampled R0-R8 nuclei. Raw p, BH9 q, HC3 and logit sensitivity are in Source Data.')+theme(legend.position='bottom')
save_pdf(p4,'04_R0_R8_animal_composition_case_control_forest',h=6.4)
fwrite(ps,file.path(out,'tables/17_composition_forest_source.csv'))

nine<-c('ATF4','ESR1','GLI2','ELK1','PPARA','NR1H3','E2F4','SREBF1','SREBF2')
tf<-copy(x$TF_statistics[model=='stage_adjusted']);tf[,highlight:=ifelse(TF%in%c('SREBF1','SREBF2'),TF,'Other')]
selected<-tf[TF%in%nine];setorder(selected,effect);selected[,TF:=factor(TF,levels=as.character(TF))]
fwrite(data.table(TF=nine,eligible=nine%in%tf$TF),file.path(out,'tables/18_requested_TF_panel_inventory.csv'))
fwrite(selected,file.path(out,'tables/19_selected_TF_lollipop_plot_source.csv'))
range<-range(c(selected$CI_low,selected$CI_high,0));span<-diff(range);anno_x<-range[2]+.08*span
selected[,text:=sprintf('q=%.2g; k=%d',q_all_TFs,n_targets)]
band<-selected[highlight!='Other'];band[,y:=as.numeric(TF)]
p5<-ggplot(selected,aes(effect,TF))+geom_rect(data=band,aes(xmin=-Inf,xmax=Inf,ymin=y-.46,ymax=y+.46),inherit.aes=FALSE,fill='#FCF1DC',alpha=.75)+
 geom_vline(xintercept=0,linetype=2,color='#A2A59D',linewidth=.5)+geom_segment(aes(x=0,xend=effect,yend=TF,color=highlight),linewidth=.65,alpha=.65)+
 geom_errorbar(aes(xmin=CI_low,xmax=CI_high,color=highlight),orientation='y',width=.12,linewidth=.7)+
 geom_point(aes(color=highlight,size=highlight),shape=16)+scale_size_manual(values=c(SREBF2=4,SREBF1=4,Other=2.6),guide='none')+
 scale_color_manual(values=tfpal,breaks=c('SREBF2','SREBF1','Other'),labels=c('SREBF2 focus','SREBF1 focus','Other TFs'))+
 geom_text(aes(x=anno_x,label=text),hjust=0,family='Times New Roman',size=3,color='#555E56')+
 coord_cartesian(xlim=c(range[1]-.07*span,range[2]+.48*span))+
 labs(title='R2 | transcription-factor target activity',subtitle=sprintf('Epilepsy - control; 31 animals; stage adjusted; BH across all %d eligible TFs',x$n_TFs),x='Signed target-score difference (95% moderated CI)',y=NULL,color=NULL,caption='SREBF1/2 are highlighted regardless of significance. k = measured target count. This is not protein or nuclear TF activity.')+
 theme(axis.text.y=element_text(face='bold.italic',size=12),legend.position='bottom')
save_pdf(p5,'05_R2_DoRothEA_TF_lollipop_SREBF1_SREBF2_highlight',h=7.6)
tf[,minus_log10_q:=-log10(pmax(q_all_TFs,1e-300))]
tf[,call:=ifelse(q_all_TFs<.05,ifelse(effect<0,'Lower','Higher'),'Not significant')]
v<-ggplot(tf,aes(effect,minus_log10_q))+geom_hline(yintercept=-log10(.05),linetype=2,color='#ADAEA8')+geom_vline(xintercept=0,color='#DEDFD9',linewidth=.3)+geom_point(aes(color=call),size=1.7,alpha=.75)+scale_color_manual(values=c(Lower='#9AB6C1',Higher='#E2BB91','Not significant'='#CFD1CB'))+
 geom_point(data=tf[highlight!='Other'],aes(effect,minus_log10_q),inherit.aes=FALSE,color=tfpal[tf[highlight!='Other',highlight]],size=3.5)+
 geom_text(data=tf[highlight!='Other'],aes(label=TF),family='Times New Roman',fontface='bold.italic',size=3.6,hjust=1.05,vjust=-.6)+
 scale_y_continuous(expand=expansion(mult=c(.03,.14)))+
 labs(title='R2 | all eligible DoRothEA transcription factors',subtitle=sprintf('31 animals; %d eligible TFs; stage-adjusted moderated models',x$n_TFs),x='Epilepsy - control target-score difference',y='-log10(BH q)',color=NULL,caption='All eligible TFs retained; only SREBF1 and SREBF2 labelled. Target scores are inferred transcriptional footprints.')+theme(legend.position='bottom')
save_pdf(v,'06_R2_DoRothEA_all_TF_overview',h=7)
fwrite(tf,file.path(out,'tables/20_all_TF_overview_plot_source.csv'))
td<-copy(x$TF_activities[TF%in%c('SREBF1','SREBF2')]);td[,panel:=factor(TF,c('SREBF1','SREBF2'))];td[,value:=activity]
ta<-tf[TF%in%c('SREBF1','SREBF2')];ta[,panel:=factor(TF,c('SREBF1','SREBF2'))];ta[,text:=sprintf('p = %.3g | q = %.3g\nControl n = 14; Epilepsy n = 17',p,q_all_TFs)]
tb<-boxplot_condition(td,ta,'R2 | SREBF1 and SREBF2 target-score distributions','Same 31 animals as the R2 pathway comparison; BH over all eligible TFs','Signed regulon target score')+theme(strip.text=element_text(face='bold.italic'))
save_pdf(tb,'07_R2_SREBF1_SREBF2_case_control_boxplots',h=6.4)
fwrite(td,file.path(out,'tables/21_SREBF_boxplot_source.csv'))
sens<-copy(x$TF_statistics[TF%in%c('SREBF1','SREBF2')]);sens[,TF:=factor(TF,c('SREBF1','SREBF2'))];sens[,model:=factor(model,c('stage_adjusted','stage_plus_complexity','author_batch_plus_complexity'),c('Stage adjusted','Stage + complexity','Author batch + complexity'))]
p8<-ggplot(sens,aes(effect,TF,color=TF))+geom_vline(xintercept=0,linetype=2,color='#A8AAA3')+geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation='y',width=.15,linewidth=.75)+geom_point(size=3.3)+facet_wrap(~model,nrow=1,scales='free_x')+scale_color_manual(values=tfpal,guide='none')+labs(title='SREBF1 / SREBF2 | model sensitivity',subtitle='Same 31 animals; disease coefficient and 95% moderated CI',x='Epilepsy - control target-score difference',y=NULL,caption='Every model retains BH correction across all eligible TFs. Target scores are standardized once on the common cohort.')+theme(axis.text.y=element_text(face='bold.italic'),strip.text=element_text(size=9),panel.spacing=unit(.22,'cm'))
save_pdf(p8,'08_R2_SREBF1_SREBF2_model_sensitivity',h=5.3)
fwrite(sens,file.path(out,'tables/22_SREBF_model_sensitivity_plot_source.csv'))
writeLines(c('Eight requested/companion figure PDFs generated from verified inputs.','All boxes display every eligible animal value, not every cell; horizontal jitter only, no simulated values.','Composition figures use actual captured nuclei, not a deconvolution estimator. R9 is excluded only from the R0-R8 denominator; no relabelling or deletion of the original object.','TF confidence intervals are moderated limma intervals, not lollipop stem lengths. SREBF1/2 highlighting is independent of p/q thresholds.','Same data and network as the preparation script. No local artifact download, no rasterization; live Times New Roman text and individual tick grobs.','Generic SVG/TIFF/sans-serif checks overridden by user PDF-only/TNR requirement. Final editor-import behavior not tested.'),file.path(out,'qa/figure_contract_and_notes.txt'))
capture.output(sessionInfo(),file=file.path(out,'logs/draw_sessionInfo.txt'))
message('COMPLETE: eight editable vector PDFs, server-only.')
