suppressPackageStartupMessages({library(data.table);library(grid);library(systemfonts);library(jsonlite)})
root <- Sys.getenv("STUDY_PROJECT")
out <- file.path(root,'150_SREBF2_epilepsy_PanUKBB_forest_20261020')
for(k in c('figures','tables','scripts','qa','metadata'))dir.create(file.path(out,k),recursive=TRUE,showWarnings=FALSE)
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
ep <- fread(file.path(root,'144_BrainSeq_SREBF2_multiSNP_MR_20261019/tables/08_all21_multiSNP_results.csv'))[
 regime=='all_reference' & dataset%in%c('ILAE2023_lesion_negative_EUR','ILAE2023_all_EUR')]
ep <- ep[match(c('ILAE2023_lesion_negative_EUR','ILAE2023_all_EUR'),dataset)]
lip <- fread(file.path(root,'149_SREBF2_multicohort_lipid_MR_20261019/tables/03_all_planned_MR_results_and_unavailable_slots.csv'))[
 dataset=='PanUKBB_EUR' & regime=='all_five_requested' & trait%in%c('TC','HDL_C')]
lip <- lip[match(c('TC','HDL_C'),trait)]
stopifnot(nrow(ep)==2,nrow(lip)==2,all(ep$n_used==7),all(lip$n_used==5),all(lip$complete_set))
fwrite(rbindlist(list(ep,lip),fill=TRUE),file.path(out,'tables/01_original_selected_statistics.csv'))
d <- data.table(outcome=c('Focal epilepsy\n(no imaging lesion)','All epilepsy','Total cholesterol','HDL-C'),
 exposure=c(rep('BrainSeq bulk-brain SREBF2 expression',2),rep('SingleBrain astrocyte Ast1 SREBF2 expression',2)),
 dataset=c(ep$dataset,lip$dataset),n_snp=c(ep$n_used,lip$n_used),
 beta=c(ep$beta,lip$beta),se=c(ep$se_MRE,lip$se_MRE),lo=c(ep$lo_MRE,lip$lo_MRE),hi=c(ep$hi_MRE,lip$hi_MRE),
 p=c(ep$p_MRE,lip$p_MRE),lipid_BH45_q=c(NA_real_,NA_real_,lip$q_all_planned_p_MRE),
 scale=c(rep('ILAE author-reconstructed beta, NOT log OR',2),rep('PanUKBB inverse-normalized outcome units',2)),
 y=c(122,104,58,40),colour=c(rep('#809D92',2),rep('#7D9FA7',2)))
stopifnot(all(is.finite(d$beta)),all(d$lo<d$beta & d$beta<d$hi),
 max(abs(d$lo-(d$beta-qnorm(.975)*d$se)))<1e-10,
 max(abs(d$hi-(d$beta+qnorm(.975)*d$se)))<1e-10,
 max(abs(d$p-2*pnorm(-abs(d$beta/d$se))))<1e-10)
d[,`:=`(effect_label=sprintf('%.3f [%.3f, %.3f]',beta,lo,hi),p_label=sprintf('%.4f',p))]
fwrite(d,file.path(out,'tables/02_forest_source_data.csv'))
W<-210;H<-177;ink<-'#40545E';base_font_size<-10
pdf_file<-file.path(out,'figures/01_SREBF2_epilepsy_PanUKBB_5SNP_forest.pdf')
grDevices::cairo_pdf(filename=pdf_file,width=W/25.4,height=H/25.4,family='Times New Roman',onefile=TRUE)
grid.newpage();pushViewport(viewport(xscale=c(0,W),yscale=c(0,H),clip='off'))
audit<-list();nt<-0L
tx<-function(s,x,y,size=base_font_size,face='plain',just='left',name=NULL,col=ink){
 nt<<-nt+1L;if(is.null(name))name<-paste0('text_',nt)
 g<-textGrob(s,x=unit(x,'native'),y=unit(y,'native'),just=c(just,'centre'),name=name,
  gp=gpar(fontfamily='Times New Roman',fontface=face,fontsize=size,col=col,lineheight=1.02))
 w<-convertWidth(grobWidth(g),'mm',TRUE);h<-convertHeight(grobHeight(g),'mm',TRUE)
 left<-x-if(just=='centre')w/2 else if(just=='right')w else 0
 stopifnot(left>=2,left+w<=W-2,y-h/2>=.5,y+h/2<=H-.5)
 audit[[nt]]<<-data.table(name,label=s,left=left,right=left+w,bottom=y-h/2,top=y+h/2,size)

 grid.rect(unit(.5,'native'),unit(.5,'native'),width=unit(.03,'mm'),height=unit(.03,'mm'),gp=gpar(fill='white',col=NA))
 grid.draw(g);invisible(w)
}
ln<-function(x0,y0,x1,y1,col=ink,lwd=1,lty=1)grid.lines(unit(c(x0,x1),'native'),unit(c(y0,y1),'native'),gp=gpar(col=col,lwd=lwd,lty=lty,lineend='butt'))
x<-9;x<-x+tx('SREBF2',x,166,18,'bold.italic',name='title_gene');tx(' MR associations',x,166,18,'bold',name='title')
tx('Selected epilepsy and lipid outcomes | original p values',9,156,11,name='subtitle')
tx('Outcome',9,146,12,'bold',name='header_outcome')
tx('MR estimate',115,146,12,'bold','centre',name='header_estimate')
tx('Beta [95% CI]',164,146,12,'bold','centre',name='header_CI')
tx('Raw p',197,146,12,'bold','centre',name='header_p')
bar<-function(label,y,fill){grid.rect(unit(105,'native'),unit(y,'native'),width=unit(194,'mm'),height=unit(7,'mm'),gp=gpar(fill=fill,col=NA));tx(label,10,y,10.5,'bold')}
bar('BrainSeq | bulk-brain expression | 7-SNP sensitivity',136,'#EEF3F0')
bar('SingleBrain | astrocyte Ast1 expression | 5-SNP sensitivity',72,'#EDF2F4')
panel<-function(xlim,ticks,yaxis,ytop,label,id){
 mp<-function(v)94+(v-xlim[1])/diff(xlim)*43
 ln(mp(0),yaxis,mp(0),ytop,'#AAB6B8',.8,2)
 ln(94,yaxis,137,yaxis,ink,2.25)
 for(i in seq_along(ticks)){xp<-mp(ticks[i]);ln(xp,yaxis,xp,yaxis-1.5,ink,1.8)
  tx(sprintf(if(id=='ILAE')'%.1f'else'%.2f',ticks[i]),xp,yaxis-4.6,10,'bold','centre',paste0(id,'_tick_',i))}
 tx(label,115.5,yaxis-10.3,9.5,'bold','centre',paste0(id,'_axis_title'))
 mp
}
ma<-panel(c(-.02,.22),c(0,.1,.2),92,129,'MR beta (ILAE author scale)','ILAE')
mb<-panel(c(-.005,.07),c(0,.02,.04,.06),28,64,'MR beta (PanUKBB outcome units)','PanUKBB')
for(i in seq_len(nrow(d))){z<-d[i];mp<-if(i<=2)ma else mb;y<-z$y
 tx(z$outcome,10,y+1,12,'bold',name=paste0('outcome_',i))
 tx(if(i<=2)'ILAE 2023 | LD-aware IVW | 7 SNPs'else'PanUKBB EUR | LD-aware IVW | 5 SNPs',10,y-if(i==1)7 else 5,9.3,name=paste0('detail_',i))
 ln(mp(z$lo),y,mp(z$hi),y,z$colour,1.65)
 for(v in c(z$lo,z$hi))ln(mp(v),y-1.3,mp(v),y+1.3,z$colour,1.4)
 grid.circle(unit(mp(z$beta),'native'),unit(y,'native'),r=unit(1.55,'mm'),gp=gpar(fill=z$colour,col='white',lwd=.7))
 tx(z$effect_label,164,y,10.3,'plain','centre',paste0('effect_',i))
 tx(z$p_label,197,y,11.5,'bold','centre',paste0('p_',i))
}
tx('Points: MR beta; bars: 95% CI. Raw p values; lipid results do not pass BH-FDR.',9,9,8.5,name='footnote_statistics')
tx('Different expression instruments and outcome units; separate axes, no pooled estimate.',9,4,8.5,name='footnote_scope')
popViewport();dev.off()
a<-rbindlist(audit);fwrite(a,file.path(out,'qa/text_layout_mm.csv'))
collisions<-list()
for(i in seq_len(nrow(a)-1))for(j in (i+1):nrow(a)){
 ox<-min(a$right[i],a$right[j])-max(a$left[i],a$left[j]);oy<-min(a$top[i],a$top[j])-max(a$bottom[i],a$bottom[j])
 if(ox>.15&&oy>.15)collisions[[length(collisions)+1L]]<-data.table(a=a$name[i],b=a$name[j],ox,oy)
}
if(length(collisions)){fwrite(rbindlist(collisions),file.path(out,'qa/text_collisions.csv'));stop('Text overlap: repair before delivery')}
write_json(list(core_conclusion='Selected exploratory SREBF2 MR estimates are positive for the requested epilepsy and lipid outcomes; neither cross-tissue causality nor a pooled effect is established.',
 archetype='quantitative grid / two-section forest',backend='R',width_mm=W,height_mm=H,rows=4,
 selection='User explicitly selected two PanUKBB 5-SNP outcomes and two existing BrainSeq 7-SNP epilepsy outcomes; no filtering on p within these requested rows.',
 lipid_correction_family=45,lipid_q=lip$q_all_planned_p_MRE,source_statistics_unchanged=TRUE,
 no_pooling=TRUE,separate_axes=TRUE,text_geometry_collisions=0,individual_tick_grobs=7,
 server_only=TRUE,local_downloads=0,target_editor_import_verified=FALSE,
 visual_QA_boundary='R device font-metric bounds and overlap checks; no visual raster preview downloaded or target-editor import performed.'),file.path(out,'qa/figure_contract_and_QA.json'),auto_unbox=TRUE,pretty=TRUE)
writeLines(c('Selected SREBF2 MR associations with epilepsy and lipid outcomes.',
 'Points are MR beta estimates and bars are model-based 95% confidence intervals; p values are original two-sided, unadjusted values. Both sections show requested sensitivity models, not a replacement for the original primary analyses.',
 'Epilepsy: BrainSeq bulk-brain SREBF2 expression, seven available correlated SNPs, LD-aware multiplicative-random-effects GLS-IVW. ILAE author-reconstructed outcome beta is NOT a log odds ratio. The two epilepsy outcomes overlap and are not independent replications.',
 'Lipids: SingleBrain astrocyte Ast1 SREBF2 expression, five correlated SNPs, PanUKBB EUR total cholesterol and HDL-C, LD-aware multiplicative-random-effects GLS-IVW. These two results are nominally significant but not significant after BH adjustment across the45 planned lipid analyses. Corrected p values are preserved in source data.',
 'The5-SNP Ast1 set has an approximate joint F of7.27; weaker joint instruments and low full-region colocalization support limit causal inference. These results do not measure R2-specific SREBF2 activity.',
 'Different exposure sources and outcome scales are separated with independent numerical axes; there is no pooled estimate and beta magnitudes must not be compared across sections.',
 'All artifacts are server-only. R font metrics confirm text bounds and no text overlap. PDF font/text structure is checked separately. No local preview download or target-editor import test is claimed.'),file.path(out,'figure_legend_and_limitations.txt'))
file.copy(file.path(root,'8_02_SREBF2_epilepsy_PanUKBB_forest.R'),file.path(out,'scripts/8_02_SREBF2_epilepsy_PanUKBB_forest.R'),overwrite=TRUE)
capture.output(sessionInfo(),file=file.path(out,'metadata/R_sessionInfo.txt'))
print(d[,.(outcome,beta,lo,hi,p,lipid_BH45_q)])
cat('FIGURE_QA_PASS',pdf_file,'\n')
