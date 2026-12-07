options(stringsAsFactors=FALSE,warn=1)
project <- Sys.getenv("STUDY_PROJECT")
src <- file.path(project,'100_fullKEGG10_pooled_case_control_20261013/tables/07_FULL10_all_models_statistics.csv')
out <- file.path(project,'158_FULL10_grouped_three_models_20261024')
.libPaths(c(file.path(dirname(project),'envs/R-4.4-library'),file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(grid)})
stopifnot(file.exists(src),capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
d <- fread(src)
ids <- c('mmu00061','mmu00062','mmu01040','mmu00071','mmu00100','mmu00561','mmu00564','mmu00600','mmu04979','mmu00900')
models <- c('pooled_Welch','pooled_stage_adjusted','pooled_author_batch_plus_complexity')
model_labels <- c('Raw','Stage-adjusted','Author batch + RNA complexity')
keep <- d[model%in%models]
stopifnot(nrow(keep)==30,!anyDuplicated(keep[,.(pathway,model)]),setequal(keep$pathway,ids))
stopifnot(all(is.finite(as.matrix(keep[,.(effect,CI_low,CI_high,p,q_BH_10)]))),
          all(keep$CI_low<=keep$effect),all(keep$effect<=keep$CI_high))
for(m in models)stopifnot(nrow(keep[model==m])==10,max(abs(keep[model==m,q_BH_10]-p.adjust(keep[model==m,p],'BH',n=10)))<1e-10)
before <- copy(keep[,.(pathway,model,effect,CI_low,CI_high,p,q_BH_10)])
labs <- keep[model==models[2],setNames(label,pathway)]
keep[,y:=11-match(pathway,ids)+c(.24,0,-.24)[match(model,models)]]
keep[,model_key:=factor(model,levels=models,labels=model_labels)]
keep[,support:='Not FDR-significant']
keep[q_BH_10<.05,support:='BH q < 0.05']
keep[model==models[3]&pathway=='mmu00900'&p<.05&q_BH_10>=.05,support:='Nominal support']
keep[,support:=factor(support,levels=c('BH q < 0.05','Nominal support','Not FDR-significant'))]
pal <- c('BH q < 0.05'='#D42522','Nominal support'='#D5A72D','Not FDR-significant'='#8F969C')
shade <- data.frame(ymin=seq(1.5,9.5,by=2),ymax=seq(2.5,10.5,by=2))
p <- ggplot(keep,aes(x=effect,y=y,colour=support,shape=model_key))+
 geom_rect(data=shade,aes(xmin=-Inf,xmax=Inf,ymin=ymin,ymax=ymax),inherit.aes=FALSE,fill='#F4F6F6',colour=NA)+
 geom_vline(xintercept=0,linetype=2,linewidth=.45,colour='#9CA6AA')+
 geom_segment(aes(x=CI_low,xend=CI_high,yend=y),linewidth=.6)+
 geom_segment(aes(x=CI_low,xend=CI_low,y=y-.045,yend=y+.045),linewidth=.6)+
 geom_segment(aes(x=CI_high,xend=CI_high,y=y-.045,yend=y+.045),linewidth=.6)+
 geom_point(size=2.1)+
 scale_shape_manual(values=c(16,17,15),name=NULL)+
 scale_colour_manual(values=pal,drop=FALSE,name=NULL)+
 scale_y_continuous(breaks=10:1,labels=paste(ids,labs[ids],sep=' | '),limits=c(.5,10.5),expand=c(0,0))+
 scale_x_continuous(n.breaks=5,expand=expansion(mult=c(.04,.04)))+
 labs(title='Full KEGG pathways | pooled disease effects',
      subtitle='40 author samples | 3 models per pathway | unchanged estimates and ordinary 95% CI',
      x='Epilepsy - control difference in animal mean UCell',y=NULL,
      caption='BH correction retains all 10 pathways within each model. Gold: nominal p < 0.05, not FDR significance.\nTop / middle / bottom within each pathway: Raw / Stage-adjusted / Author batch + RNA complexity.')+
 theme_classic(base_family='Times New Roman',base_size=10)+
 theme(axis.line=element_line(linewidth=.8),axis.ticks=element_line(linewidth=.65),
       axis.text=element_text(face='bold',colour='#40545E'),axis.text.y=element_text(size=8.8),
       axis.title=element_text(face='bold',colour='#40545E'),plot.title=element_text(face='bold',size=14),
       plot.subtitle=element_text(size=9),plot.caption=element_text(hjust=0,size=8),
       legend.position='bottom',legend.box='vertical',legend.text=element_text(size=8.5),
       plot.background=element_rect(fill='white',colour=NA),plot.margin=margin(8,10,6,7))+
 guides(shape=guide_legend(order=1,nrow=1,override.aes=list(colour='#40545E')),
        colour=guide_legend(order=2,nrow=1,override.aes=list(shape=16)))
split_text <- function(g){
 if(inherits(g,'text')&&length(g$label)>1L){
  kids<-lapply(seq_along(g$label),function(i){k<-g;k$label<-g$label[i];for(n in c('x','y','hjust','vjust','rot'))if(length(k[[n]])>1L)k[[n]]<-k[[n]][i];if(!is.null(k$gp))for(n in names(k$gp))if(length(k$gp[[n]])>1L)k$gp[[n]]<-k$gp[[n]][i];k$name<-paste0(g$name,'_',i);k$vp<-NULL;k})
  return(gTree(children=do.call(gList,kids),vp=g$vp,name=paste0(g$name,'_individual')))
 }
 if(inherits(g,'gtable'))g$grobs<-lapply(g$grobs,split_text)
 if(inherits(g,'gTree')&&length(g$children))g$children<-do.call(gList,lapply(g$children,split_text))
 g
}
for(z in c('figures','tables','logs'))dir.create(file.path(out,z),recursive=TRUE,showWarnings=FALSE)
gt<-split_text(ggplotGrob(p))
cairo_pdf(file.path(out,'figures/01_FULL10_three_models_grouped_forest.pdf'),width=8.27,height=5.9,family='Times New Roman')
grid.newpage();grid.draw(gt);dev.off()
stopifnot(identical(before,keep[,.(pathway,model,effect,CI_low,CI_high,p,q_BH_10)]))
fwrite(keep,file.path(out,'tables/01_plot_source_unchanged_statistics.csv'))
writeLines(c('Layout-only revision: all 30 effects and confidence intervals unchanged.',
 '10 pathway labels, each displayed exactly once; model-specific vertical offsets and shapes.',
 'No pathway, model or animal has been removed. BH family remains 10 pathways/model.',
 'Final editable Cairo PDF uses Times New Roman; user PDF/TNR specification overrides generic SVG/TIFF/sans-serif defaults.',
 'Server-only outputs. Remote rendering and PDF QA must complete before delivery.'),file.path(out,'logs/figure_contract_and_QA.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'logs/sessionInfo.txt'))
cat(file.path(out,'figures/01_FULL10_three_models_grouped_forest.pdf'),'\n')
