options(stringsAsFactors=FALSE,warn=1)
root <- Sys.getenv("STUDY_PROJECT")
src <- file.path(root,'170_R2_neuron_genomewide_association_20261027')
out <- file.path(root,'171_R2_function_heatmap_landscape_20261027')
.libPaths(c(file.path(dirname(root),'envs/R-4.4-library'),file.path(root,'60_full_CellChat_20261002/software/R_libs_4.4'),file.path(root,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(grid);library(systemfonts);library(jsonlite)})
stopifnot(capabilities('cairo'),any(system_fonts()$family=='Times New Roman'))
for(d in c('figures','qa'))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
sel <- fread(file.path(src,'tables/17_display_pathway_selection_unrestricted.csv'))[order(display_rank)]
fg <- fread(file.path(src,'tables/18_function_heatmap_source_data.csv'))
stopifnot(nrow(sel)==14,nrow(fg)==84,uniqueN(fg[,.(display_row,display_col)])==84,all(is.finite(fg$NES)))
labels <- gsub('_',' ',sub('^(GOBP|REACTOME)_','',sel$pathway))
labels <- paste0(toupper(substr(labels,1,1)),tolower(substr(labels,2,nchar(labels))))
ink <- '#40545E';muted <- '#6F8089'
pal <- colorRampPalette(c('#88A9BE','#FAFAF8','#D2A187'))(401)
lim <- ceiling(max(abs(fg$NES))*2)/2
colour <- function(x)pal[1+round((pmax(-lim,pmin(lim,x))+lim)/(2*lim)*400)]
W <- 260;H <- 180
filename <- '01_unbiased_functional_association_heatmap_landscape_sentencecase.pdf'
cairo_pdf(file.path(out,'figures',filename),width=W/25.4,height=H/25.4,family='Times New Roman')
dev.control(displaylist='enable')
grid.newpage();pushViewport(viewport(xscale=c(0,W),yscale=c(0,H),clip='off'))
audits <- list();tn <- 0L
tx <- function(s,x,y,size=10,face='plain',just='left',col=ink){
 tn <<- tn+1L
 g <- textGrob(s,unit(x,'native'),unit(y,'native'),just=c(just,'centre'),name=paste0('text_',tn),gp=gpar(fontfamily='Times New Roman',fontface=face,fontsize=size,col=col,lineheight=1.02))
 ww <- convertWidth(grobWidth(g),'mm',TRUE);hh <- convertHeight(grobHeight(g),'mm',TRUE)
 left <- x-if(just=='centre')ww/2 else if(just=='right')ww else 0
 audits[[length(audits)+1L]] <<- data.table(name=paste0('text_',tn),label=s,left,right=left+ww,bottom=y-hh/2,top=y+hh/2,size)
 stopifnot(left>=1,left+ww<=W-1,y-hh/2>=1,y+hh/2<=H-1)

 grid.rect(unit(.15,'native'),unit(.15,'native'),width=unit(.01,'mm'),height=unit(.01,'mm'),gp=gpar(fill='white',col=NA))
 grid.draw(g)
}
ln <- function(x,y,col='#DCE3E5',lwd=1)grid.lines(unit(x,'native'),unit(y,'native'),gp=gpar(col=col,lwd=lwd))
rect <- function(x,y,w,h,fill)grid.rect(unit(x,'native'),unit(y,'native'),width=unit(w,'mm'),height=unit(h,'mm'),gp=gpar(fill=fill,col=NA))
dot <- function(x,y,r=.42)grid.circle(unit(x,'native'),unit(y,'native'),r=unit(r,'mm'),gp=gpar(fill=ink,col=NA))
wrap_mm <- function(s,width,size){
 words <- strsplit(s,' ',fixed=TRUE)[[1]];lines <- character();current <- ''
 for(word in words){
  test <- if(nchar(current))paste(current,word)else word
  g <- textGrob(test,gp=gpar(fontfamily='Times New Roman',fontsize=size))
  if(nchar(current)&&convertWidth(grobWidth(g),'mm',TRUE)>width){lines<-c(lines,current);current<-word}else current<-test
 }
 paste(c(lines,current),collapse='\n')
}
tx('R2 pathways and the neuronal transcriptome',7,H-9,17,'bold')
tx('Genome-wide ranking | disease- and stage-adjusted | no custom neuronal modules',7,H-17,10.3,col=muted)
colx <- c(128,150,172,202,224,246)
rect(150,H-28,65,7,'#EEF3F5');rect(224,H-28,65,7,'#F4EFEB')
tx('Excitatory neurons',150,H-28,12,'bold','centre')
tx('Inhibitory neurons',224,H-28,12,'bold','centre')
tx('Neuronal pathway',7,H-38,11,'bold')
for(j in 1:6)tx(c('D09','D26','Srebf2')[(j-1)%%3+1],colx[j],H-38,11.3,if(j%%3==0)'bold.italic'else'bold','centre')
ln(c(7,256),rep(H-42.5,2),lwd=1.2)
mapping <- data.table(pathway=sel$pathway,label=labels,wrapped_label=vapply(labels,wrap_mm,character(1),width=106,size=10.3))
rowh <- pmax(7.9,3.7*(lengths(strsplit(mapping$wrapped_label,'\n',fixed=TRUE)))+.7)
ys <- H-44-cumsum(rowh)+rowh/2
stopifnot(min(ys-rowh/2)>24)
for(i in 1:14){
 yy <- ys[i]
 if(i%%2==0)rect(131.5,yy,249,rowh[i],'#F8FAFA')
 tx(mapping$wrapped_label[i],7,yy,10.3)
 for(j in 1:6){
  v <- fg[display_row==i & display_col==j];stopifnot(nrow(v)==1)
  rect(colx[j],yy,20.4,rowh[i]-1.1,colour(v$NES))
  tx(sprintf('%.1f',v$NES),colx[j],yy,10.3,if(v$q_global_model<.05)'bold'else'plain','centre')
  if(v$q_global_model<.05)dot(colx[j]+8.2,yy+rowh[i]/2-1.7)
 }
}
ln(rep(187,2),c(H-43,min(ys-rowh/2)),col='#D3DDDF',lwd=1)
tx('Association enrichment (NES)',58,21,10.3,'bold','centre')
for(i in 1:240)rect(14+(i-.5)/240*88,14.5,88/240+.02,3.5,colour(-lim+(i-.5)/240*2*lim))
for(v in c(-lim,0,lim))tx(sprintf('%.1f',v),14+(v+lim)/(2*lim)*88,8.8,9.3,'bold','centre')
tx('Negative',7,3.6,9);tx('Positive',88,3.6,9)
dot(125,17.5,.55);tx('Global BH q < 0.05',128,17.5,10)
tx('Colour: NES; numbers: NES to one decimal.',123,10.8,9.8)
tx('D09: cholesterol biosynthesis; D26: mevalonate precursors.',123,4.2,9.3)
popViewport();proof <- recordPlot();dev.off()

png(file.path(out,'qa/layout_proof.png'),width=1800,height=round(1800*H/W),res=1800/(W/25.4),type='cairo')
replayPlot(proof);dev.off()
ta <- rbindlist(audits);fwrite(ta,file.path(out,'qa/text_geometry.csv'))
overlaps <- data.table(label1=character(),label2=character(),dx=numeric(),dy=numeric())
for(i in 1:(nrow(ta)-1))for(j in (i+1):nrow(ta)){
 dx <- min(ta$right[i],ta$right[j])-max(ta$left[i],ta$left[j]);dy <- min(ta$top[i],ta$top[j])-max(ta$bottom[i],ta$bottom[j])
 if(dx>.2&&dy>.2)overlaps <- rbind(overlaps,data.table(label1=ta$label[i],label2=ta$label[j],dx,dy))
}
fwrite(overlaps,file.path(out,'qa/text_overlaps.csv'));stopifnot(nrow(overlaps)==0)
fwrite(mapping,file.path(out,'qa/sentence_case_label_mapping.csv'))
fwrite(fg,file.path(out,'qa/unchanged_heatmap_values.csv'))
write_json(list(backend='R',dimensions_mm=c(W,H),pathways=14,cells=84,unchanged_data=TRUE,unchanged_colour_limits=c(-lim,lim),unchanged_significance='q_global_model < 0.05',text_objects=nrow(ta),overlaps=nrow(overlaps),font='Times New Roman',excluded_observations=0,editor_import_unverified=TRUE),file.path(out,'qa/layout_QA.json'),pretty=TRUE,auto_unbox=TRUE)
cat('COMPLETE',file.path(out,'figures',filename),'\n')
