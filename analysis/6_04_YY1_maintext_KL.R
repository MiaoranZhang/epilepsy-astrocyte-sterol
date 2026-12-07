options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(grid);library(systemfonts);library(jsonlite)})
root <- Sys.getenv("STUDY_PROJECT")
out <- file.path(root,'194_YY1_maintext_KL_20261102')
for(d in c('figures','tables','qa','scripts')) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
stopifnot(any(system_fonts()$family=='Times New Roman'))
mouse <- file.path(root,'183_YY1_Srebf2_genome_browser_20261031/tables')
human <- file.path(root,'184_YY1_Srebf2_local_chromatin_20261031/tables')
r <- read.delim(file.path(mouse,'all_11_regions_with_published_YY1_overlap.tsv'))
g <- read.delim(file.path(mouse,'Srebf2_RefSeq_NM_033218.2_mm39.tsv'))
signal <- read.delim(file.path(mouse,'YY1_GFP_promoter_mm39_fragment_CPM.tsv'))
peaks <- read.delim(file.path(mouse,'published_YY1_peaks_full_locus_mm39.tsv'))
hp <- read.delim(file.path(human,'13_ENCODE_human_SREBF2_local_peak_rectangles.tsv'))
fi <- read.delim(file.path(human,'11_ENCODE_normal_astrocyte_mark_file_inventory.tsv'),colClasses='character')
tss <- g$txStart+1; htss <- 41833104
lead <- subset(peaks,mm39_start0+1==82031192 & mm39_end0==82031586)
regions <- subset(r,region_id %in% c('R07','R08'))
selected <- subset(fi,biological_replicates=='1,2')
selected <- selected[match(c('H3K27ac','H3K4me3'),selected$mark),]
intervals <- hp[hp$accession %in% selected$accession,,drop=FALSE]
stopifnot(tss==82031455,nrow(lead)==1,nrow(signal)==700,nrow(selected)==2,
          identical(selected$accession,c('ENCFF676YVX','ENCFF375FQE')),
          all(signal$fragment_CPM>=0),max(signal$fragment_CPM)<15)
write.table(signal,file.path(out,'tables/mouse_promoter_signal_unchanged.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write.table(intervals,file.path(out,'tables/human_replicated_peak_intervals_unchanged.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
ink <- '#40545E'; sage <- '#86ABA1'; sage_dark <- '#52796D'
gold <- '#C4A166'; gray <- '#ABB6B8'; peach <- '#D6AB92'; blue <- '#85A6BA'
geometry <- list(); ticks <- list()
pdf <- file.path(out,'figures/01_YY1_SREBF2_maintext_KL_132x56mm.pdf')
grDevices::cairo_pdf(pdf,width=132/25.4,height=56/25.4,family='Times New Roman',onefile=TRUE)
grid.newpage()
tx <- function(label,x,y,size=6.3,face='plain',col=ink,just='left',name=NULL) {
  if(is.null(name)) name <- paste0('label_',length(geometry)+1)
  grob <- textGrob(label,x,y,just=just,name=name,gp=gpar(fontfamily='Times New Roman',fontface=face,fontsize=size,col=col))
  grid.draw(grob)
  w <- convertWidth(grobWidth(grob),'npc',TRUE); h <- convertHeight(grobHeight(grob),'npc',TRUE)
  left <- if(just=='left')x else if(just=='right')x-w else x-w/2
  geometry[[length(geometry)+1]] <<- data.frame(name,label,left,right=left+w,bottom=y-h/2,top=y+h/2,size)
  invisible(w)
}
rich <- function(labels,faces,x,y,size=6.4,name='rich') {
  for(i in seq_along(labels))x <- x+tx(labels[i],x,y,size,faces[i],name=paste0(name,'_',i))
}
ln <- function(x,y,col=ink,lwd=1,lty=1) grid.lines(x,y,gp=gpar(col=col,lwd=lwd,lty=lty))
rect <- function(x0,x1,y,h,fill) grid.rect((x0+x1)/2,y,width=x1-x0,height=h,gp=gpar(fill=fill,col=NA))
axis <- function(v,lab,map,y,title,name) {
  ln(map(range(v)),c(y,y),lwd=1.5)
  for(i in seq_along(v)) {
    xx<-map(v[i]);ln(c(xx,xx),c(y,y-.018),lwd=1.2)
    tx(lab[i],xx,y-.053,6.2,'bold',just='centre',name=paste0(name,'_tick_',i))
    ticks[[length(ticks)+1]] <<- data.frame(axis=name,value=v[i],label=lab[i],x=xx,y=y-.053)
  }
  tx(title,mean(map(range(v))),y-.116,6.2,'bold',just='centre',name=paste0(name,'_title'))
}

tx('(K)',.008,.957,8,'bold',name='panel_K')
tx('YY1 promoter occupancy',.054,.957,7.4,'bold',name='K_title')
rich(c('Mouse astrocytes | ','Srebf2'),c('plain','italic'),.054,.890,6.5,'K_species')
xm <- function(pos) .155+(pos-82028501)/7000*.431
r8<-subset(regions,region_id=='R08')
rect(xm(r8$mm39_start1),xm(r8$mm39_end1+1),.480,.665,'#F0F5F1')
ln(rep(xm(tss),2),c(.157,.805),col='#9EAEAA',lwd=.7,lty=2)
tx('TSS',xm(tss),.828,6.2,'bold',just='centre',name='mouse_TSS')
tx('YY1',.012,.689,6.8,'bold',col=sage_dark,name='mouse_signal_label')
tx('Fragment CPM',.012,.626,6.1,name='mouse_CPM')
xp<-as.vector(t(cbind(xm(signal$start0+1),xm(signal$end0+1))))
yp<-rep(signal$fragment_CPM,each=2)
grid.polygon(c(xp[1],xp,tail(xp,1)),c(.459,.459+.330*yp/15,.459),gp=gpar(fill=sage,col=NA))
ln(xp,.459+.330*yp/15,sage_dark,.50)
ln(range(xp),c(.459,.459),lwd=.7)
for(v in c(0,15)) {
  yy<-.459+.330*v/15
  tx(as.character(v),.146,yy,6.2,'bold',just='right',name=paste0('mouse_y_',v))
  ln(c(.150,.155),c(yy,yy),lwd=1)
}
tx('YY1 peak',.012,.367,6.3,'bold',name='published_peak_label')
rect(xm(lead$mm39_start0+1),xm(lead$mm39_end0+1),.367,.042,sage_dark)
tx('-263 to +131 bp',xm(mean(c(lead$mm39_start0+1,lead$mm39_end0))),.410,6.1,'bold',col=sage_dark,just='centre',name='peak_TSS_relative')
tx('Atlas regions',.012,.278,6.3,'bold',name='atlas_label')
for(i in seq_len(nrow(regions))) {
  z<-regions[i,]; mid<-mean(c(z$mm39_start1,z$mm39_end1))
  rect(xm(z$mm39_start1),xm(z$mm39_end1+1),.278,.023,if(z$region_id=='R08')gold else gray)
  tx(z$region_id,xm(mid),.322,6.1,'bold',just='centre',name=paste0('region_',z$region_id))
}
tx('Srebf2',.012,.193,6.6,'bold.italic',name='mouse_gene')
ln(c(xm(tss),.586),c(.193,.193),lwd=.8)
es<-as.numeric(strsplit(g$exonStarts,',',fixed=TRUE)[[1]])
ee<-as.numeric(strsplit(g$exonEnds,',',fixed=TRUE)[[1]])
for(i in seq_along(es)) if(es[i]<82035500 && ee[i]>82028500) {
  a<-max(es[i]+1,82028501);b<-min(ee[i],82035500)
  rect(xm(a),xm(b),.193,.022,ink)
  ca<-max(a,g$cdsStart+1);cb<-min(b,g$cdsEnd)
  if(ca<cb)rect(xm(ca),xm(cb),.193,.042,ink)
}
for(v in seq(tss+900,82035000,by=1200))ln(c(xm(v-95),xm(v),xm(v-95)),c(.207,.193,.179),lwd=.7)
axis(tss+c(-2000,0,2000,4000),c('-2000','0','+2000','+4000'),xm,.143,'Distance from TSS (bp; mm39)','mouse_x')

tx('(L)',.622,.957,8,'bold',name='panel_L')
tx('Active promoter chromatin',.669,.957,7.1,'bold',name='L_title')
rich(c('Human astrocytes | ','SREBF2'),c('plain','italic'),.669,.890,6.5,'L_species')
tx('Window: TSS -2,000 to +200 bp',.650,.830,6.1,name='human_promoter_window')
xh <- function(v) .650+(v+5000)/10000*.330
rect(xh(-2000),xh(201),.489,.640,'#F3F1EA')
ln(rep(xh(0),2),c(.169,.809),gold,.9,2)
tx('H3K27ac',.650,.777,6.5,'bold',name='H3K27ac_label')
tx('H3K4me3',.650,.525,6.5,'bold',name='H3K4me3_label')
for(i in seq_len(nrow(selected))) {
  y<-c(.675,.420)[i];f<-selected[i,];z<-subset(intervals,accession==f$accession)
  ln(c(xh(-5000),xh(5000)),c(y,y),col='#E0E7E6',lwd=.65)
  for(j in seq_len(nrow(z))) {
    a<-max(-5000,z$start0[j]-htss); b<-min(5000,z$end0[j]-htss)
    if(b>a)rect(xh(a),xh(b),y,.058,if(i==1)peach else blue)
  }
}
tx('Replicated peak sets',.650,.290,6.1,name='replicated_label')
tx('SREBF2',xh(0),.204,6.6,'bold.italic',just='centre',name='human_gene')
axis(c(-5000,0,5000),c('-5','0','+5'),xh,.143,'Distance from TSS (kb; GRCh38)','human_x')
dev.off()
bb<-do.call(rbind,geometry)
write.table(bb,file.path(out,'qa/text_geometry.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write.table(do.call(rbind,ticks),file.path(out,'qa/independent_axis_labels.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
stopifnot(all(bb$left>=.002),all(bb$right<=.998),all(bb$bottom>=.002),all(bb$top<=.998))
write_json(list(backend='R/grid',width_mm=132,height_mm=56,panels=c('K','L'),font='Times New Roman',mouse_signal_bins=700,
  mouse_peak_1based=c(82031192,82031586),mouse_peak_TSS_relative=c(-263,131),mouse_replicates=1,
  human_replicated_sets=selected$accession,human_TSS_0based=htss,promoter_window=c(-2000,200),
  source_values_changed=FALSE,signal_smoothing=FALSE,cross_species_overlay=FALSE,disease_comparison=FALSE,
  remaining_all11_overview_and_six_tracks='Retained in existing full figure, task192; not discarded from source data.',
  manual_visual_inspection=FALSE,application_import_tested=FALSE,storage='Server only'),
  file.path(out,'qa/layout_contract.json'),auto_unbox=TRUE,pretty=TRUE)
writeLines(c('K, Measured YY1 CUT&RUN in cultured primary mouse astrocytes (GFP; GSE208742/GSM8242619; one deposited replicate). The original 700 10-bp fragment-CPM bins are shown without smoothing or rescaling. The published peak is mm39 chr15:82,031,192-82,031,586 (1-based closed), TSS -263 to +131 bp, within Region08. Region07 and Region08, the RefSeq NM_033218.2 model, and the original promoter zoom are retained.',
'L, Independent normal human NH-A astrocyte H3K27ac and H3K4me3 replicated peak sets from ENCODE (ENCFF676YVX and ENCFF375FQE; GRCh38). Rectangles represent called-peak intervals rather than coverage intensity. The shaded analysis window is TSS -2,000 to +200 bp. The integrated sets are not additional biological replicates.',
'Mouse and human experiments are shown separately, not as same-cell co-occupancy or an epilepsy-control comparison. The atlas overview and all individual histone-mark replicate tracks remain available in the previous full figure for supplementary presentation.',
'Layout: 132 x 56 mm; editable vector PDF; Times New Roman; K:L roughly60:40 with a small gutter. Scale uniformly when inserting; do not stretch axes separately.',
'User-specific font, panel-label and PDF-only output requirements override generic Arial/SVG/TIFF source-validator defaults. Only nonvisual server-side structural and geometric QA is available; no local artifact download or Illustrator import test.'),file.path(out,'Figure_legend_and_layout.txt'))
cat('MAIN_TEXT_KL_PDF_COMPLETE\n',pdf,'\n')
