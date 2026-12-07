root <- Sys.getenv("STUDY_PROJECT")
source_csv <- file.path(root,'136_R2_outgoing_lipid_mediator_restyle_20261019/tables/01_all19_testable_outgoing_effects.csv')
out <- file.path(root,'169_R2_outgoing_lipid_radial_20261026')
suppressPackageStartupMessages({library(data.table);library(grid);library(systemfonts);library(jsonlite)})
stopifnot(file.exists(source_csv),capabilities('cairo'),any(system_fonts()$family=='Times New Roman'))
d <- fread(source_csv)
stopifnot(nrow(d)==19,all(d$status=='tested'),all(is.finite(d$beta)),all(abs(d$beta)<=1),
          !anyDuplicated(d[,.(pathway_name,partner)]))
recips <- c('R0','R1','R5','R6','R7','R8','Excitatory_neuron','Inhibitory_neuron',
            'Oligodendrocyte','OPC','Endothelial','Pericyte_VLMC')
stopifnot(setequal(d[pathway_name=='Cholesterol',partner],c(recips,'R2')),
          nrow(d[pathway_name!='Cholesterol'])==6)
for (mediator_name in c('2-AG','Prostaglandin','Testosterone'))
  stopifnot(setequal(d[pathway_name==mediator_name,partner],c('Excitatory_neuron','Inhibitory_neuron')))
stopifnot(d[pathway_name=='Cholesterol' & partner=='R7',beta]>0)
for (subdir in c('figures','tables','qa','scripts')) dir.create(file.path(out,subdir),recursive=TRUE,showWarnings=FALSE)
pdf_file <- file.path(out,'figures/01_R2_outgoing_lipid_mediator_radial.pdf')
if(file.exists(pdf_file)) stop('Output exists; preserve existing PDF and choose a new version.')
ink <- '#40545E'; lower <- '#88A9BE'; zero <- '#FAFAF8'; higher <- '#D2A187'
pal <- colorRampPalette(c(lower,zero,higher))(401)
edge_colour <- function(b) pal[1+round((b+1)*200)]
edge_width <- function(b) .65+3.4*abs(b)
nodes <- c(R0='#C7AAA0',R1='#D8BE9F',R2='#B4A7C2',R5='#A9BFC7',R6='#D8C9AE',
           R7='#AEB8D0',R8='#C4C9A5',Excitatory_neuron='#D3A5A2',Inhibitory_neuron='#ACBFAE',
           Oligodendrocyte='#AABBD0',OPC='#B7AAA2',Endothelial='#B5C7D0',Pericyte_VLMC='#B7A8BE')
short <- function(s) {
  v <- c(Excitatory_neuron='Exc. neuron',Inhibitory_neuron='Inh. neuron',Pericyte_VLMC='Pericyte / VLMC')
  if(s %in% names(v)) unname(v[s]) else s
}
W <- 210; H <- 165; audit <- list(); marks <- list(); nt <- 0L
grDevices::cairo_pdf(pdf_file,width=W/25.4,height=H/25.4,family='Times New Roman')
grid.newpage(); pushViewport(viewport(xscale=c(0,W),yscale=c(0,H),clip='off'))
tx <- function(s,x,y,size=10,face='plain',just='centre',col=ink) {
  nt <<- nt+1L
  g <- textGrob(s,unit(x,'native'),unit(y,'native'),just=c(just,'centre'),
                name=paste0('independent_text_',nt),gp=gpar(fontfamily='Times New Roman',
                fontsize=size,fontface=face,col=col,lineheight=1.05))
  w <- convertWidth(grobWidth(g),'mm',TRUE); h <- convertHeight(grobHeight(g),'mm',TRUE)
  left <- x-if(just=='centre')w/2 else if(just=='right')w else 0
  stopifnot(left>=1,left+w<=W-1,y-h/2>=1,y+h/2<=H-1)
  audit[[nt]] <<- data.table(label=s,left,right=left+w,bottom=y-h/2,top=y+h/2)
  grid.rect(unit(.2,'native'),unit(.2,'native'),width=unit(.01,'mm'),height=unit(.01,'mm'),gp=gpar(fill='white',col=NA))
  grid.draw(g)
}
circle <- function(x,y,r,fill,col='white',lwd=1) grid.circle(unit(x,'native'),unit(y,'native'),
                   r=unit(r,'mm'),gp=gpar(fill=fill,col=col,lwd=lwd))
path <- function(x,y,col,lwd,arrow=FALSE) grid.lines(unit(x,'native'),unit(y,'native'),
                   gp=gpar(col=col,lwd=lwd,lineend='round'),
                   arrow=if(arrow)grid::arrow(length=unit(2,'mm'),type='closed') else NULL)
record <- function(z) marks[[length(marks)+1L]] <<- data.table(pathway_name=z$pathway_name,
                   partner=z$partner,beta=z$beta,colour=edge_colour(z$beta),width=edge_width(z$beta))
edge <- function(z,x0,y0,x1,y1,start=7,end=3) {
  stopifnot(nrow(z)==1,is.finite(z$beta))
  v <- c(x1-x0,y1-y0); u <- v/sqrt(sum(v^2))
  path(c(x0+start*u[1],x1-end*u[1]),c(y0+start*u[2],y1-end*u[2]),
       edge_colour(z$beta),edge_width(z$beta),TRUE); record(z)
}
tx('R2 outgoing lipid-mediator RNA proxies',9,156,18,'bold','left')
tx('Epilepsy versus control | stage-adjusted animal/sample-level effects',9,147,10.5,just='left')
tx('Cholesterol-related',68,136,13,'bold')
cx <- 68; cy <- 83; radius <- 39
theta <- pi/2-(seq_along(recips)-1)*2*pi/length(recips)
tt <- seq(0,2*pi,length.out=240)
path(cx+radius*cos(tt),cy+radius*sin(tt),'#E5EAEA',.7)
for(i in seq_along(recips)) {
  r <- recips[i]; a <- theta[i]; x <- cx+radius*cos(a); y <- cy+radius*sin(a)
  z <- d[pathway_name=='Cholesterol' & partner==r]
  edge(z,cx,cy,x,y)
  circle(x,y,2.8,nodes[[r]])

  lx <- cx+(radius+5)*cos(a); ly <- cy+(radius+6)*sin(a)
  just <- if(cos(a)>.2)'left' else if(cos(a)< -.2)'right' else 'centre'
  tx(short(r),lx,ly,10.3,'bold',just)
}
circle(cx,cy,7.2,'#F4F1E8','#A89F87',1.5); tx('R2',cx,cy,17,'bold')
z <- d[pathway_name=='Cholesterol' & partner=='R2']
a <- seq(pi*.8,pi*2.65,length.out=100)
path(cx+4.8*cos(a),cy-10+3.4*sin(a),edge_colour(z$beta),edge_width(z$beta),TRUE)
record(z); tx('R2 self',cx,cy-17,8.5)
mini <- function(mediator,y) {
  xx <- 169; yy <- y-3
  tx(mediator,xx,y+17,11.5,'bold')
  path(xx+23*cos(tt),yy+11*sin(tt),'#E5EAEA',.7)
  for(j in 1:2) {
    recipient_name <- c('Excitatory_neuron','Inhibitory_neuron')[j]
    nx <- xx+c(-22,22)[j]; ny <- yy+4
    z <- d[pathway_name==mediator & partner==recipient_name]
    edge(z,xx,yy,nx,ny,start=5.5,end=2.7)
    circle(nx,ny,2.5,nodes[[recipient_name]])
    tx(if(j==1)'Exc.' else 'Inh.',nx,ny+7,9.5,'bold')
  }
  circle(xx,yy,5.6,'#F4F1E8','#A89F87',1.2); tx('R2',xx,yy,12,'bold')
}
mini('2-AG',116); mini('Prostaglandin',79); mini('Testosterone',42)
tx('Epilepsy - control (SD units)',67,25,10.2,'bold')
lx <- 17; rx <- 117; yy <- 19
for(i in 1:200)grid.rect(unit(lx+(i-.5)/200*(rx-lx),'native'),unit(yy,'native'),
  width=unit((rx-lx)/200+.015,'mm'),height=unit(3,'mm'),gp=gpar(fill=edge_colour(-1+(i-.5)/100),col=NA))
for(t in c(-1,-.5,0,.5,1))tx(sprintf('%.1f',t),lx+(t+1)/2*(rx-lx),13.7,9,'bold')
tx('Blue: lower | warm: higher',141,23,9,just='left')
tx('Line width: absolute effect',141,17,9,just='left')
tx('Arrows indicate sender-recipient RNA proxies, not measured lipid transfer or causal effects.',9,6,8.8,just='left')
popViewport(); dev.off()
a <- rbindlist(audit); m <- rbindlist(marks)
stopifnot(nrow(m)==19,!anyDuplicated(m[,.(pathway_name,partner)]))
original <- merge(m,d,by=c('pathway_name','partner'),suffixes=c('_drawn','_original'))
stopifnot(all(original$beta_drawn==original$beta_original))
fwrite(m,file.path(out,'tables/01_all19_drawn_edges.csv'))
fwrite(d,file.path(out,'tables/02_original_all19_effects.csv'))
fwrite(a,file.path(out,'qa/text_geometry.csv'))
overlap <- list()
for(i in seq_len(nrow(a)-1))for(j in (i+1):nrow(a)) {
  dx <- min(a$right[i],a$right[j])-max(a$left[i],a$left[j])
  dy <- min(a$top[i],a$top[j])-max(a$bottom[i],a$bottom[j])
  if(dx>.2 && dy>.2)overlap[[length(overlap)+1L]] <- c(a$label[i],a$label[j])
}
write_json(list(pdf=pdf_file,original_effects=19,drawn_effects=19,values_unchanged=TRUE,
  colour_limits=c(-1,1),width_definition='.65 + 3.4 * abs(beta)',statistics_displayed=FALSE,
  R2_self_loop=TRUE,text_overlaps=overlap,visual_review=FALSE,editor_import_verified=FALSE,
  output_storage='server_only',local_downloads=0),file.path(out,'qa/layout_audit.json'),pretty=TRUE,auto_unbox=TRUE)
if(length(overlap))stop('Text collisions detected; repair layout before delivery.')
cat('PDF generated; numeric and text-geometry checks passed. Visual and PDF-object QA still required.\n',pdf_file,'\n')
