options(stringsAsFactors=FALSE)
root<-Sys.getenv("STUDY_PROJECT")
out<-file.path(root,'146_R2_CellChat_pooled_microglia_20261019')
suppressPackageStartupMessages({library(data.table);library(grid);library(systemfonts);library(jsonlite)})
stopifnot(any(system_fonts()$family=='Times New Roman'))
s<-readRDS(file.path(out,'objects/plot_summary.rds'));nodes<-s$nodes;net<-s$network[direction=='Outgoing'];wide<-s$comparison[direction=='Outgoing']
peer<-setdiff(nodes,'R2')
stopifnot('Microglia'%in%peer,!any(grepl('^M[0-9]$',peer)),nrow(net)==2*length(nodes))
pal<-c(R0='#C7AAA0',R1='#D8BE9F',R2='#B4A7C2',R3='#B3C3AC',R4='#C8B4C2',R5='#A9BFC7',R6='#D8C9AE',R7='#AEB8D0',R8='#C4C9A5',Microglia='#85A497',Excitatory_neuron='#D3A5A2',Inhibitory_neuron='#ACBFAE',Oligodendrocyte='#AABBD0',OPC='#B7AAA2',Endothelial='#B5C7D0',Pericyte_VLMC='#B7A8BE',Ependymal='#D4C39F')
labs<-setNames(nodes,nodes);labs[c('Excitatory_neuron','Inhibitory_neuron','Pericyte_VLMC')]<-c('Exc. neuron','Inh. neuron','Pericyte / VLMC')
ink<-'#40545E';muted<-'#78888B';C<-'#9BB6C5';E<-'#D5AA98';W<-210;audit<-list();nt<-0L;file_id<-''
start<-function(name,h){file_id<<-name;H<<-h;cairo_pdf(file.path(out,'figures',paste0(name,'.pdf')),width=W/25.4,height=h/25.4,family='Times New Roman',onefile=TRUE);grid.newpage();pushViewport(viewport(xscale=c(0,W),yscale=c(0,h),clip='off'))}
text<-function(label,x,y,size=10,face='plain',just='left',col=ink){
 nt<<-nt+1L;name<-paste0(file_id,'_text_',nt)
 g<-textGrob(label,unit(x,'native'),unit(y,'native'),just=c(just,'centre'),name=name,gp=gpar(fontfamily='Times New Roman',fontsize=size,fontface=face,col=col))
 ww<-convertWidth(grobWidth(g),'mm',TRUE);hh<-convertHeight(grobHeight(g),'mm',TRUE)
 le<-x-if(just=='centre')ww/2 else if(just=='right')ww else 0
 stopifnot(le>=2,le+ww<=208,y-hh/2>=.5,y+hh/2<=H-.5)
 audit[[nt]]<<-data.table(file=file_id,name,label,left_mm=le,right_mm=le+ww,bottom_mm=y-hh/2,top_mm=y+hh/2)
 grid.rect(unit(.5,'native'),unit(.5,'native'),width=unit(.04,'mm'),height=unit(.04,'mm'),gp=gpar(fill='white',col=NA));grid.draw(g)
}
line<-function(x0,y0,x1,y1,col=ink,lwd=1,lty=1,arrowhead=FALSE){grid.lines(unit(c(x0,x1),'native'),unit(c(y0,y1),'native'),arrow=if(arrowhead)arrow(length=unit(1.25,'mm'),type='closed')else NULL,gp=gpar(col=col,lwd=lwd,lty=lty,lineend='round'))}
dot<-function(x,y,r,fill,border='white',lwd=.6){grid.circle(unit(x,'native'),unit(y,'native'),r=unit(r,'mm'),gp=gpar(fill=fill,col=border,lwd=lwd))}
finish<-function(){popViewport();dev.off()}
fmt<-function(x,metric)if(metric=='count')format(round(x),trim=TRUE)else sprintf('%.2f',x)
start('01_R2_outgoing_Control_Epilepsy_pooled_microglia_circles',240)
text('R2 outgoing cell communication',9,231,17,'bold')
text('One curated Microglia population | 4 d / 3 w / 6 w pooled within condition',9,223,10)
theta<-pi/2-2*pi*(seq_along(peer)-1)/length(peer)
for(rr in 1:2){
 metric<-c('count','weight')[rr];cy<-c(172,74)[rr];lim<-max(net[[metric]])
 text(c('Number of inferred communication links','Summed communication strength')[rr],9,c(214,116)[rr],12.3,'bold')
 for(j in 1:2){
  cond<-c('control','epilepsy')[j];cx<-c(57,153)[j];z<-net[condition==cond]
  text(c('Control','Epilepsy')[j],cx,c(207,109)[rr],12,'bold','centre')
  for(k in seq_along(peer)){
   v<-z[partner==peer[k]][[metric]];stopifnot(length(v)==1,is.finite(v),v>=0)
   if(v>0)line(cx+7.2*cos(theta[k]),cy+7.2*sin(theta[k]),cx+21.2*cos(theta[k]),cy+21.2*sin(theta[k]),adjustcolor(pal[peer[k]],alpha.f=.95),.6+4.5*v/lim,arrowhead=TRUE)
  }
  for(k in seq_along(peer)){
   dot(cx+24*cos(theta[k]),cy+24*sin(theta[k]),if(peer[k]=='Microglia')2.45 else 1.9,pal[peer[k]])
   ju<-if(abs(cos(theta[k]))<.12)'centre'else if(cos(theta[k])>0)'left'else'right'
   text(labs[peer[k]],cx+29.5*cos(theta[k]),cy+29.5*sin(theta[k]),if(peer[k]=='Microglia')9.2 else 8.7,'bold',ju,col=if(peer[k]=='Microglia')'#567B6B'else ink)
  }
  dot(cx,cy,6.6,'#F4F0E7','#AAA18A',1.6);text('R2',cx,cy,15,'bold','centre')
  self<-z[partner=='R2'][[metric]]
  text(paste('Autocrine:',if(metric=='count')fmt(self,metric)else sprintf('%.3f',self)),cx,c(136,38)[rr],9.4,'plain','centre',muted)
 }
 vals<-if(metric=='count')round(c(.25,.5,1)*lim)else c(.25,.5,1)*lim
 for(k in 1:3){xp<-c(58,105,152)[k];yy<-c(128,30)[rr];line(xp-11,yy,xp-1,yy,'#91A4A0',.6+4.5*vals[k]/lim);text(fmt(vals[k],metric),xp+2,yy,9.2)}
}
text('Common edge-width scale across conditions; arrows point from R2 to the recipient.',9,20,9.1)
text('Counts: within-condition CellChat p < 0.05; strength: summed inferred probabilities.',9,14,9.1)
text('All retained cells; node sizes are fixed. Pooled networks describe trends, not animal-level differences.',9,8,8.9)
finish()

start('02_R2_outgoing_Control_Epilepsy_direct_comparison',190)
text('R2 outgoing | case-control comparison',9,181,17,'bold')
text('Same recipients and scales | signed change = epilepsy minus control',9,173,10)
text('Recipient',9,163,10.5,'bold');text('Inferred LR pairs',88,163,10.5,'bold','centre');text('Change',128,163,8.6,'bold','centre')
text('Summed strength',167,163,10.5,'bold','centre');text('Change',201,163,8.6,'bold','centre')
recipient_order<-c(peer,'R2');lim_count<-max(net$count)*1.04;lim_weight<-max(net$weight)*1.04
map<-function(v,metric)if(metric=='count')59+v/lim_count*59 else 143+v/lim_weight*47
for(i in seq_along(recipient_order)){
 p<-recipient_order[i];y<-154-(i-1)*6.2;z<-wide[partner==p]
 if(p=='Microglia')grid.rect(unit(105,'native'),unit(y,'native'),width=unit(194,'mm'),height=unit(5.8,'mm'),gp=gpar(fill='#EDF3EF',col=NA))
 if(p=='R2')line(9,y+3.1,205,y+3.1,'#DCE4E2',.8)
 text(if(p=='R2')'R2 (autocrine)'else labs[p],9,y,9.6,'bold',col=if(p=='Microglia')'#567B6B'else ink)
 for(metric in c('count','weight')){
  vc<-z[[paste0(metric,'_control')]];ve<-z[[paste0(metric,'_epilepsy')]]
  line(map(vc,metric),y,map(ve,metric),y,'#B9C3C4',1.3)
  dot(map(vc,metric),y,1.35,C);dot(map(ve,metric),y,1.35,E)
  delta<-ve-vc;text(if(metric=='count')sprintf('%+d',as.integer(delta))else sprintf('%+.2f',delta),if(metric=='count')128 else 201,y,8.8,'plain','centre')
 }
}
for(metric in c('count','weight')){
 lim<-if(metric=='count')lim_count else lim_weight;xp<-if(metric=='count')c(59,118)else c(143,190)
 line(xp[1],48,xp[2],48,ink,2)
 ticks<-pretty(c(0,lim),3);ticks<-ticks[ticks>=0&ticks<=lim]
 for(v in ticks){xx<-map(v,metric);line(xx,48,xx,46.6,ink,1.6);text(fmt(v,metric),xx,43.5,9.4,'bold','centre')}
}
dot(78,32,1.45,C);text('Control',82,32,10,'bold');dot(118,32,1.45,E);text('Epilepsy',122,32,10,'bold')
text('Positive change: higher in epilepsy; negative change: lower in epilepsy. All recipients retained.',9,21,9)
text('These are descriptive CellChat estimates; no case-control significance is assigned.',9,15,9)
text('No inferred LR edge is not equivalent to absent biochemical signaling or measured zero flux.',9,9,9)
finish()

a<-rbindlist(audit);fwrite(a,file.path(out,'qa/figure_text_geometry_mm.csv'))
coll<-list()
for(f in unique(a$file)){b<-a[file==f];for(i in seq_len(nrow(b)-1))for(j in (i+1):nrow(b)){
 dx<-min(b$right_mm[i],b$right_mm[j])-max(b$left_mm[i],b$left_mm[j]);dy<-min(b$top_mm[i],b$top_mm[j])-max(b$bottom_mm[i],b$bottom_mm[j])
 if(dx>.15&&dy>.15)coll[[length(coll)+1]]<-list(file=f,a=b$name[i],b=b$name[j],labels=c(b$label[i],b$label[j]))
}}
write_json(list(text_collisions=coll,all_text_bounds_pass=TRUE,manual_visual_review=FALSE,target_editor_import=FALSE,backend='R',export='Times New Roman, vector PDF only'),file.path(out,'qa/R_draw_QA.json'),auto_unbox=TRUE,pretty=TRUE)
if(length(coll))stop('Text overlaps require repair; inspect qa/R_draw_QA.json')
fwrite(net,file.path(out,'tables/10_circle_source_data.csv'))
recipient_index<-base::match(recipient_order,wide[['partner']])
stopifnot(!anyNA(recipient_index))
fwrite(wide[recipient_index],file.path(out,'tables/11_direct_comparison_source_data.csv'))
writeLines(c('The Microglia node pools curated M0-M4/M6 cells before inference; M5/M7 remain excluded for prior identity reasons.',
 'The original display used group-capped legacy networks. This version recomputes from all retained normalized cells and does not simply add subgroup edges; numbers can change for other recipients too.',
 'CellChatDB.mouse all annotation categories; truncatedMean trim 0.1, 100 permutations, min 10 cells; population.size FALSE.',
 'Outgoing arrows indicate R2 to recipient. Each row of circles uses a common absolute edge-width scale across conditions. Fixed node sizes do not encode abundance. R2 autocrine links are annotated separately.',
 'The companion comparison shows all recipient values with Control blue-gray and Epilepsy pale terracotta; changes are Epilepsy minus Control. It is descriptive, with no inferential case-control p values.',
 'CellChat within-condition cell permutation p values select inferred edges, not animal-level disease effects. The full database includes non-protein signaling annotations; neither counts nor summed probabilities are molecule flux or receptor activation.',
 'All data, figures, objects and QA stay on the server. No local preview downloaded. Text/font/vector and numerical QA do not constitute human visual review or editor import testing.'),file.path(out,'figure_legend_and_notes.txt'))
file.copy(file.path(root,'7_08_R2_CellChat_pooled_microglia_draw.R'),file.path(out,'scripts/7_08_R2_CellChat_pooled_microglia_draw.R'),overwrite=TRUE)
file.copy(file.path(root,'146_CellChat_scheduling.R'),file.path(out,'scripts/146_CellChat_scheduling.R'),overwrite=TRUE)
file.copy(file.path(root,'146_CellChat_scheduling_smoke.R'),file.path(out,'scripts/146_CellChat_scheduling_smoke.R'),overwrite=TRUE)
writeLines('The installed CellChat function is unchanged except application scheduling: initial cell-permutation mean calculations use future_sapply; tiny per-LR bootstrap probability calculations use base sapply to avoid repeated process forks. A real-data equivalence test gave identical probabilities and p values. All full-data statistical parameters and 100 cell permutations are unchanged.',file.path(out,'qa/execution_scheduling_note.txt'))
cat('DRAW_COMPLETE\n');print(wide[partner=='Microglia'])
