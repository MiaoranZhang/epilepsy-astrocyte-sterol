options(stringsAsFactors=FALSE,warn=1)
project<-Sys.getenv("STUDY_PROJECT")
src<-file.path(project,'103_KEGG3_all26_related_modules_20261014')
out<-file.path(project,'104_KEGG3_combined_grouped_forest_20261014')
for(z in c('figures','tables','qa','logs'))dir.create(file.path(out,z),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(dirname(project),'envs/R-4.4-library'),file.path(project,'12_mouse_snRNA_core_20260919/software/R_libs_4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(grid)})
stopifnot(capabilities('cairo'),any(systemfonts::system_fonts()$family=='Times New Roman'))
input<-file.path(src,'tables/03_forest_statistics_unchanged_p_q.csv')
d<-fread(input)
paths<-c('mmu01040','mmu00100','mmu00900')
models<-c('pooled_Welch','stage_adjusted','author_batch_plus_complexity')
stopifnot(nrow(d)==30,!anyNA(d$effect),!anyNA(d$CI_low),!anyNA(d$p),!anyNA(d$q),!anyDuplicated(d[,.(pathway,module,model)]))
for(p in paths)stopifnot(all(d[pathway==p,.N,by=model]$N==if(p=='mmu00900')2 else 4))
fwrite(d,file.path(out,'tables/01_unchanged_statistics_source.csv'))
fwrite(data.table(file=input,md5=unname(tools::md5sum(input))),file.path(out,'tables/02_source_checksum.csv'))
page_w<-8.27*72;page_h<-8.27*72
left<-24;right<-18;label_w<-175;col_w<-(page_w-left-right-label_w)/3
xlim<-c(-.0305,.0105);breaks<-c(-.03,-.01,.01)
stopifnot(all(d$CI_low>xlim[1]),all(d$CI_high<xlim[2]))
cols<-left+label_w+(0:2)*col_w
bar_left<-cols+5;bar_right<-cols+77;stat_x<-cols+83
support_pal<-c('FDR-supported'='#D42522','Nominal / borderline'='#D5A72D','Not FDR-supported'='#8F969C')
short_labels<-c(D04='FA elongation',D05='FA desaturation',D08='Peroxisomal FA oxidation',
 D09='Cholesterol/sterol synthesis',D21='Cholesterol esterification',D22='Cholesteryl ester hydrolysis',D26='Mevalonate precursor synthesis')
section_titles<-c(mmu01040='A   mmu01040 | Unsaturated fatty acid biosynthesis',
 mmu00100='B   mmu00100 | Steroid biosynthesis',mmu00900='C   mmu00900 | Terpenoid backbone biosynthesis')
fmt<-function(x)if(x<.001)formatC(x,format='e',digits=1)else formatC(x,format='f',digits=4)

txt<-function(label,x,y,size=9,face='plain',colour='#222222',just='left',name=NULL){
 grid.text(label,x=unit(x,'pt'),y=unit(page_h-y,'pt'),just=just,
 gp=gpar(fontfamily='Times New Roman',fontsize=size,fontface=face,col=colour),name=name)
}
line<-function(x1,y1,x2,y2,colour='#222222',lwd=.7,lty=1){
 grid.lines(x=unit(c(x1,x2),'pt'),y=unit(page_h-c(y1,y2),'pt'),gp=gpar(col=colour,lwd=lwd,lty=lty))
}
rect<-function(x,y,w,h,fill){
 grid.rect(x=unit(x,'pt'),y=unit(page_h-y,'pt'),width=unit(w,'pt'),height=unit(h,'pt'),just=c('left','top'),gp=gpar(fill=fill,col=NA))
}
point<-function(x,y,colour,pch=16){grid.points(x=unit(x,'pt'),y=unit(page_h-y,'pt'),pch=pch,size=unit(2.1,'mm'),gp=gpar(col=colour,fill=colour))}
xpos<-function(value,k)bar_left[k]+(value-xlim[1])/diff(xlim)*(bar_right[k]-bar_left[k])
pdf<-file.path(out,'figures/01_KEGG3_all26_modules_combined_forest.pdf')
cairo_pdf(pdf,width=8.27,height=8.27,family='Times New Roman')
grid.newpage()
txt('Lipid pathways and related directional modules',left,21,size=16,face='bold')
txt('Pooled case-control | Control n = 19; Epilepsy n = 21 | Animal mean UCell',left,43,size=10.5,colour='#4F5D5D')
headers<-c('Raw pooled\nWelch','Stage-adjusted','Author batch +\nRNA complexity')
for(k in 1:3){
 txt(headers[k],cols[k]+col_w/2,65,size=10.5,face='bold',just='centre')
 txt('Effect (95% CI)',(bar_left[k]+bar_right[k])/2,85,size=8.2,face='bold',just='centre')
 txt('p / q',stat_x[k]+15,85,size=8.2,face='bold',just='centre')
}
txt('Pathway / module',left,85,size=10.5,face='bold')
for(x in cols[-1]-2)line(x,55,x,488,colour='#D9DEDE',lwd=.6)
cursor<-94;positions<-list()
for(pth in paths){
 u<-d[pathway==pth&model==models[1]]
 rect(left,cursor,page_w-left-right,19,'#E7EEEE')
 txt(section_titles[pth],left+6,cursor+9.5,size=11,face='bold',colour='#294548')
 cursor<-cursor+32
 top_y<-cursor-12;bottom_y<-cursor+(nrow(u)-1)*25+12
 rect(left,cursor-11,page_w-left-right,22,'#F4F5F4')
 for(k in 1:3)line(xpos(0,k),top_y,xpos(0,k),bottom_y,colour='#B0B7B7',lwd=.7,lty=2)
 for(j in seq_len(nrow(u))){
  y<-cursor+(j-1)*25;s<-u[j];mod<-s$module;is_full<-s$level=='Full KEGG'
  main<-if(is_full)'Full KEGG pathway'else paste0(substr(mod,1,3),' | ',short_labels[substr(mod,1,3)])
  detail<-if(s$relation=='Partial overlap')paste0('Partial: ',s$n_shared,'/',s$n_genes,' genes | BH',s$q_family_n)else paste0(s$n_genes,' genes | BH',s$q_family_n)
  txt(main,left+5,y-4,size=9.3,face='bold')
  txt(detail,left+5,y+7.5,size=8,colour='#657071')
  for(k in 1:3){
   r<-d[pathway==pth&module==mod&model==models[k]];stopifnot(nrow(r)==1)
   colour<-support_pal[r$support]
   lo<-xpos(r$CI_low,k);hi<-xpos(r$CI_high,k);at<-xpos(r$effect,k)
   line(lo,y,hi,y,colour=colour,lwd=1.25)
   line(lo,y-2,lo,y+2,colour=colour,lwd=1.1);line(hi,y-2,hi,y+2,colour=colour,lwd=1.1)
   point(at,y,colour,if(r$relation=='Partial overlap')17 else 16)
   txt(paste0('p=',fmt(r$p)),stat_x[k],y-4,size=7.9)
   txt(paste0('q=',fmt(r$q)),stat_x[k],y+7,size=7.9,colour='#596364')
   positions[[length(positions)+1]]<-data.table(pathway=pth,module=mod,model=models[k],y_pt=y,x_effect_pt=at,x_CI_low_pt=lo,x_CI_high_pt=hi,colour=colour)
  }
 }
 cursor<-cursor+nrow(u)*25+11
}
stopifnot(cursor==473)
for(k in 1:3){
 line(bar_left[k],486,bar_right[k],486,lwd=1.5)
 for(j in seq_along(breaks)){
  x<-xpos(breaks[j],k);line(x,486,x,490,lwd=1.2)
  txt(sprintf('%.2f',breaks[j]),x,500,size=8.5,face='bold',just='centre',name=paste0('model_',k,'_tick_',j))
 }
}
txt('Epilepsy - control difference in animal mean UCell',(left+page_w-right)/2,518,size=11,face='bold',just='centre')
legend_x<-c(left+4,left+137,left+352)
legend_label<-c('q < 0.05','p < 0.05; 0.05 <= q < 0.10','Not FDR-supported')
for(j in 1:3){point(legend_x[j],542,support_pal[j]);txt(legend_label[j],legend_x[j]+9,542,size=9)}
point(left+4,561,'#657071',17)
txt('Partial overlap: original whole-module score retained; not a complete parent-pathway submodule.',left+13,561,size=8.5,colour='#596364')
txt('Ordinary 95% CI; no changes to effects, p or q. Parent: BH10; original modules: BH20 primary / BH5 secondary.',left,579,size=8.3,colour='#596364')
txt('All eligible astrocytes except R9. Shared genes do not constitute independent validation.',left,591,size=8.3,colour='#596364')
dev.off()
fwrite(rbindlist(positions),file.path(out,'qa/01_vector_mark_coordinate_audit.csv'))
stopifnot(isTRUE(all.equal(as.data.frame(d),as.data.frame(fread(input)),check.attributes=FALSE,tolerance=0)))
writeLines(c('# 合并森林图说明',
 '纯排版修改，所有30个效应及p/q直接复用103目录，未重算统计、未添加或删除模块。',
 '一页近正方形，8.27 x 8.27英寸，三通路分区纵向排列，三模型横向比较；共享单套模块名称及图例。',
 '保留3条完整通路和7个原有模块。部分共享D08(4/6)、D22(1/2)用三角形表示，其分数仍来自完整原模块。',
 '各模型使用同一横坐标范围-0.0305至0.0105，CI全部包含；共30组p/q标注均保留。',
 '母通路原BH10，模块原BH20 primary/BH5 secondary，未缩小家族。红q<0.05；黄p<0.05且0.05<=q<0.10；其余灰。',
 'R/grid/Cairo生成一页PDF，Times New Roman活文字、矢量CI及点；每个刻度独立textGrob。',
 '用户PDF/TNR要求覆盖generic Nature SVG/TIFF/Arial默认。所有PDF/表格/日志仅服务器。',
 '结构/几何QA仅检查字体、图像对象、完整性、文字边界和重叠；不宣称目标编辑器导入测试或目视审查。'),file.path(out,'README_ZH.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'logs/sessionInfo.txt'))
writeLines('Render complete; PDF QA pending.',file.path(out,'RENDER_COMPLETE.txt'))
cat(pdf,'\n')
