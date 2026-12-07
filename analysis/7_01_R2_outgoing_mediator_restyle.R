options(stringsAsFactors=FALSE)
root<-Sys.getenv("STUDY_PROJECT")
src<-file.path(root,'135_R2_lipid_communication_audit_20261018')
out<-file.path(root,'136_R2_outgoing_lipid_mediator_restyle_20261019')
for(k in c('figures','tables','qa','scripts','logs'))dir.create(file.path(out,k),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(root,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(grid);library(systemfonts)})
stopifnot(any(system_fonts()$family=='Times New Roman'))
o<-readRDS(file.path(src,'objects/lipid_communication_audit.rds'))
original<-as.data.table(copy(o$pathmodels))[annotation=='Non-protein Signaling'&direction=='Outgoing']
d<-copy(original[status=='tested'])
stopifnot(nrow(original)==33,nrow(d)==19,all(is.finite(d$beta)),sum(d$p<.05)==2)
d[,focus:=p<.05]
d[,section:=ifelse(focus,'Nominal differences (raw p < 0.05)',ifelse(pathway_name=='Cholesterol','Cholesterol-related proxies','Other tested proxies'))]
d[,section_order:=match(section,c('Nominal differences (raw p < 0.05)','Cholesterol-related proxies','Other tested proxies'))]
setorder(d,section_order,p,partner)
d[,display_order:=.I]
fwrite(d,file.path(out,'tables/01_all19_testable_outgoing_effects.csv'),na='NA')
fwrite(original[status!='tested'],file.path(out,'tables/02_not_testable_removed_from_display.csv'),na='NA')
v<-as.data.table(copy(o$pathvalues))[direction=='Outgoing']
focus<-copy(d[focus==TRUE]);setorder(focus,pathway_name)
animals<-merge(v,focus[,.(pathway_name,direction,partner,expected_beta=beta,expected_p=p,expected_q=q_BH)],by=c('pathway_name','direction','partner'))
stopifnot(nrow(animals)==62,uniqueN(animals$unit_id)==31)
for(i in seq_len(nrow(focus))){
 z<-focus[i];a<-copy(animals[pathway_name==z$pathway_name&partner==z$partner]);a[,`:=`(disease=as.numeric(condition=='epilepsy'),stage=factor(stage,c('4d','3w','6w')),y=as.numeric(scale(pair_score)))]
 m<-lm(y~disease+stage,a);p<-summary(m)$coefficients['disease','Pr(>|t|)'];b<-unname(coef(m)['disease'])
 stopifnot(abs(p-z$p)<1e-10,abs(b-z$beta)<1e-10)
}
fwrite(animals,file.path(out,'tables/03_highlight_all62_animal_values.csv'),na='NA')
ink<-'#334B55';muted<-'#93A4AD';accent<-'#B67E6C';pale<-'#FAF2EC'
pal<-c(control='#7496AB',epilepsy='#CD9E83')
short<-function(x){r<-c(Excitatory_neuron='Exc. neuron',Inhibitory_neuron='Inh. neuron',Oligodendrocyte='Oligodendrocyte',Pericyte_VLMC='Pericyte/VLMC');ifelse(x%in%names(r),r[x],x)}
fmtp<-function(x)ifelse(x<.001,formatC(x,format='e',digits=1),sprintf('%.3f',x))
audit<-list();dots<-list();forestmarks<-list();current<-'';i_text<-0L
tx<-function(s,x,y,size=9,face='plain',just='centre',col=ink,rot=0){
 i_text<<-i_text+1L
 g<-textGrob(s,x,y,just=just,rot=rot,gp=gpar(fontfamily='Times New Roman',fontface=face,fontsize=size,col=col),name=paste0('live_text_',i_text))
 w<-convertWidth(grobWidth(g),'npc',TRUE);h<-convertHeight(grobHeight(g),'npc',TRUE);shift<-if(just=='left')0 else if(just=='right')1 else .5
 audit[[length(audit)+1L]]<<-data.table(file=current,text=s,x,y,left=if(rot==0)x-shift*w else NA_real_,right=if(rot==0)x+(1-shift)*w else NA_real_,height=h,rotation=rot,size)

 grid.rect(.002,.002,width=.0005,height=.0005,gp=gpar(fill='white',col=NA));grid.draw(g)
}
ln<-function(x,y,col=ink,lwd=1,lty=1)grid.lines(x,y,gp=gpar(col=col,lwd=lwd,lty=lty,lineend='round'))
openpdf<-function(name,h){current<<-name;cairo_pdf(file.path(out,'figures',name),width=210/25.4,height=h/25.4,family='Times New Roman',onefile=TRUE);grid.newpage()}

openpdf('01_R2_outgoing_lipid_mediator_all_testable_forest.pdf',210)
tx('R2 outgoing lipid-mediator RNA proxies',.04,.962,15,'bold','left')
tx('All testable contacts | pooled 4 d / 3 w / 6 w | stage-adjusted disease effects',.04,.925,9,just='left')
tx('Terracotta highlights raw p < 0.05; original BH q values are retained.',.04,.897,8.5,just='left')
left<-.39;right<-.685;axisy<-.177;top<-.846
xlim<-range(c(d$ci_low,d$ci_high,0));xlim<-c(floor((xlim[1]-.1)*2)/2,ceiling((xlim[2]+.1)*2)/2)
xmap<-function(x)left+(x-xlim[1])/diff(xlim)*(right-left)
tx('Mediator / recipient',.04,.867,9.3,'bold','left');tx('Effect [95% CI]',mean(c(left,right)),.867,9.3,'bold')
tx('n C / E',.75,.867,9.3,'bold');tx('Raw p',.837,.867,9.3,'bold');tx('BH q',.937,.867,9.3,'bold')
ln(rep(xmap(0),2),c(axisy,top-.012),col='#BCC7CB',lwd=1,lty=2)
y<-top;step<-.0285
for(sec in unique(d$section)){
 grid.rect(.5,y,width=.925,height=step*.78,gp=gpar(fill=if(grepl('Nominal',sec))'#F3E4D9'else'#EDF1F1',col=NA))
 tx(sec,.048,y,9.2,'bold','left');y<-y-step
 rows<-d[section==sec]
 for(j in seq_len(nrow(rows))){
  a<-rows[j];co<-if(a$focus)accent else muted
  if(a$focus)grid.rect(.5,y,width=.925,height=step*.90,gp=gpar(fill=pale,col=NA))
  label<-if(a$pathway_name=='Cholesterol')paste0('R2 -> ',short(a$partner))else paste0(a$pathway_name,' -> ',short(a$partner))
  tx(label,.05,y,9.1,if(a$focus)'bold'else'plain','left',col=if(a$focus)accent else ink)
  ln(xmap(c(a$ci_low,a$ci_high)),c(y,y),col=co,lwd=1.5)
  for(xx in c(a$ci_low,a$ci_high))ln(rep(xmap(xx),2),y+c(-.0042,.0042),col=co,lwd=1.2)
  grid.circle(xmap(a$beta),y,r=unit(if(a$focus)1.5 else 1.1,'mm'),gp=gpar(fill=co,col='white',lwd=.55))
  tx(paste(a$n_control,a$n_epilepsy,sep=' / '),.75,y,8.6)
  tx(fmtp(a$p),.837,y,9.1,if(a$focus)'bold'else'plain',col=if(a$focus)accent else ink)
  tx(fmtp(a$q_BH),.937,y,8.8)
  forestmarks[[length(forestmarks)+1L]]<-data.table(pathway_name=a$pathway_name,partner=a$partner,beta=a$beta,ci_low=a$ci_low,ci_high=a$ci_high,p=a$p,q_BH=a$q_BH,x=xmap(a$beta),lo_x=xmap(a$ci_low),hi_x=xmap(a$ci_high),y,focus=a$focus)
  y<-y-step
 }
}
stopifnot(y>axisy)
ln(c(left,right),rep(axisy,2),lwd=2.3)
ticks<-pretty(xlim,n=4);ticks<-ticks[ticks>=xlim[1]&ticks<=xlim[2]]
for(t in ticks){ln(rep(xmap(t),2),c(axisy,axisy-.007),lwd=1.8);tx(sprintf('%.1f',t),xmap(t),axisy-.024,9,'bold')}
tx('Epilepsy - control (SD units)',mean(c(left,right)),.113,10,'bold')
tx('Points: standardized effects; bars: model-based 95% CI. n C / E: control / epilepsy animals.',.04,.070,8,just='left')
tx('q: unchanged BH adjustment across 27 unique non-protein proxy endpoints; none q < 0.05.',.04,.045,8,just='left')
tx('RNA proxies do not measure metabolite release, receptor activation or downstream lipid flux.',.04,.021,8,just='left')
dev.off()

openpdf('02_R2_outgoing_nominal_differences_animal_boxplots.pdf',170)
tx('Selected outgoing RNA-proxy differences',.04,.956,15,'bold','left')
tx('Post-hoc focus: raw p < 0.05 | same 31 animal/sample units | stage-adjusted model',.04,.915,9,just='left')
for(i in seq_len(nrow(focus))){
 z<-focus[i];a<-animals[pathway_name==z$pathway_name&partner==z$partner]
 left<-c(.115,.605)[i];right<-c(.445,.935)[i];bottom<-.245;top<-.685
 tx(letters[i],left-.062,.838,12,'bold','left')
 tx(paste0(z$pathway_name,'-related proxy'),mean(c(left,right)),.838,12,'bold')
 tx(paste0('R2 -> ',if(z$partner=='Inhibitory_neuron')'inhibitory neuron'else'excitatory neuron'),mean(c(left,right)),.797,10)
 tx(sprintf('p = %.3f | BH q = %.3f',z$p,z$q_BH),mean(c(left,right)),.750,10,'bold',col=accent)
 yr<-range(a$pair_score);pad<-max(.12,diff(yr)*.16);yr<-yr+c(-pad,pad)
 ym<-function(v)bottom+(v-yr[1])/diff(yr)*(top-bottom)
 for(g in c('control','epilepsy')){
  aa<-a[condition==g][order(unit_id)];x<-left+if(g=='control').26*(right-left)else .78*(right-left)
  bs<-boxplot.stats(aa$pair_score,coef=1.5)$stats;bw<-(right-left)*.29
  ln(c(x,x),ym(c(bs[1],bs[5])),lwd=1.2)
  for(t in bs[c(1,5)])ln(x+c(-.22,.22)*bw,rep(ym(t),2),lwd=1.3)
  grid.rect(x,mean(ym(bs[c(2,4)])),width=bw,height=diff(ym(bs[c(2,4)])),gp=gpar(fill=adjustcolor(pal[g],alpha.f=.42),col=ink,lwd=1.5))
  ln(x+c(-.5,.5)*bw,rep(ym(bs[3]),2),lwd=2.1)
  xx<-x+sin(seq_len(nrow(aa))*2.39996323)*bw*.36
  for(k in seq_len(nrow(aa)))grid.circle(xx[k],ym(aa$pair_score[k]),r=unit(1.02,'mm'),gp=gpar(fill=pal[g],col='white',lwd=.45))
  dots[[length(dots)+1L]]<-data.table(panel=letters[i],pathway_name=z$pathway_name,partner=z$partner,unit_id=aa$unit_id,condition=g,stage=aa$stage,raw_index=aa$pair_score,x=xx,y=ym(aa$pair_score),fill=pal[g])
  ln(c(x,x),c(bottom,bottom-.009),lwd=1.7)
  tx(if(g=='control')'Control'else'Epilepsy',x,bottom-.038,10,'bold')
  tx(paste0('n = ',nrow(aa)),x,bottom-.074,9)
 }
 ln(c(left,left,right),c(top,bottom,bottom),lwd=2.2)
 for(t in pretty(yr,n=4)){if(t>yr[1]&&t<yr[2]){ln(c(left-.008,left),rep(ym(t),2),lwd=1.7);tx(format(t,trim=TRUE,digits=3),left-.015,ym(t),9,'bold','right')}}
 tx('Mean log2(1 + CPM)',left-.079,mean(c(top,bottom)),9.3,'bold',rot=90)
}
tx('Each dot is one animal/sample. Boxes: median and IQR; whiskers: 1.5 x IQR.',.04,.105,8.1,just='left')
tx('Raw RNA indices are shown; p values are from the original stage-adjusted model.',.04,.073,8.1,just='left')
tx('These are enzyme/receptor RNA proxies, not measured 2-AG or testosterone concentrations.',.04,.040,8.1,just='left')
dev.off()
fwrite(rbindlist(audit),file.path(out,'qa/text_geometry.csv'))
fwrite(rbindlist(dots),file.path(out,'qa/all62_drawn_animal_points.csv'))
fwrite(rbindlist(forestmarks),file.path(out,'qa/all19_drawn_forest_estimates.csv'))
writeLines(c('图形修订与解释','',
 '只改变展示，不改变原始模型、样本、p值、HC3 p值或BH q值。',
 '原图33项已推断的发出联系中，19项可以检验，14项因原分析覆盖/重复数等不足不进入新图；完整移除清单见表02。原先无推断联系的空白格不再画出。',
 '图1保留全部19项可检验结果，而不是只保留阳性结果。按原始p<0.05将两项探索性差异置顶并着色；胆固醇相关13项全部保留。',
 '图2选取两项原始p<0.05的联系，展示每项14只对照、17只病例的所有动物RNA指数；这是事后聚焦，不是独立验证。',
 '2-AG相关R2→抑制性神经元RNA指数下降：p=0.02894797，q=0.3907976。',
 '睾酮相关R2→兴奋性神经元RNA指数下降：p=0.01484882，q=0.3907976。',
 '13项胆固醇相关发出RNA代理中没有一项达到原始p<0.05；这些指标共享R2中的酶表达，不应视为13次独立验证。',
 '所有非蛋白代理中没有BH q<0.05，未在筛选后的两项内重新校正，也未更改阈值使其变成校正后阳性。',
 '建议结果表述：合并时期、校正时期后，R2发出的部分脂质相关酶–受体RNA代理指数出现名义下降，其中涉及2-AG和睾酮相关代理；胆固醇相关代理尚无明确组间差异证据。',
 '不能据此写成：R2胆固醇合成下降导致下游神经元脂质代谢受损。当前未检验来源胆固醇合成与接收细胞脂质程序的因果联系，也未测量分泌、转运或代谢流。',
 '本文使用现有数据库的酶–受体代理；睾酮相关代理尤其不能等同于R2合成或释放睾酮的实验证据。',
 '全部文件只保存到服务器。未下载预览、PDF或统计表到本地；自动结构和布局检查不等于人工视觉审阅或目标编辑器导入验证。'),file.path(out,'图注与结果解释.txt'),useBytes=TRUE)
file.copy(file.path(root,'7_01_R2_outgoing_mediator_restyle.R'),file.path(out,'scripts'),overwrite=TRUE)
message('COMPLETE: 19 testable estimates, 14 display exclusions, 62 animal points; original statistics unchanged')
