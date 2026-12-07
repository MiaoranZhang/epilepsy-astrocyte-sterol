options(stringsAsFactors=FALSE);set.seed(100)
root<-Sys.getenv("STUDY_PROJECT")
src<-file.path(root,'120_R2_CellChat_incoming_outgoing_20261017')
out<-file.path(root,'148_R2_FGF_case_control_strength_20261019')
.libPaths(c(file.path(root,'60_full_CellChat_20261002/software/R_libs_4.4'),file.path(root,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(grid);library(systemfonts);library(jsonlite)})
stopifnot(capabilities('cairo'),any(system_fonts()$family=='Times New Roman'))
for(z in c('figures','tables','qa','metadata','scripts'))dir.create(file.path(out,z),recursive=TRUE,showWarnings=FALSE)
requested<-data.table(order=1:3,source='R2',ligand='Fgf1',receptor=c('Fgfr1','Fgfr2','Fgfr2'),
 target=c('Excitatory_neuron','Excitatory_neuron','Inhibitory_neuron'),interaction_name=c('FGF1_FGFR1','FGF1_FGFR2','FGF1_FGFR2'))
requested[,pair_id:=paste(source,target,interaction_name,sep='|')]
original<-fread(file.path(src,'tables/02_all_original_R2_incoming_outgoing_LR.csv'))
ed<-merge(requested,original,by=c('source','ligand','receptor','target','interaction_name'),all.x=TRUE)
stopifnot(nrow(ed)==6L,all(is.finite(ed$prob)),all(ed$prob>0))
lr<-dcast(ed,order+source+target+ligand+receptor+interaction_name+pair_id~condition,value.var='prob');setorder(lr,order)
pw<-fread(file.path(src,'tables/07_R2_pathway_by_partner.csv'))[direction=='Outgoing'&pathway_name=='FGF'&partner%in%requested$target]
stopifnot(nrow(pw)==4L)
path<-dcast(pw,partner+pathway_name~condition,value.var='weight')
path<-path[match(c('Excitatory_neuron','Inhibitory_neuron'),partner)]
for(z in list(lr,path))stopifnot(all(is.finite(z$control)&z$control>0),all(is.finite(z$epilepsy)&z$epilepsy>0))
for(n in c('lr','path')) {
 z<-get(n);z[,`:=`(delta=epilepsy-control,ratio=epilepsy/control,decrease_percent=100*(1-epilepsy/control))]
 assign(n,z)
}

fgf<-original[source=='R2'&pathway_name=='FGF'&target%in%requested$target]
recon<-fgf[,.(sum_LR=sum(prob),n_LR=.N),by=.(condition,target)]
check<-merge(recon,pw,by.x=c('condition','target'),by.y=c('condition','partner'))
stopifnot(nrow(check)==4L,max(abs(check$sum_LR-check$weight))<1e-12,all(check$n_LR.x==check$n_LR.y))

suppressPackageStartupMessages(library(CellChat))
netcheck<-list()
for(cond in c('control','epilepsy')) {
 cc<-readRDS(file.path(root,'73_CellChat_M0_M7_to_R2_20261006/objects',paste0('CellChat_',cond,'_complete.rds')))
 for(t in path$partner) {
  v<-cc@netP$prob['R2',t,'FGF'];stored<-pw[condition==cond&partner==t,weight]
  stopifnot(length(stored)==1L,abs(v-stored)<1e-12)
  netcheck[[length(netcheck)+1L]]<-data.table(condition=cond,target=t,CellChat_netP=v,table_strength=stored,PASS=TRUE)
 }
 rm(cc);gc(FALSE)
}
fwrite(ed,file.path(out,'tables/01_original_LR_network_values.csv'))
fwrite(lr,file.path(out,'tables/02_three_LR_case_control_differences.csv'))
fwrite(path,file.path(out,'tables/03_FGF_pathway_case_control_differences.csv'))
fwrite(fgf,file.path(out,'tables/04_all_constituent_FGF_edges.csv'))
fwrite(rbindlist(netcheck),file.path(out,'qa/01_original_netP_crosscheck.csv'))
fwrite(check,file.path(out,'qa/02_pathway_equals_constituent_sum.csv'))
models<-fread(file.path(src,'tables/11_all_protein_LR_animal_RNA_pair_models.csv'))[pair_id%in%requested$pair_id]
models<-models[match(requested$pair_id,pair_id)]
vals<-fread(file.path(src,'tables/12_animal_RNA_pair_score_source_data.csv'))[pair_id%in%requested$pair_id]
stopifnot(nrow(models)==3L,all(models$status_RNA=='Tested'),!anyDuplicated(vals[,.(unit_id,pair_id)]))
for(id in requested$pair_id) {
 s<-models[pair_id==id];v<-vals[pair_id==id]
 stopifnot(sum(v$condition=='control')==s$n_control,sum(v$condition=='epilepsy')==s$n_epilepsy,
  all(v$n_source>=10&v$n_target>=10),max(abs(v$pair_score-(v$ligand_value+v$receptor_value)/2))<1e-10)
 fit<-lm(pair_score~I(condition=='epilepsy')+factor(stage),data=v)
 stopifnot(abs(coef(fit)[2]-s$beta)<1e-10)
}
fwrite(models,file.path(out,'tables/05_existing_animal_RNA_pair_statistics.csv'))
fwrite(vals,file.path(out,'tables/06_animal_RNA_pair_plot_values.csv'))
write_json(list(question='Compare control and epilepsy FGF strength at pathway and individual LR levels.',
 archetype='two-panel quantitative grid',backend='R/grid',palette=list(control='#A3C5B7',epilepsy='#D5B276',cream='#FBF5E9'),
 main_metric='Original pooled CellChat network probability; pathway=sum of inferred constituent FGF LR probabilities; plot multiplies y by1000 for readable ticks.',
 uncertainty='No independent sample-level network estimates are available in this source; no network p/CI invented.',
 animal_panel='Existing independent-sample RNA pair proxy, not a CellChat probability. Original stage-adjusted HC3 p and full protein-pair-family q preserved.',
 selection='Exactly the requested3 LR edges and their2 recipient FGF totals; no significance selection.',
 dependence='Pathway total is derived from the same2 excitatory or1 inhibitory edges; it is not independent evidence.',
 export='Editable Times New Roman vector PDFs; server-only QA previews; no local result downloads.'),file.path(out,'metadata/figure_contract.json'),pretty=TRUE,auto_unbox=TRUE)

W<-210;ink<-'#354B53';muted<-'#7B8581';cream<-'#FBF5E9';control_col<-'#A3C5B7';case_col<-'#D5B276'
control_fill<-'#D6E7DF';case_fill<-'#F3E5C1';audit<-list();nt<-0L;current_fig<-''
tx<-function(s,x,y,size=10,face='plain',just='left',col=ink,name=NULL) {
 nt<<-nt+1L;if(is.null(name))name<-paste0('text_',nt)
 g<-textGrob(s,unit(x,'native'),unit(y,'native'),just=c(just,'centre'),gp=gpar(fontfamily='Times New Roman',fontsize=size,fontface=face,col=col))
 w<-convertWidth(grobWidth(g),'mm',TRUE);h<-convertHeight(grobHeight(g),'mm',TRUE)
 left<-x-if(just=='centre')w/2 else if(just=='right')w else 0
 stopifnot(left>=1,left+w<=W-1,y-h/2>=.3,y+h/2<=height_mm-.3)
 audit[[length(audit)+1L]]<<-data.table(figure=current_fig,name,label=s,left_mm=left,right_mm=left+w,bottom_mm=y-h/2,top_mm=y+h/2)
 grid.rect(unit(.4,'native'),unit(.4,'native'),width=unit(.02,'mm'),height=unit(.02,'mm'),gp=gpar(fill='white',col=NA));grid.draw(g)
}
ln<-function(x0,y0,x1,y1,col=ink,lwd=1,lty=1)grid.lines(unit(c(x0,x1),'native'),unit(c(y0,y1),'native'),gp=gpar(col=col,lwd=lwd,lty=lty,lineend='butt'))
rect<-function(x,y,w,h,fill,col=NA,lwd=.7)grid.rect(unit(x,'native'),unit(y,'native'),width=unit(w,'mm'),height=unit(h,'mm'),gp=gpar(fill=fill,col=col,lwd=lwd))
pair_label<-function(receptor,x,y,size=10) {
 tx('Fgf1',x-10.5,y,size,'bold.italic');tx('\u2192',x+0.5,y,size);tx(receptor,x+6,y,size,'bold.italic')
}
legend<-function(y) {
 rect(150,y,3,3,control_fill,control_col);tx('Control',154,y,9.5)
 rect(179,y,3,3,case_fill,case_col);tx('Epilepsy',183,y,9.5)
}
draw_main<-function() {
 grid.newpage();pushViewport(viewport(xscale=c(0,W),yscale=c(0,height_mm)))
 tx('R2 outgoing FGF signaling | case-control comparison',9,141,14.5,'bold')
 tx('Original pooled network strengths; each condition shown directly',9,133,9.6)
 legend(133)
 rect(47,123,75,7,cream,'#D1CABC');rect(150.5,123,101,7,cream,'#D1CABC')
 tx('a',12,123,10.5,'bold');tx('FGF pathway',47,123,11,'bold','centre')
 tx('b',103,123,10.5,'bold');tx('Individual ligand-receptor pairs',150.5,123,11,'bold','centre')
 ymap<-function(v)45+v/27*62
 for(block in 1:2) {
  left<-c(17,104)[block];right<-c(84,201)[block]
  ln(left,45,left,108,lwd=2.1);ln(left,45,right,45,lwd=2.1)
  for(v in seq(0,25,5)) {
   yy<-ymap(v);ln(left-1.3,yy,left,yy,lwd=1.7)
   tx(sprintf('%d',v),left-2,yy,8.5,'bold','right')
  }
  tx('Strength (x 10^-3)',left,112.5,9,'bold')
 }
 draw_bars<-function(z,x) {
  for(k in 1:2) {
   val<-c(z$control,z$epilepsy)[k]*1000;xx<-x+c(-4.4,4.4)[k]
   rect(xx,(45+ymap(val))/2,6.5,ymap(val)-45,c(control_fill,case_fill)[k],c(control_col,case_col)[k],1)
   tx(sprintf('%.2f',val),xx,ymap(val)+2.3,8.1,'bold','centre')
  }
  tx(sprintf('Ratio %.3f',z$ratio),x,34.5,8.6,'plain','centre')
  tx(sprintf('Delta %+.2f',z$delta*1000),x,29,8.6,'plain','centre')
  tx(sprintf('%.1f%% lower',z$decrease_percent),x,23.5,8.8,'bold','centre')
 }
 for(i in 1:2) {
  x<-c(35,69)[i];draw_bars(path[i],x)
  tx(c('Excitatory','Inhibitory')[i],x,41,9,'bold','centre')
 }
 for(i in 1:3) {
  x<-c(120,155,190)[i];draw_bars(lr[i],x)
  pair_label(lr$receptor[i],x-2,41,8.5)
  tx(c('Excitatory','Excitatory','Inhibitory')[i],x,17.8,8.3,'bold','centre')
 }
 tx('All recipients are neurons; ligand source = R2. Delta = epilepsy - control, in plotted units.',9,11.5,8.1)
 tx('Pooled networks: descriptive comparison without between-condition p values or confidence intervals.',9,6.5,8.1)
 tx('Pathway totals sum the same inferred FGF pairs; pathway and pair panels are not independent evidence.',9,2,7.9)
 popViewport()
}
draw_RNA<-function() {
 grid.newpage();pushViewport(viewport(xscale=c(0,W),yscale=c(0,height_mm)))
 tx('R2-to-neuron FGF pairs | animal RNA comparison',9,137,14,'bold')
 tx('Independent animal/sample scores; not CellChat network strength',9,129,9.8)
 legend(129)
 lo<-floor(min(vals$pair_score));hi<-ceiling(max(vals$pair_score));stopifnot(hi>lo)
 ymap<-function(v)38+(v-lo)/(hi-lo)*60
 for(i in 1:3) {
  left<-c(15,83,151)[i];right<-left+48;center<-(left+right)/2
  rect(center,117,53,8,cream,'#D1CABC');pair_label(lr$receptor[i],center-2,118,10)
  tx(c('Excitatory neurons','Excitatory neurons','Inhibitory neurons')[i],center,110,9,'bold','centre')
  s<-models[i]
  tx(sprintf('HC3 p = %.3f | q = %.3f',s$p_HC3,s$q_HC3_all_unique_protein_pairs),center,104.2,8.6,'plain','centre')
  ln(left,38,left,99,lwd=2);ln(left,38,right,38,lwd=2)
  ticks<-pretty(c(lo,hi),n=4);ticks<-ticks[ticks>=lo&ticks<=hi]
  for(v in ticks) {
   yy<-ymap(v);ln(left-1.2,yy,left,yy,lwd=1.6);tx(sprintf('%.0f',v),left-2,yy,8.5,'bold','right')
  }
  for(k in 1:2) {
   cond<-c('control','epilepsy')[k];v<-vals[pair_id==s$pair_id&condition==cond,pair_score]
   xx<-left+c(14,36)[k];b<-boxplot.stats(v,coef=1.5)$stats
   ln(xx,ymap(b[1]),xx,ymap(b[5]),col=muted,lwd=1)
   ln(xx-2,ymap(b[1]),xx+2,ymap(b[1]),col=muted,lwd=1);ln(xx-2,ymap(b[5]),xx+2,ymap(b[5]),col=muted,lwd=1)
   rect(xx,mean(ymap(b[c(2,4)])),11,ymap(b[4])-ymap(b[2]),c(control_fill,case_fill)[k],muted,1.1)
   ln(xx-5.5,ymap(b[3]),xx+5.5,ymap(b[3]),col=muted,lwd=1.9)
   grid.points(unit(xx+runif(length(v),-3,3),'native'),unit(ymap(v),'native'),pch=16,size=unit(1.4,'mm'),gp=gpar(col=adjustcolor(c(control_col,case_col)[k],alpha.f=.9)))
   tx(c('Control','Epilepsy')[k],xx,33.5,9,'bold','centre')
   tx(sprintf('n = %d',length(v)),xx,28.5,8.5,'plain','centre')
  }
 }
 tx('RNA pair score = mean of sender Fgf1 and recipient receptor log2(1 + CPM) values.',9,20,8.4)
 tx('Stage-adjusted disease effects; HC3 p and BH q over the original full protein-pair testing family.',9,14.5,8.3)
 tx('Boxes: median / IQR; whiskers: 1.5 IQR. All eligible independent samples shown; no paired-animal claim.',9,9,8.1)
 tx('These RNA scores corroborate expression patterns; their p values do not test pooled CellChat strengths.',9,3.5,8.1)
 popViewport()
}
export<-function(fun,stem,h) {
 current_fig<<-stem;height_mm<<-h
 cairo_pdf(file.path(out,'figures',paste0(stem,'.pdf')),width=W/25.4,height=h/25.4,family='Times New Roman',onefile=TRUE)
 fun();dev.off()
 g<-rbindlist(audit)[figure==stem];collisions<-list()
 for(i in seq_len(nrow(g)-1))for(j in (i+1):nrow(g)) {
  dx<-min(g$right_mm[i],g$right_mm[j])-max(g$left_mm[i],g$left_mm[j]);dy<-min(g$top_mm[i],g$top_mm[j])-max(g$bottom_mm[i],g$bottom_mm[j])
  if(dx>.15&&dy>.15)collisions[[length(collisions)+1L]]<-c(g$name[i],g$name[j])
 }
 fwrite(g,file.path(out,'qa',paste0(stem,'_text_geometry.csv')))
 write_json(collisions,file.path(out,'qa',paste0(stem,'_overlaps.json')),auto_unbox=TRUE,pretty=TRUE)
 stopifnot(length(collisions)==0)
 png(file.path(out,'qa',paste0(stem,'.png')),width=W/25.4,height=h/25.4,units='in',res=300,type='cairo-png',bg='white')
 fun();dev.off()
}
export(draw_main,'01_FGF_pathway_and_LR_case_control_strength',148)
export(draw_RNA,'02_three_FGF_pairs_animal_RNA_case_control',144)
writeLines(c('FGF通路强度及配体-受体case-control比较',
 '主图a展示R2发往两种神经元的整体FGF通路推断强度；b展示指定三条FGF1配体-受体连接。每个类别直接比较Control与Epilepsy。',
 '原始概率在绘图时统一乘1000方便阅读；Delta=病例减对照（乘1000后单位），Ratio=病例/对照，降低百分比=(1-Ratio)*100。',
 '原始netP数组、通路汇总表、所有组成配体-受体之和逐项相等已核验。兴奋性FGF含2条，抑制性FGF含1条，恰好是所选3条。',
 '通路合计和单配体-受体来自同一数据，不是独立验证；不存在其他已推断神经元FGF连接被遗漏。',
 '合并网络每个条件只有一个估计，不能把它们画成动物箱线图，也不能把条件内CellChat p当成组间差异p；主图不添加p、CI、显著性星号。',
 '另图展示既有31只原作者动物/样本的RNA配对评分（对照14、病例17），不是网络概率；保留原阶段校正HC3 p和原全配对家族BH q。',
 '三条动物RNA评分的下降方向一致，但均未达到名义p<0.05或FDR<0.05；不将组间网络下降约35%写成统计学显著下降。',
 '既有动物配对评分=(R2配体log2(1+CPM)+接收细胞受体log2(1+CPM))/2，非新通路总强度；不外推分泌量或受体活性。',
 '动物分组内的细胞数至少10，全部合格动物显示；每个tick与标签分别绘制；全文Times New Roman，基因斜体，图为可编辑矢量PDF。',
 '所有结果及内部R预览仅存服务器，不下载本地。通用SVG/TIFF规则被既有PDF-only规范覆盖；目标编辑器导入与人工目视未执行。'),file.path(out,'README_results_ZH.txt'),useBytes=TRUE)
file.copy(file.path(root,'7_09_R2_FGF_case_control_strength.R'),file.path(out,'scripts/7_09_R2_FGF_case_control_strength.R'),overwrite=TRUE)
write_json(list(status='R_PASS',pathway=path,LR=lr,animal_models=models[,.(pair_id,n_control,n_epilepsy,beta,p_HC3,q_HC3_all_unique_protein_pairs)],
 original_arrays_checked=TRUE,server_only=TRUE,local_downloads=0),file.path(out,'qa/R_analysis_QA.json'),auto_unbox=TRUE,pretty=TRUE,digits=12)
print(path);print(lr[,.(pair_id,control,epilepsy,delta,ratio,decrease_percent)])
cat('FGF_CASE_CONTROL_COMPARISON_COMPLETE\n')
