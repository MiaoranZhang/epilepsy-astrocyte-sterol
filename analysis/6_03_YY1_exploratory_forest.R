options(stringsAsFactors=FALSE)
root <- Sys.getenv("STUDY_PROJECT")
.libPaths(c(file.path(root,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(grid);library(systemfonts)})
out <- file.path(root,'134_YY1_exploratory_rawP_display_20261018')
for(s in c('figures','tables','scripts','qa'))dir.create(file.path(out,s),recursive=TRUE,showWarnings=FALSE)
d <- fread(file.path(root,'132_YY1_neuron_and_R2_evidence_20261018/tables/06_original_YY1_all_outcomes_with_full_family_FDR.csv'))
eps <- c('Doro_full_SREBF2','Doro_full_SREBF1','SCENIC_SREBF2_non_synthesis_non_Doro1',
 'D09_Cholesterol_sterol_synthesis','D26_Mevalonate_precursor_synthesis','SREBF2_mRNA','SREBF1_mRNA')
labs <- c('SREBF2 RNA footprint','SREBF1 RNA footprint','Non-overlap SCENIC-target score',
 'D09 sterol synthesis UCell','D26 mevalonate UCell','SREBF2 mRNA','SREBF1 mRNA')
d <- d[match(eps,endpoint)]
stopifnot(nrow(d)==7,all(d$n==31),all(d$source=='YY1'),any(system_fonts()$family=='Times New Roman'))
d[,display_category:=fcase(p<.05,'nominal_p_below_0.05',p<.1,'suggestive_0.05_to_0.10',default='p_at_least_0.10')]
d[,category_note:=fcase(p<.05,'Exploratory nominal association; not screen-wide FDR supported.',
 p<.1,'Suggestive only; not statistically significant at p<0.05.',default='No nominal p<0.05 support.')]
d[,display_label:=labs]
d[,analysis_note:='Unchanged z(outcome) ~ z(YY1 footprint) + stage + condition + R2 RNA complexity. Raw p display is post hoc exploratory.']
stopifnot(sum(d$p<.05)==2,sum(d$p>=.05&d$p<.1)==2,sum(d$p>=.1)==3,all(d$q_BH>.05))
fwrite(d,file.path(out,'tables/01_all_seven_unchanged_statistics_and_exploratory_labels.csv'))
sens <- fread(file.path(root,'132_YY1_neuron_and_R2_evidence_20261018/tables/09_YY1_all_outcome_model_sensitivity.csv'))
fwrite(sens,file.path(out,'tables/02_existing_model_sensitivities_not_used_to_select_p.csv'))

ink <- '#344C56';colors <- c(nominal_p_below_0.05='#759E94',suggestive_0.05_to_0.10='#D5B36E',p_at_least_0.10='#A8B4BA')
audit <- list();pts <- list();idx <- 0L
tx <- function(s,x,y,size=10,face='plain',just='centre',rot=0,col=ink) {
 idx <<- idx+1L;g <- textGrob(s,x,y,just=just,rot=rot,name=paste0('independent_label_',idx),
 gp=gpar(fontfamily='Times New Roman',fontsize=size,fontface=face,col=col))
 w <- convertWidth(grobWidth(g),'npc',TRUE);h <- convertHeight(grobHeight(g),'npc',TRUE)
 sh <- if(just=='left')0 else if(just=='right')1 else .5
 audit[[length(audit)+1L]] <<- data.table(text=s,left=x-sh*w,right=x+(1-sh)*w,y,height=h,rotation=rot,size)
 grid.rect(x+if(rot==0)(.5-sh)*w else 0,y,w+.0005,h+.0005,gp=gpar(fill='white',col=NA));grid.draw(g)
}
ln <- function(x,y,col=ink,lwd=1,lty=1)grid.lines(x,y,gp=gpar(col=col,lwd=lwd,lty=lty))
circle <- function(x,y,col,r=1.6)grid.circle(x,y,r=unit(r,'mm'),gp=gpar(fill=col,col='white',lwd=.7))
fname <- '01_R2_YY1_exploratory_rawP_forest.pdf'
cairo_pdf(file.path(out,'figures',fname),width=210/25.4,height=165/25.4,family='Times New Roman');grid.newpage()
tx('R2 YY1 | exploratory downstream associations',.045,.963,16,'bold',just='left')
tx('31 animal/sample units | stage + disease + RNA complexity | all seven outcomes retained',.045,.925,10,just='left')
tx('Colour highlights unadjusted p values; the original screen-wide FDR is retained.',.045,.891,10,just='left')
tx('Outcome',.045,.828,11,'bold',just='left');tx('Standardized beta [95% CI]',.553,.828,10.2,'bold')
tx('Raw p',.752,.828,10.5,'bold');tx('HC3 p',.848,.828,10.5,'bold');tx('Screen q',.942,.828,10,'bold',col='#6B7F88')
xm <- function(x).410+(x+.35)/1.5*.285
ln(rep(xm(0),2),c(.236,.797),col='#B4C0C3',lwd=1,lty=2)
fmt <- function(x)formatC(x,digits=4,format='f')
for(i in 1:7) {
 y <- .777-(i-1)*.077;r <- d[i];co <- colors[r$display_category]
 tx(labs[i],.045,y,10.2,just='left')
 ln(xm(c(r$ci_low,r$ci_high)),rep(y,2),col=co,lwd=1.9)
 for(b in c(r$ci_low,r$ci_high))ln(rep(xm(b),2),y+c(-.007,.007),col=co,lwd=1.1)
 circle(xm(r$beta),y,co,r=1.65)
 tx(fmt(r$p),.752,y,10.4,if(r$p<.05)'bold'else'plain',col=co)
 tx(fmt(r$p_HC3),.848,y,10.2,col=ink);tx(fmt(r$q_BH),.942,y,10,col='#6B7F88')
 pts[[i]] <- data.table(endpoint=r$endpoint,beta=r$beta,ci_low=r$ci_low,ci_high=r$ci_high,x=xm(r$beta),y,colour=co,display_category=r$display_category)
}
ln(c(.410,.695),rep(.236,2),lwd=2.1)
for(t in c(0,.5,1)){ln(rep(xm(t),2),c(.236,.228),lwd=1.6);tx(format(t,trim=TRUE),xm(t),.209,10,'bold')}
tx('Standardized conditional association',.553,.174,10.5,'bold')
for(j in 1:3){x <- c(.065,.365,.705)[j];circle(x,.127,colors[j],1.4);tx(c('Nominal p < 0.05','Suggestive: 0.05 to < 0.10','p >= 0.10')[j],x+.021,.127,9.7,just='left')}
tx('Exploratory display: 2 nominal associations, 2 suggestive signals; no endpoint passes original FDR < 0.05.',.045,.084,9.1,just='left')
tx('Points: OLS beta; bars: model-based 95% CI. HC3 is a robust-SE sensitivity check, not an alternative chosen for significance.',.045,.057,8.6,just='left')
tx('Yellow does not mean significant. No samples, covariates or outcomes were removed to change the evidence.',.045,.029,9,just='left')
dev.off()
ta <- rbindlist(audit);fwrite(ta,file.path(out,'qa/text_geometry.csv'))
fwrite(rbindlist(pts),file.path(out,'qa/seven_drawn_effect_estimates.csv'))
stopifnot(all(ta[rotation==0]$left>=0),all(ta[rotation==0]$right<=1),all(ta$size>=8.6))
writeLines(c('探索性原始p展示，不是重新获得独立阳性结果。',
 '模型、动物、基因集、结局、双侧检验和数值均不变；未为显著性删除疾病/时期/RNA复杂度协变量。',
 '绿色：原始OLS p<0.05，2项；黄色：0.05<=p<0.10，仅待验证线索，2项；灰色：p>=0.10，3项。',
 '原始完整范围FDR仍全部>0.05，图中及CSV保留。不能把黄色或事后原始p展示当成确认性机制证据。',
 'SREBF1指纹OLS p=0.0249，但HC3 p=0.1957；SREBF2指纹OLS p=0.0380、HC3 p=0.0130。需区分稳健性。',
 'D09 p=0.0711、HC3 p=0.2021；D26 p=0.1735。把阈值改为0.10也不能说D26获得支持。',
 '因YY1来自更广的筛选，不事后只在最有利的两项结局内重算FDR并冒充原始主分析。',
 '图形统计：31个原始作者动物/样本单位；标准化条件OLS beta和模型95%CI；原始候选范围q按原家庭保留。',
 'R/grid，Times New Roman，7个显式矢量圆点；结果仅保存在服务器。',
 '结构和数值QA不等于人工视觉或目标编辑器导入测试。'),file.path(out,'探索性展示说明.txt'),useBytes=TRUE)
file.copy(file.path(root,'6_03_YY1_exploratory_forest.R'),file.path(out,'scripts/6_03_YY1_exploratory_forest.R'),overwrite=TRUE)
print(d[,.(endpoint,beta,p,p_HC3,q_BH,display_category)])
message('YY1_EXPLORATORY_RAWP_FIGURE_COMPLETE')
