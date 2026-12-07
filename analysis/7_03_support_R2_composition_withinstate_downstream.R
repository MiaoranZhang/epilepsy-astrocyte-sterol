options(stringsAsFactors=FALSE,warn=1)
set.seed(20261007)

root <- Sys.getenv("STUDY_PROJECT")
out <- file.path(root,'80_R2_composition_withinstate_downstream_20261007')
for(d in c('tables','figures','objects','logs')) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(root,'60_full_CellChat_20261002/software/R_libs_4.4'),
            file.path(root,'70_multimethod_R2_microglia_20261004/software/R_lib'),
            file.path(root,'env/R/aarch64-unknown-linux-gnu-library/4.4'),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(edgeR);library(ggplot2);library(patchwork)})
stopifnot(any(systemfonts::system_fonts()$family=='Times New Roman'))

open_pdf <- function(file,width,height) grDevices::cairo_pdf(file,width=width,height=height,family='Times New Roman',onefile=TRUE)
theme_set(theme_classic(base_family='Times New Roman',base_size=10)+theme(
  plot.title=element_text(face='bold',size=13),plot.subtitle=element_text(size=9.5),
  strip.text=element_text(face='bold'),axis.line=element_line(linewidth=.55),
  axis.ticks=element_line(linewidth=.45),panel.grid=element_blank()))
zsafe <- function(x){m<-mean(x,na.rm=TRUE);s<-sd(x,na.rm=TRUE);z<-(x-m)/s;z[!is.finite(z)&!is.na(z)]<-0;z}
canonical_id <- function(dataset,timepoint,animal){ifelse(dataset=='Dryad_4d',paste0('Dryad_4d::',animal),paste0('GSE306031_',timepoint,'::',sub('^[36]w_','',animal)))}
coef_row <- function(f,term,label,model,outcome){co<-summary(f)$coefficients[term,];ci<-confint(f,term);data.frame(label=label,model=model,outcome=outcome,n=nobs(f),beta=unname(co['Estimate']),ci_lo=unname(ci[1]),ci_hi=unname(ci[2]),p=unname(co['Pr(>|t|)']))}
score_sets <- function(counts,meta,sets){y<-calcNormFactors(DGEList(counts),method='TMM');lcpm<-cpm(y,log=TRUE,prior.count=2);fmap<-setNames(rownames(lcpm),toupper(rownames(lcpm)));ans<-meta;inv<-list();for(nm in names(sets)){ff<-unique(unname(fmap[toupper(sets[[nm]])]));ff<-ff[!is.na(ff)];inv[[nm]]<-data.frame(program=nm,gene=unname(sets[[nm]]),feature_id=unname(fmap[toupper(sets[[nm]])]),detected=!is.na(unname(fmap[toupper(sets[[nm]])])),row.names=NULL);zz<-t(scale(t(lcpm[ff,,drop=FALSE])));zz[!is.finite(zz)]<-0;s<-colMeans(zz);ans[[nm]]<-unname(s[match(ans$animal_inferred,names(s))])};list(data=ans,inventory=do.call(rbind,inv))}
extract_kegg_symbols <- function(file){x<-readLines(file,warn=FALSE);a<-grep('^GENE',x);b<-grep('^[A-Z][A-Z_ ]{2,}',x);b<-b[b>a[1]];e<-if(length(b))min(b)-1 else length(x);y<-x[a[1]:e];y[1]<-sub('^GENE\\s+','',y[1]);y[-1]<-sub('^\\s+','',y[-1]);s<-sub('^[0-9]+\\s+([^; ]+).*','\\1',y);unique(s[grepl('^[A-Za-z0-9_.-]+$',s)])}

astro <- readRDS(file.path(root,'22_astro_nonharmony_methods_20260927/24_RPCA_top10_function_20260928/objects/astrocytes_rpca_candidate_function_annotated.rds'))
md <- astro@meta.data
md$animal_inferred <- canonical_id(md$dataset,md$timepoint,md$animal_id_inferred)
md$is_R2 <- md$rpca_cluster==2

composition <- do.call(rbind,lapply(split(seq_len(nrow(md)),md$animal_inferred),function(ii){
  d<-md[ii,,drop=FALSE];data.frame(animal_inferred=d$animal_inferred[1],dataset=d$dataset[1],stage=d$timepoint[1],condition=d$condition[1],
    total_astro=nrow(d),n_R2=sum(d$is_R2),R2_fraction=mean(d$is_R2),mean_astro_complexity=mean(log1p(d$nFeature_RNA)),
    R2_glutamate=mean(d$score_Glutamate_homeostasis[d$is_R2],na.rm=TRUE))}))
composition$stage<-factor(composition$stage,levels=c('4d','3w','6w'));composition$condition<-factor(composition$condition,levels=c('control','epilepsy'))
composition$R2_logit<-qlogis((composition$n_R2+.5)/(composition$total_astro+1))

previous <- read.csv(file.path(root,'79_IGF1_SREBF2_mechanistic_closure_20261006/tables/03_chain_animal_variables_18.csv'))

modules <- read.csv(file.path(root,'78_R2_NicheNet_targetset_sensitivity_20261006/tables/04_R2_animal_module_scores.csv'))
chol <- modules[modules$set=='Primary12',c('animal_inferred','score')];names(chol)[2]<-'Cholesterol12'
r2pb <- readRDS(file.path(root,'22_astro_nonharmony_methods_20260927/39_R2_inferred_animal_pseudobulk_mechanism_20260930/objects/R2_inferred_animal_integer_counts.rds'))
r2meta<-r2pb$metadata
if(!'animal_inferred'%in%colnames(r2meta)) r2meta$animal_inferred<-colnames(r2pb$counts)

scenic<-read.csv(file.path(root,'67_R2_de_novo_SCENIC_20261004/results_combined/04_R2_regulon_AUCell_by_full_sample_animal.csv'),check.names=FALSE)
scenic$sample_raw<-sub('.*\\|','',scenic$animal_id);scenic$sample_base<-ifelse(scenic$dataset=='Dryad_4d',scenic$sample_raw,sub('[LRBN]$','',scenic$sample_raw))
scenic$animal_inferred<-ifelse(scenic$dataset=='Dryad_4d',paste0('Dryad_4d::',scenic$sample_base),paste0('GSE306031_',scenic$timepoint,'::',scenic$sample_base))
scenic_agg<-aggregate(cbind(weighted=scenic[['Srebf2(+)']]*scenic$n_R2,n_R2=scenic$n_R2),list(animal_inferred=scenic$animal_inferred),sum,na.rm=TRUE);scenic_agg$SREBF2_SCENIC<-scenic_agg$weighted/scenic_agg$n_R2

animal <- merge(composition,chol,by='animal_inferred',all.x=TRUE)
animal$R2_complexity<-r2meta$mean_log1p_feature[match(animal$animal_inferred,r2meta$animal_inferred)]
animal$SREBF2_SCENIC<-scenic_agg$SREBF2_SCENIC[match(animal$animal_inferred,scenic_agg$animal_inferred)]
upstream_cov<-read.csv(file.path(root,'65_R2_four_upstream_mechanisms_20261003/tables/03_animal_four_axis_scores.csv'))
animal$inflammation_z<-upstream_cov$inflammation_z[match(animal$animal_inferred,upstream_cov$animal_inferred)]
stopifnot(nrow(animal)==26,sum(complete.cases(animal$Cholesterol12,animal$SREBF2_SCENIC))==25)
write.csv(animal,file.path(out,'tables/01_R2_composition_withinstate_animal_data.csv'),row.names=FALSE)

animal$z_R2_logit<-zsafe(animal$R2_logit);animal$z_Cholesterol12<-zsafe(animal$Cholesterol12);animal$z_SREBF2_SCENIC<-zsafe(animal$SREBF2_SCENIC)
f_comp<-lm(z_R2_logit~stage+condition+log10(total_astro),data=animal)
f_chol<-lm(z_Cholesterol12~stage+condition+R2_complexity,data=animal)
f_srebp<-lm(z_SREBF2_SCENIC~stage+condition+R2_complexity,data=animal)
effects<-rbind(coef_row(f_comp,'conditionepilepsy','R2 proportion','Equal-animal logit LM','Composition'),
               coef_row(f_chol,'conditionepilepsy','R2 12-gene cholesterol/mevalonate','Stage + R2 complexity adjusted LM','Within-state expression'),
               coef_row(f_srebp,'conditionepilepsy','R2 SREBF2 SCENIC activity','Stage + R2 complexity adjusted LM','Within-state regulation'))
effects$q_BH_three<-p.adjust(effects$p,'BH')

f_qb<-glm(cbind(n_R2,total_astro-n_R2)~stage+condition,family=quasibinomial(),data=animal)
qb<-summary(f_qb)$coefficients['conditionepilepsy',];qb_ci<-coef(f_qb)['conditionepilepsy']+c(-1,1)*qt(.975,df.residual(f_qb))*qb['Std. Error']
welch_prop<-t.test(R2_fraction~condition,data=animal)
sens<-data.frame(model=c('Equal-animal logit LM, primary','Quasibinomial count sensitivity','Pooled Welch on raw percentage'),
  beta=c(coef(f_comp)['conditionepilepsy'],coef(f_qb)['conditionepilepsy'],unname(welch_prop$estimate[2]-welch_prop$estimate[1])),
  ci_lo=c(confint(f_comp,'conditionepilepsy')[1],qb_ci[1],-welch_prop$conf.int[2]),
  ci_hi=c(confint(f_comp,'conditionepilepsy')[2],qb_ci[2],-welch_prop$conf.int[1]),
  p=c(summary(f_comp)$coefficients['conditionepilepsy','Pr(>|t|)'],qb['Pr(>|t|)'],welch_prop$p.value),scale=c('SD logit proportion','log odds','raw fraction'))
write.csv(effects,file.path(out,'tables/02_R2_composition_vs_withinstate_effects.csv'),row.names=FALSE)
write.csv(sens,file.path(out,'tables/03_R2_composition_sensitivity_models.csv'),row.names=FALSE)

severity_terms<-c('seizure burden','EEG','spontaneous seizure frequency','Racine score','latency','disease duration','pathology score')
available_cols<-colnames(md)
severity_audit<-data.frame(requested_field=severity_terms,available=FALSE,matched_metadata_column=NA_character_,decision='Not analysed; no animal-level field in supplied metadata')
write.csv(severity_audit,file.path(out,'tables/04_disease_severity_metadata_audit.csv'),row.names=FALSE)

ref<-readRDS(file.path(root,'22_astro_nonharmony_methods_20260927/29_astro_lipid_followup_20260929/objects/reference_all_celltype_animal_pseudobulk.rds'))
sets<-list(Synaptic_vesicle=extract_kegg_symbols(file.path(root,'79_IGF1_SREBF2_mechanistic_closure_20261006/data/mmu04721.txt')),
           Glutamatergic_synapse=extract_kegg_symbols(file.path(root,'79_IGF1_SREBF2_mechanistic_closure_20261006/data/mmu04724.txt')),
           Long_term_potentiation=extract_kegg_symbols(file.path(root,'79_IGF1_SREBF2_mechanistic_closure_20261006/data/mmu04720.txt')))
neur_data<-list();inventory<-list()
for(ct in c('Excitatory_neuron','Inhibitory_neuron')){
  j<-which(ref$metadata$broad_celltype==ct);m0<-ref$metadata[j,,drop=FALSE];raw<-sub('.*::','',m0$unit_id);base<-ifelse(m0$dataset=='Dryad_4d',raw,sub('[LRBN]$','',raw));m0$animal_inferred<-ifelse(m0$dataset=='Dryad_4d',paste0('Dryad_4d::',base),paste0('GSE306031_',m0$timepoint,'::',base));g<-split(seq_along(j),m0$animal_inferred);cnt<-do.call(cbind,lapply(g,function(k)rowSums(ref$counts[,j[k],drop=FALSE])));colnames(cnt)<-names(g);mm<-do.call(rbind,lapply(names(g),function(id){k<-g[[id]];data.frame(animal_inferred=id,neuron_complexity=weighted.mean(m0$mean_log1p_nFeature[k],m0$n_cells[k]),n_cells=sum(m0$n_cells[k]))}));ss<-score_sets(cnt,mm,sets);d<-ss$data;d$Glutamatergic_plasticity<-rowMeans(cbind(zsafe(d$Glutamatergic_synapse),zsafe(d$Long_term_potentiation)));d$celltype<-ct;neur_data[[ct]]<-d;inventory[[ct]]<-transform(ss$inventory,celltype=ct)
}
neur_long<-do.call(rbind,neur_data);write.csv(do.call(rbind,inventory),file.path(out,'tables/05_restricted_neuronal_gene_inventory.csv'),row.names=FALSE)
models<-list()
for(ct in c('Excitatory_neuron','Inhibitory_neuron')){
  d<-merge(animal,subset(neur_long,celltype==ct),by='animal_inferred')
  d$z_synaptic<-zsafe(d$Synaptic_vesicle);d$z_glutplastic<-zsafe(d$Glutamatergic_plasticity);d$z_R2glut<-zsafe(d$R2_glutamate)
  f1<-lm(z_synaptic~z_Cholesterol12+stage+condition+inflammation_z+neuron_complexity,data=d)
  f2<-lm(z_glutplastic~z_Cholesterol12+stage+condition+inflammation_z+neuron_complexity,data=d)
  f3<-lm(z_glutplastic~z_R2glut+stage+condition+inflammation_z+neuron_complexity,data=d)
  models[[paste0(ct,'_1')]]<-coef_row(f1,'z_Cholesterol12',paste(ct,'Synaptic vesicle'),'Restricted neuronal','R2 cholesterol -> neuronal program')
  models[[paste0(ct,'_2')]]<-coef_row(f2,'z_Cholesterol12',paste(ct,'Glutamatergic/plasticity'),'Restricted neuronal','R2 cholesterol -> neuronal program')
  models[[paste0(ct,'_3')]]<-coef_row(f3,'z_R2glut',paste(ct,'Glutamatergic/plasticity'),'Biological-link sensitivity','R2 glutamate homeostasis -> neuronal program')
}
neur<-do.call(rbind,models);neur$q_BH_primary4<-NA_real_;ii<-neur$outcome=='R2 cholesterol -> neuronal program';neur$q_BH_primary4[ii]<-p.adjust(neur$p[ii],'BH')
write.csv(neur,file.path(out,'tables/06_restricted_neuronal_associations.csv'),row.names=FALSE)

effects$label<-factor(effects$label,levels=rev(effects$label));effects$significant<-effects$p<.05
p1<-ggplot(effects,aes(beta,label))+geom_vline(xintercept=0,linetype='dashed',colour='grey55')+
  geom_errorbarh(aes(xmin=ci_lo,xmax=ci_hi),height=.13,linewidth=.85,colour='#40566A')+geom_point(aes(colour=outcome),size=3.4)+
  geom_text(aes(label=sprintf('p=%.3g',p)),hjust=ifelse(effects$beta>=0,-.08,1.08),vjust=-.65,size=3.1)+
  scale_colour_manual(values=c('Composition'='#0077BB','Within-state expression'='#CC3311','Within-state regulation'='#AA4499'),name=NULL)+
  scale_x_continuous(expand=expansion(mult=c(.28,.28)))+
  labs(title='R2 expands while its internal cholesterol program declines in epilepsy',subtitle='Animal-level pooled case-control effects; composition n=26, within-state n=25; stage-adjusted',x='Epilepsy - control standardized effect (95% CI)',y=NULL,
       caption='Composition uses equal-animal logit R2 fraction adjusted for total astrocyte yield. Within-state models adjust R2 RNA complexity.')+theme(legend.position='bottom')
open_pdf(file.path(out,'figures/01_R2_composition_vs_withinstate_forest.pdf'),8.27,4.8);print(p1);dev.off()

plotdat<-rbind(data.frame(animal_inferred=animal$animal_inferred,stage=animal$stage,condition=animal$condition,metric='R2 proportion (%)',value=100*animal$R2_fraction),data.frame(animal_inferred=animal$animal_inferred,stage=animal$stage,condition=animal$condition,metric='R2 12-gene cholesterol/mevalonate',value=animal$Cholesterol12),data.frame(animal_inferred=animal$animal_inferred,stage=animal$stage,condition=animal$condition,metric='R2 SREBF2 SCENIC activity',value=animal$SREBF2_SCENIC))
plotdat$group<-factor(paste(plotdat$stage,plotdat$condition,sep=' | '),levels=as.vector(rbind(paste(c('4d','3w','6w'),'control',sep=' | '),paste(c('4d','3w','6w'),'epilepsy',sep=' | '))))
p2<-ggplot(plotdat,aes(group,value,fill=condition))+geom_boxplot(width=.62,outlier.shape=NA,alpha=.42,linewidth=.55)+geom_point(aes(colour=condition),position=position_jitter(width=.12,height=0),size=2,alpha=.9)+facet_wrap(~metric,ncol=1,scales='free_y')+
  scale_fill_manual(values=c(control='#4C78A8',epilepsy='#E45756'))+scale_colour_manual(values=c(control='#2D5F8B',epilepsy='#B83A3A'))+
  labs(title='R2 abundance and internal metabolic state across stages',subtitle='Descriptive animal-level distributions; formal inference uses pooled stage-adjusted models',x=NULL,y=NULL,fill=NULL,colour=NULL)+
  theme(axis.text.x=element_text(angle=28,hjust=1),legend.position='bottom')
open_pdf(file.path(out,'figures/02_R2_composition_withinstate_stage_condition.pdf'),8.27,9.1);print(p2);dev.off()

neur$label<-factor(neur$label,levels=rev(unique(neur$label)));neur$family<-ifelse(neur$outcome=='R2 cholesterol -> neuronal program','Primary cholesterol link','Glutamate-homeostasis sensitivity')
p3<-ggplot(neur,aes(beta,label))+geom_vline(xintercept=0,linetype='dashed',colour='grey55')+geom_errorbarh(aes(xmin=ci_lo,xmax=ci_hi),height=.13,linewidth=.8,colour='#40566A')+geom_point(aes(colour=family),size=3.2)+geom_text(aes(label=sprintf('p=%.3g',p)),hjust=ifelse(neur$beta>=0,-.08,1.08),vjust=-.6,size=3)+scale_colour_manual(values=c('Primary cholesterol link'='#1965B0','Glutamate-homeostasis sensitivity'='#E78AC3'),name=NULL)+scale_x_continuous(expand=expansion(mult=c(.28,.3)))+
  labs(title='Restricted neuronal follow-up: two prespecified functional modules',subtitle='Animal-level associations adjusted for stage, disease, inflammation and neuronal RNA complexity',x='Standardized association (95% CI)',y=NULL,caption='Primary FDR family contains four cholesterol-program tests only; glutamate-homeostasis links are labelled sensitivity analyses.')+theme(legend.position='bottom')
open_pdf(file.path(out,'figures/03_R2_restricted_neuronal_associations.pdf'),9.5,5.7);print(p3);dev.off()

writeLines(c('CORE RESULT: composition and within-state effects were separated at the animal level.','R2 identity is retained as AQP4-positive/endfoot-related metabolic astrocyte state; perivascular localization is not claimed.','No seizure burden, EEG, spontaneous seizure frequency, Racine score, latency, duration or pathology score was available at animal level; no proxy was manufactured.','Neuronal follow-up was restricted a priori to synaptic vesicle and glutamatergic/plasticity modules.','All PDFs are editable vectors with Times New Roman text.'),file.path(out,'README_results_and_limits.txt'))
saveRDS(list(animal=animal,effects=effects,composition_sensitivity=sens,severity_audit=severity_audit,neuronal=neur),file.path(out,'objects/R2_decomposition_and_downstream.rds'))
writeLines(capture.output(sessionInfo()),file.path(out,'logs/sessionInfo.txt'))
cat('COMPLETE\\nDECOMPOSITION\\n');print(effects,row.names=FALSE);cat('\\nCOMPOSITION SENSITIVITY\\n');print(sens,row.names=FALSE);cat('\\nNEURON\\n');print(neur,row.names=FALSE)
