from pathlib import Path
import os,json,hashlib
os.environ.setdefault('OPENBLAS_NUM_THREADS','4');os.environ.setdefault('OMP_NUM_THREADS','4')
os.environ.setdefault('MPLBACKEND','Agg')
import numpy as np,pandas as pd
from scipy.io import mmread
from sklearn.model_selection import GroupKFold
import celloracle as co
from celloracle.trajectory.oracle_GRN import _getCoefMatrix,_do_simulation
project=Path(__import__("os").environ["STUDY_PROJECT"])
source=project/'111_R2_virtual_perturbation_KO_OE_20261015'
root=project/'114_R2_shared_network_KO_OE_20261015'
for folder in ['tables','objects','figures','logs','qa','scripts']:(root/folder).mkdir(parents=True,exist_ok=True)
genes=pd.read_csv(source/'input/genes.tsv',sep='\t').gene.tolist()
meta=pd.read_csv(source/'input/cells.tsv',sep='\t')
X=mmread(source/'input/R2_selected_TF_and_pathway_CP10K.mtx').T.toarray()
assert X.shape==(4812,380) and meta.unit_id.nunique()==31
edge=pd.read_csv(source/'tables/03_atlas_prior_edges_used.csv')
prior=edge.groupby('target').TF.apply(list).to_dict()
coverage=pd.read_csv(source/'tables/04_program_prior_coverage.csv')
coverage=coverage[coverage.module.str.startswith(('D09_','D26_'))].copy()
programs={k:g.gene.tolist() for k,g in coverage.groupby('module',sort=False)}
focus=coverage.gene.drop_duplicates().tolist();supported=[g for g in focus if g in prior]
assert len(focus)==21 and len(supported)==19
coverage.to_csv(root/'tables/01_full_process_gene_coverage.csv',index=False)
rng=np.random.default_rng(20261015);M=[];mi=[];A=[];ai=[]
for unit,g in meta.groupby('unit_id',sort=True):
 complexity=float(np.log1p(g.nFeature_RNA).mean())
 for k,ix in enumerate(np.array_split(rng.permutation(g.index.to_numpy()),5)):
  M.append(X[ix].mean(0));mi.append({'unit_id':unit,'metacell':k,'condition':g.condition.iloc[0],'stage':g.timepoint.iloc[0],'n_nuclei':len(ix),'complexity':complexity})
 A.append(X[g.index].mean(0));ai.append({'unit_id':unit,'condition':g.condition.iloc[0],'stage':g.timepoint.iloc[0],'n_nuclei':len(g),'complexity':complexity})
M=pd.DataFrame(M,columns=genes);mi=pd.DataFrame(mi);A=pd.DataFrame(A,columns=genes);ai=pd.DataFrame(ai)
assert len(M)==155 and mi.n_nuclei.sum()==4812 and len(A)==31
scale=A.std(ddof=1).replace(0,1).fillna(1)
def design(info):
 return np.column_stack([np.ones(len(info)),info.condition.eq('epilepsy').astype(float),info.stage.eq('3w').astype(float),info.stage.eq('6w').astype(float),info.complexity.to_numpy()])
Q=design(ai);Z=design(mi);assert np.linalg.matrix_rank(Q)==5
ai.to_csv(root/'tables/02_animal_inventory.csv',index=False);mi.to_csv(root/'tables/03_balanced_metacell_inventory.csv',index=False)
pd.DataFrame({'gene':genes,'animal_CP10K_SD':scale}).to_csv(root/'tables/04_gene_scaling.csv',index=False)
doses=pd.read_csv(source/'tables/08_OE_reference_doses.csv').set_index(['TF','dose']).floor_CP10K
doses.reset_index().to_csv(root/'tables/05_fixed_OE_reference_doses.csv',index=False)
plans=[(t,p) for t in ['SREBF1','SREBF2','SREBF1+SREBF2'] for p in ['KO','OE_Q50','OE_Q90']]
models=['shared_raw','shared_adjusted']
def fit_shared(m,z,model,alpha=10):
 gamma=np.linalg.lstsq(z,m.to_numpy(),rcond=None)[0] if model=='shared_adjusted' else None
 residual=pd.DataFrame(m.to_numpy()-z@gamma,columns=genes) if gamma is not None else m.reset_index(drop=True)
 B=_getCoefMatrix(residual,prior,alpha=alpha,verbose=False)
 assert np.max(np.abs(np.diag(B)))==0
 return B,gamma,residual.mean()
def intervention(a,target,perturbation):
 inp=a.copy()
 for tf in target.split('+'):inp[tf]=0 if perturbation=='KO' else np.maximum(a[tf].to_numpy(),doses.loc[(tf,perturbation)])
 return inp
def run(B,a,target,p,prop=3):
 inp=intervention(a,target,p);y=_do_simulation(B,inp,a,n_propagation=prop)
 delta=(y-a)/scale
 assert np.isfinite(delta.to_numpy()).all() and y.min().min()>=0
 return inp,y,delta
def program_values(delta,gs):
 return delta[[g for g in gs if g in prior]].mean(axis=1).to_numpy()
def disease_beta(v,q):return float(np.linalg.lstsq(q,np.asarray(v),rcond=None)[0][1])
animal_rows=[];program_rows=[];dose_rows=[];gap_rows=[];sensitivity=[];cv_rows=[];dose_checks=[];networks={};fingerprints={}
for model in models:
 print('FIT_SHARED',model,'animals=31 metacells=155',flush=True)
 B,gamma,center=fit_shared(M,Z,model);networks[model]=B
 B.to_pickle(root/'objects'/f'{model}_coefficients.pkl');B.to_csv(root/'objects'/f'{model}_coefficients.csv')
 fingerprint=hashlib.sha256(B.to_numpy().tobytes()).hexdigest();fingerprints[model]=fingerprint
 assert np.max(np.abs((_do_simulation(B,A.copy(),A,n_propagation=3)-A).to_numpy()))<1e-12
 for target,p in plans:
  inp,y,delta=run(B,A,target,p)
  for condition in ['control','epilepsy']:
   ids=np.flatnonzero(ai.condition.eq(condition))
   for tf in target.split('+'):dose_rows.append({'model':model,'condition':condition,'target':target,'perturbation':p,'TF':tf,'n_animals':len(ids),'n_intervened':int((inp.loc[ids,tf]!=A.loc[ids,tf]).sum()),'mean_TF_delta_CP10K':float((inp.loc[ids,tf]-A.loc[ids,tf]).mean()),'shared_network_sha256':fingerprint})
   for j in ids:
    for gene in focus:animal_rows.append({'model':model,'condition':condition,'unit_id':ai.unit_id.iloc[j],'target':target,'perturbation':p,'gene':gene,'delta_SD':float(delta.loc[j,gene]) if gene in prior else np.nan,'delta_CP10K':float(y.loc[j,gene]-A.loc[j,gene]) if gene in prior else np.nan,'has_incoming_prior':gene in prior})
   for module,gs in programs.items():
    ps=program_values(delta,gs);before=(A[[g for g in gs if g in prior]]/scale[[g for g in gs if g in prior]]).mean(axis=1).to_numpy()
    for j in ids:program_rows.append({'model':model,'condition':condition,'unit_id':ai.unit_id.iloc[j],'target':target,'perturbation':p,'module':module,'signed_delta_SD':float(ps[j]),'absolute_gene_shift_SD':float(delta.loc[j,[g for g in gs if g in prior]].abs().mean()),'baseline_program_CP10K_SD':float(before[j]),'after_program_CP10K_SD':float(before[j]+ps[j]),'n_listed_genes':len(gs),'n_modeled_genes':sum(g in prior for g in gs)})
  for module,gs in programs.items():
   use=[g for g in gs if g in prior];base=(A[use]/scale[use]).mean(axis=1).to_numpy();post=base.copy();case=ai.condition.eq('epilepsy').to_numpy();post[case]+=program_values(delta,gs)[case]
   gap_rows.append({'model':model,'target':target,'perturbation':p,'module':module,'before_case_minus_control':disease_beta(base,Q),'after_case_only_intervention_gap':disease_beta(post,Q),'gap_shift':disease_beta(post-base,Q)})

 for target in ['SREBF1','SREBF2','SREBF1+SREBF2']:
  inp=A.copy()
  for tf in target.split('+'):inp[tf]+=float(scale[tf])*.5
  d0=inp-A;linear=d0.copy()
  for step in range(3):linear=linear.dot(B);linear[d0!=0]=d0
  assert float(linear.max().sub(linear.min()).abs().max())<1e-10
  actual=(_do_simulation(B,inp,A,n_propagation=3)-A)/scale
  for module,gs in programs.items():
   vals=program_values(actual,gs);dose_checks.append({'model':model,'target':target,'module':module,'equal_additive_TF_dose_SD':.5,'case_minus_control_delta_with_clipping':float(vals[ai.condition.eq('epilepsy')].mean()-vals[ai.condition.eq('control')].mean()),'max_unclipped_gene_response_spread':float(linear.max().sub(linear.min()).abs().max())})

 for alpha in [1,10,100]:
  bb=B if alpha==10 else fit_shared(M,Z,model,alpha)[0]
  for prop in [1,3,5]:
   for target,p in plans:
    delta=run(bb,A,target,p,prop)[2]
    for condition in ['control','epilepsy']:
     ix=ai.condition.eq(condition).to_numpy()
     for module,gs in programs.items():sensitivity.append({'model':model,'alpha':alpha,'propagation':prop,'condition':condition,'target':target,'perturbation':p,'module':module,'mean_delta':float(program_values(delta,gs)[ix].mean())})

 for fold,(tr,te) in enumerate(GroupKFold(5).split(M,groups=mi.unit_id)):
  train,test=M.iloc[tr].reset_index(drop=True),M.iloc[te].reset_index(drop=True)
  bb,gg,mu=fit_shared(train,Z[tr],model)
  if gg is None:base=pd.DataFrame(np.tile(train.mean().to_numpy(),(len(te),1)),columns=genes);pred=(test-train.mean()).dot(bb)+train.mean()
  else:
   base=pd.DataFrame(Z[te]@gg+mu.to_numpy(),columns=genes);res=test-pd.DataFrame(Z[te]@gg,columns=genes);pred=(res-mu).dot(bb)+base
  for gene in focus:
   for j in range(len(te)):cv_rows.append({'model':model,'fold':fold,'unit_id':mi.unit_id.iloc[te[j]],'gene':gene,'observed':float(test.loc[j,gene]),'predicted':float(pred.loc[j,gene]),'baseline_prediction':float(base.loc[j,gene]),'has_incoming_prior':gene in prior})
 assert fingerprint==hashlib.sha256(B.to_numpy().tobytes()).hexdigest()
R=pd.DataFrame(animal_rows);R.to_csv(root/'tables/06_animal_gene_predictions.csv',index=False)
P=pd.DataFrame(program_rows);P.to_csv(root/'tables/07_animal_program_predictions.csv',index=False)
pd.DataFrame(dose_rows).to_csv(root/'tables/08_intervention_dose_audit.csv',index=False)
pd.DataFrame(gap_rows).to_csv(root/'tables/09_adjusted_observed_and_counterfactual_gap.csv',index=False)
pd.DataFrame(dose_checks).to_csv(root/'tables/10_equal_input_dose_diagnostic.csv',index=False)
pd.DataFrame(sensitivity).to_csv(root/'tables/11_shared_network_parameter_sensitivity.csv',index=False)
cv=pd.DataFrame(cv_rows);cv.to_csv(root/'tables/12_animal_blocked_CV_predictions.csv',index=False)
cvsum=[]
for (model,gene),g in cv.groupby(['model','gene']):
 err=np.square(g.observed-g.predicted).sum();base=np.square(g.observed-g.baseline_prediction).sum()
 cvsum.append({'model':model,'gene':gene,'CV_R2_vs_baseline':float(1-err/base) if base>0 else np.nan,'has_incoming_prior':gene in prior,'baseline_definition':'training mean' if model=='shared_raw' else 'training-only stage+disease+complexity regression'})
pd.DataFrame(cvsum).to_csv(root/'tables/13_gene_CV_quality.csv',index=False)
print('PRIMARY_TABLES_SAVED; starting 100 stratified animal bootstraps per model',flush=True)

blocks=[g.index.to_numpy() for _,g in ai.groupby(['stage','condition'],sort=True)]
metacell_ids={u:np.flatnonzero(mi.unit_id.eq(u)) for u in ai.unit_id}
boot_program=[];boot_gene=[];boot_gaps=[]
for model in models:
 brng=np.random.default_rng(20261015)
 for rep in range(100):
  selected=np.concatenate([brng.choice(ix,len(ix),replace=True) for ix in blocks]);ids=np.concatenate([metacell_ids[ai.unit_id.iloc[j]] for j in selected])
  bb=fit_shared(M.iloc[ids].reset_index(drop=True),Z[ids],model)[0]
  aa=A.iloc[selected].reset_index(drop=True);ii=ai.iloc[selected].reset_index(drop=True);qq=Q[selected]
  for target,p in plans:
   delta=run(bb,aa,target,p)[2]
   for condition in ['control','epilepsy']:
    mask=ii.condition.eq(condition).to_numpy()
    for module,gs in programs.items():boot_program.append({'model':model,'replicate':rep,'condition':condition,'target':target,'perturbation':p,'module':module,'mean_delta':float(program_values(delta,gs)[mask].mean())})
    for gene in supported:boot_gene.append({'model':model,'replicate':rep,'condition':condition,'target':target,'perturbation':p,'gene':gene,'mean_delta':float(delta.loc[mask,gene].mean())})
   for module,gs in programs.items():
    use=[g for g in gs if g in prior];base=(aa[use]/scale[use]).mean(axis=1).to_numpy();case=ii.condition.eq('epilepsy').to_numpy();shift=np.zeros(len(aa));shift[case]=program_values(delta,gs)[case]
    boot_gaps.append({'model':model,'replicate':rep,'target':target,'perturbation':p,'module':module,'before_gap':disease_beta(base,qq),'after_gap':disease_beta(base+shift,qq),'gap_shift':disease_beta(shift,qq)})
  if rep%10==0:print('BOOT_SHARED',model,rep,flush=True)
bp=pd.DataFrame(boot_program);bg=pd.DataFrame(boot_gene)
bp.to_csv(root/'tables/14_animal_block_bootstrap_programs.csv',index=False);bg.to_csv(root/'tables/15_animal_block_bootstrap_genes.csv',index=False)
pd.DataFrame(boot_gaps).to_csv(root/'tables/16_animal_block_bootstrap_gaps.csv',index=False)
def interval(g):
 return pd.Series({'low80':g.quantile(.1),'high80':g.quantile(.9),'low95':g.quantile(.025),'high95':g.quantile(.975),'fraction_positive':(g>0).mean(),'fraction_negative':(g<0).mean()})
keys=['model','condition','target','perturbation','module']
ps=P.groupby(keys).agg(mean_delta=('signed_delta_SD','mean'),mean_absolute_shift=('absolute_gene_shift_SD','mean'),n_animals=('unit_id','nunique'),n_listed_genes=('n_listed_genes','first'),n_modeled_genes=('n_modeled_genes','first')).reset_index()
bi=bp.groupby(keys).mean_delta.apply(interval).unstack().reset_index();ps=ps.merge(bi,on=keys)
ps['direction_fraction']=np.where(ps.mean_delta>0,ps.fraction_positive,ps.fraction_negative);ps['exploratory_direction_ge80']=ps.direction_fraction.ge(.8)
ps.to_csv(root/'tables/17_program_summary.csv',index=False)
gkeys=['model','condition','target','perturbation','gene']
gs=R.groupby(gkeys).agg(mean_delta_SD=('delta_SD','mean'),mean_abs_delta_SD=('delta_SD',lambda v:v.abs().mean()),has_incoming_prior=('has_incoming_prior','first'),n_animals=('unit_id','nunique')).reset_index()
gb=bg.groupby(gkeys).mean_delta.apply(interval).unstack().reset_index();gs=gs.merge(gb,on=gkeys,how='left').merge(pd.DataFrame(cvsum),on=['model','gene','has_incoming_prior'],how='left')
gs['direction_fraction']=np.where(gs.mean_delta_SD>0,gs.fraction_positive,gs.fraction_negative)
gs['rank_abs_effect']=gs.groupby(['model','condition','target','perturbation']).mean_delta_SD.transform(lambda v:v.abs().rank(ascending=False,method='min'))
gs.to_csv(root/'tables/18_all21_gene_response_summary.csv',index=False)

contrasts=[]
for key,g in bp.groupby(['model','replicate','target','perturbation','module']):
 v=g.set_index('condition').mean_delta;contrasts.append(dict(zip(['model','replicate','target','perturbation','module'],key),case_minus_control_response=float(v['epilepsy']-v['control'])))
bc=pd.DataFrame(contrasts);bc.to_csv(root/'tables/19_bootstrap_group_response_contrasts.csv',index=False)
main=ps.pivot_table(index=['model','target','perturbation','module'],columns='condition',values='mean_delta').reset_index();main['case_minus_control_response']=main.epilepsy-main.control
ci=bc.groupby(['model','target','perturbation','module']).case_minus_control_response.apply(interval).unstack().reset_index();main.merge(ci).to_csv(root/'tables/20_group_response_contrast_summary.csv',index=False)
audit={'CellOracle_version':co.__version__,'shared_coefficient_hashes':fingerprints,'n_animals':31,'n_control':14,'n_epilepsy':17,'n_nuclei':4812,'n_metacells':155,'n_features':380,'equal_metacells_per_animal':5,'primary_model':'shared_raw','sensitivity_model':'shared_adjusted: each gene residualized for stage+disease+animal mean log1p(nFeature), shared Ridge coefficients; original CP10K baselines retained for interventions','alpha_primary':10,'propagation_primary':3,'animal_block_bootstrap_per_model':100,'bootstrap_strata':'stage x condition; same resampled cohort fits one GRN, then both groups evaluated','unsupported_genes':['HMGCS1','MSMO1'],'no_selected_core_program':True,'fixed_OE_protocol':'Control animal TF CP10K Q50/Q90 floors, held fixed across bootstraps. Not 50%/90% expression increments.','scope':'Full installed CellOracle functions for shared GRN/propagation; NOT full Oracle imputation, embedding transitions or cell-fate inference.','interpretation':'Under a shared linear network, response differences reflect starting TF abundance, dose and nonnegative clipping, not condition-specific regulatory coefficients. Matched additive-dose un-clipped responses are verified identical. Same-cohort exploratory predictions, not experimental/causal rescue.'}
(root/'qa/model_audit.json').write_text(json.dumps(audit,indent=2))
(root/'COMPUTATION_COMPLETE.txt').write_text('Shared-network model computations complete; inspect quality and bootstrap tables before biological claims. All 21 genes retained, two NT. No selected core program.\n')
print('COMPUTATION_COMPLETE',json.dumps(audit),flush=True)
