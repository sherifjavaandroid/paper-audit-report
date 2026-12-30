"""Independent calculations from Husseini et al., IJP 689 (2026) 126458.

Requires numpy, scipy, rdkit. Fig. 7/9/12 coordinates are visual estimates
from the publisher PDF; they are not source data.
"""
from itertools import combinations_with_replacement
from math import sqrt
import numpy as np
from scipy import stats, optimize
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

rows=np.array([
 (30,65,4,78.36,184,-46.34,.222,39.66),
 (30,100,3,82.07,265,-64.28,.304,29.87),
 (30,65,2,75.05,284,-43.21,.311,43.54),
 (20,65,3,79.83,247,-47.36,.265,35.05),
 (10,65,2,91.64,278,-40.32,.312,25.12),
 (10,65,4,94.98,174,-40.28,.221,24.69),
 (20,100,4,89.15,200,-54.39,.235,26.10),
 (20,30,4,73.05,156,-31.36,.178,48.42),
 (10,30,3,77.49,220,-35.02,.255,40.63),
 (20,100,2,85.69,330,-53.24,.350,27.37),
 (20,30,2,69.65,265,-34.21,.268,55.49),
 (20,65,3,79.95,244,-42.36,.260,33.86),
 (10,100,3,97.70,255,-50.34,.307,18.43),
 (30,30,3,64.82,233,-32.34,.250,57.45),
 (20,65,3,80.93,240,-46.36,.266,33.83)])

def features(abc,kind):
 a,b,c=(abc[0]-20)/10,(abc[1]-65)/35,abc[2]-3
 x=[1,a,b,c]
 if kind!='linear': x += [a*b,a*c,b*c]
 if kind=='quadratic': x += [a*a,b*b,c*c]
 return np.array(x)

print('PASI ENUMERATION (values rounded to 2 decimals)')
for n in (6,3):
 for mean,sd in ((10.67,.58),(8,1),(3.67,.58)):
  total=round(mean*n)
  if abs(total/n-mean)>.0051: continue
  sets=[np.array(z) for z in combinations_with_replacement(range(13),n) if sum(z)==total]
  print('n',n,'mean',mean,'reported spread',sd,'sets',len(sets))
  for name,ddof,scale in (('sample SD',1,1),('population SD',0,1),('SEM',1,sqrt(n))):
   candidates=sorted((float(np.std(z,ddof=ddof)/scale),tuple(z)) for z in sets)
   match=[z for z in candidates if round(z[0],2)==sd]
   near=sorted(candidates,key=lambda z:abs(z[0]-sd))[:3]
   print(' ',name,'match',len(match),'example',match[:1],'nearest',near)

print('\nBBD OLS REFITS')
fits={}
for label,col,kind in (('EE',3,'quadratic'),('PS',4,'linear'),('ZP',5,'2FI'),('PDI',6,'quadratic'),('Q6h',7,'quadratic')):
 X=np.vstack([features(z[:3],kind) for z in rows]); y=rows[:,col]
 inv=np.linalg.inv(X.T@X); beta=inv@X.T@y; residual=y-X@beta
 n,p=X.shape; df=n-p; sse=sum(residual**2); sst=sum((y-y.mean())**2)
 h=np.sum((X@inv)*X,axis=1); press=sum((residual/(1-h))**2)
 mse=sse/df; se=np.sqrt(np.diag(inv)*mse); tp=2*stats.t.sf(abs(beta/se),df)
 pure=sum((y[[3,11,14]]-y[[3,11,14]].mean())**2)
 lofp=stats.f.sf(((sse-pure)/(df-2))/(pure/2),df-2,2)
 mp=stats.f.sf(((sst-sse)/(p-1))/(sse/df),p-1,df)
 opt=features((30,83.5,4),kind)@beta
 fits[label]=(kind,beta)
 print(label,'R2',round(1-sse/sst,8),'adj',round(1-(sse/df)/(sst/(n-1)),8),
       'pred',round(1-press/sst,8),'model p',mp,'LOF p',lofp,'opt',opt)
 print(' beta',np.round(beta,8),'term p',np.round(tp,8))

def predicted(abc):
 return np.array([features(abc,*fits[k][:1])@fits[k][1] for k in ('EE','PS','ZP','PDI','Q6h')])

opt=(30,83.5,4); pred=predicted(opt)
print('\nOPTIMUM',opt,'predictions',pred,'Table4',np.array([82.46,199,-56.20,.232,33.14]))
table4pred=np.array([82.46,199,-56.20,.232,33.14]);table4obs=np.array([82.04,191,-54.95,.235,32.97])
print('Table4 recomputed signed prediction error percent',100*(table4pred-table4obs)/table4pred)
print('Eq4 printed +3.70 B gives EE',pred[0]-5*((83.5-65)/35))
print('rounded-response sensitivity, 1000 uniform jitters within display precision')
rng=np.random.default_rng(7)
for label,col,kind,term,halfwidth in (('EE C',3,'quadratic',3,.005),('ZP A',5,'2FI',1,.005),('PDI model',6,'quadratic',None,.0005)):
 X=np.vstack([features(z[:3],kind) for z in rows]);inv=np.linalg.inv(X.T@X); n,p=X.shape
 ps=[]
 for _ in range(1000):
  y=rows[:,col]+rng.uniform(-halfwidth,halfwidth,n);beta=inv@X.T@y
  sse=sum((y-X@beta)**2);mse=sse/(n-p)
  if term is None:
   sst=sum((y-y.mean())**2);pv=stats.f.sf(((sst-sse)/(p-1))/mse,p-1,n-p)
  else: pv=2*stats.t.sf(abs(beta[term])/sqrt(mse*inv[term,term]),n-p)
  ps.append(pv)
 print(label,'p interval',min(ps),max(ps))
 if label=='PDI model':
  yy=rows[:,col]+rng.uniform(-halfwidth,halfwidth,(50000,n))
  bb=yy@X@inv;rr=yy-bb@X.T
  sses=np.sum(rr*rr,axis=1);ssts=np.sum((yy-yy.mean(axis=1)[:,None])**2,axis=1)
  pbatch=stats.f.sf(((ssts-sses)/(p-1))/(sses/(n-p)),p-1,n-p)
  print(' PDI 50k rounding draws: min p',pbatch.min(),'count p<.0001',np.sum(pbatch<.0001))

lo=np.array([64.82,156,31.36,.178,18.43]);hi=np.array([97.70,330,64.28,.350,57.45])
def desirability(abc):
 v=predicted(abc);v[2]=abs(v[2]);v[1]=hi[1]+lo[1]-v[1];v[3]=hi[3]+lo[3]-v[3]
 lower=lo.copy();upper=hi.copy();lower[[1,3]]=lo[[1,3]];upper[[1,3]]=hi[[1,3]]
 d=np.clip((v-lower)/(upper-lower),0,1)
 return np.prod(d)**.2,d
print('equal-weight observed-range desirability at published optimum',desirability(opt))
result=optimize.differential_evolution(lambda x:-desirability(x)[0],[(10,30),(30,100),(2,4)],seed=7,tol=1e-10)
print('global numerical DE maximum',result.x,-result.fun,'success',result.success)
for A in (10,30):
 for B in (30,100):
  for C in (2,4): print('corner',(A,B,C),round(desirability((A,B,C))[0],6))

print('\nDOSE AND PERMEABILITY')
print('nominal dispersion 30mg/10mL=',30/10,'mg/mL; conditional gel 30mg/30g=',30/30,'mg/g; mass for 20mg=',20/(30/30),'g')
for name,j,k in (('NG4 fresh',299.47,.049),('NG4 IMQ',258.13,.043),('free fresh',161.34,.027),('free IMQ',137.4,.023)):
 print(name,'J/K=',j/k,'ug/mL')
print('enhancement fresh',299.47/161.34,'IMQ',258.13/137.4)
print('24h receptor mass per 5.3cm2 at 2490ug/cm2=',2490*5.3/1000,'mg')

print('\nFIG12 approximate manual digitization [ug/cm2]')
t=np.array([0,.5,1,2,3,4,5,6,24],float)
curves={'NG4 fresh':[0,220,350,730,990,1190,1280,1420,2480],
 'NG4 IMQ':[0,150,260,560,820,1040,1110,1250,2220],
 'free fresh':[0,170,230,420,530,740,820,930,1560],
 'free IMQ':[0,100,160,270,420,560,630,750,1280]}
for name,v in curves.items():
 print(name,[(interval,round(np.polyfit(t[(t>=interval[0])&(t<=interval[1])],np.array(v)[(t>=interval[0])&(t<=interval[1])],1)[0],1)) for interval in ((0,3),(3,6),(6,24))])

print('\nTABLE7 STABILITY, independent n=3 assumption')
stability={
 'PS':[(191,11.15),(200,13.35),(212,15.51),(229,7.31),(250,8.21)],
 'ZP':[(-54.95,5.32),(-50.95,4.12),(-48.95,2.61),(-43.21,2.35),(-40.11,1.15)],
 'PDI':[(.235,.02),(.240,.01),(.242,.04),(.253,.05),(.262,.05)],
 'EE':[(82.04,2.02),(81.32,1.51),(80.11,1.32),(78.22,.11),(77.64,.40)],
 'Q6h':[(32.97,1.16),(34.21,3.02),(35.31,2.45),(37.87,1.12),(41.98,3.25)],
 'gel_pH':[(5.54,.25),(5.58,.54),(5.66,.21),(5.08,.83),(5.00,.63)],
 'gel_viscosity':[(11289,124),(11290,122),(11292,123),(11292,128),(11300,187)],
 'gel_strength':[(30.78,.32),(30.88,.14),(30.58,.15),(30.99,.22),(30.84,.35)],
 'gel_spreadability':[(3.01,.15),(3.00,.01),(3.08,.07),(2.98,.03),(3.00,.02)]}
for name,vs in stability.items():
 means=np.array([x[0] for x in vs]);sd=np.array([x[1] for x in vs]);n=3;k=5
 mse=sum((n-1)*sd**2)/(k*(n-1)); grand=means.mean()
 F=sum(n*(means-grand)**2)/(k-1)/mse; ap=stats.f.sf(F,k-1,k*(n-1))
 print(name,'ANOVA p',round(ap,7))
 for ix,label in ((2,'4C 2m'),(4,'25C 2m')):
  delta=means[ix]-means[0];se=sqrt((sd[ix]**2+sd[0]**2)/n)
  df=(sd[ix]**2/n+sd[0]**2/n)**2/((sd[ix]**2/n)**2/2+(sd[0]**2/n)**2/2)
  wp=2*stats.t.sf(abs(delta/se),df)
  q=abs(delta)/sqrt(mse/n);tp=stats.studentized_range.sf(q,k,k*(n-1))
  min_paired_sd=abs(sd[ix]-sd[0])
  min_paired_p=2*stats.t.sf(abs(delta)/(min_paired_sd/sqrt(n)),n-1) if min_paired_sd else 0
  print(' ',label,'change',round(delta,5),'Welch p',round(wp,7),'Tukey p',round(tp,7),
        'smallest possible paired-t p',round(min_paired_p,7))

print('\nCV EXACT')
for name,mean,sd in [('J NG4 fresh',299.47,3.01),('J NG4 IMQ',258.13,8.81),('J free fresh',161.34,1.92),('J free IMQ',137.4,4.02),('epidermis naive',100.4,3.7),('epidermis IMQ',377.6,42.3),('epidermis free',290.7,24.0),('epidermis NG4',135.3,16.5)]:
 print(name,round(100*sd/mean,3),'%')

print('\nADMET simple descriptors, Potts-Guy')
# PubChem CID 5280805 PUG REST isomeric SMILES, retrieved 2026-12-30.
smiles='C[C@H]1[C@@H]([C@H]([C@H]([C@@H](O1)OC[C@@H]2[C@H]([C@@H]([C@H]([C@@H](O2)OC3=C(OC4=CC(=CC(=C4C3=O)O)O)C5=CC(=C(C=C5)O)O)O)O)O)O)O)O'
mol=Chem.MolFromSmiles(smiles)
if mol:
 mw=Descriptors.MolWt(mol); lp=Crippen.MolLogP(mol);tpsa=rdMolDescriptors.CalcTPSA(mol)
 print('SMILES descriptors MW',mw,'cLogP',lp,'TPSA',tpsa,'formula',rdMolDescriptors.CalcMolFormula(mol))
 print('Potts-Guy log10Kp',-2.72+.71*lp-.0061*mw,'Kp cm/h',10**(-2.72+.71*lp-.0061*mw))
else: print('SMILES could not parse; use PubChem XlogP3=-1.3 and MW=610.52')
print('Potts-Guy from PubChem XlogP3=-1.3',10**(-2.72+.71*(-1.3)-.0061*610.52))

print('\nRELEASE MODEL FITS: manual PDF readings, illustrative only')
trel=np.array([.5,1,2,3,4,5,6,24],float)
release={'Fig7 NC':[6,9,17,24,28,30,33,61],
         'Fig9 NC':[6,9,17,24,28,30.5,33,61],
         'Fig9 NG4':[5,7,15.5,22.5,27,29,31,58],
         'Fig9 suspension':[1,3,4.5,6.5,10.5,13,15.5,30]}
def fits_release(time,y):
 models={'zero':(lambda t,k:k*t,[2]),
         'first':(lambda t,m,k:m*(1-np.exp(-k*t)),[75,.05]),
         'Higuchi':(lambda t,k:k*np.sqrt(t),[10]),
         'Peppas':(lambda t,k,n:k*t**n,[18,.5])}
 out={}
 for name,(fun,init) in models.items():
  pars,_=optimize.curve_fit(fun,time,y,p0=init,bounds=(0,np.inf),maxfev=20000)
  err=y-fun(time,*pars);sse=sum(err**2);aic=len(y)*np.log(sse/len(y))+2*len(pars)
  out[name]=(np.round(pars,5),1-sse/sum((y-y.mean())**2),aic)
 return out
for name,y in release.items():
 y=np.array(y,float)
 print(name,'all 0.5-24h',fits_release(trel,y))
 print(name,'first 6h',fits_release(trel[:7],y[:7]))

print('\nDSC conditional fraction')
print('nominal NC RT fraction dry RT/(RT+PLGA)',30/(30+83.5),'gel nominal 30mg/30g',.001,'2mg pan nominal RT',.002*.001*1e6,'ug')
