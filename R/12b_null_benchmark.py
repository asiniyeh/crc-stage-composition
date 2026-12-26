"""Null benchmark: how many stage genes does ANY six-column adjustment remove?
Weighted least squares with limma's moderated t (checked against limma for the reference and full models).
Null types: Gaussian noise; random genes; random genes matched on mean and SD to the ESTIMATE/CMS genes;
random genes that are not signature genes and are weakly correlated (|rho|<0.2) with both ESTIMATE scores."""
import sys,numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy.special import digamma,polygamma
from scipy import stats
D=sys.argv[1]; OUT=sys.argv[2]; N=int(sys.argv[3]) if len(sys.argv)>3 else 1000
G=pd.read_csv(D+'/genes.csv'); X=pd.read_csv(D+'/X.csv').values.astype(float); n=len(X); m=len(G)
E=np.fromfile(D+'/E.f8').reshape(m,n); W=np.fromfile(D+'/W.f8').reshape(m,n); WE=W*E; WEE=(WE*E).sum(1)
def trigi(x):
    x=np.asarray(x,float); y=0.5+1/x
    for _ in range(50):
        tri=polygamma(1,y); dif=tri*(1-tri/x)/polygamma(2,y); y=y+dif
        if np.max(-dif/y)<1e-8: break
    return y
def fit(Z,drop=None):
    # genes used as covariates explain themselves perfectly: they are left out of the variance prior and never counted
    keep=np.ones(m,bool)
    if drop is not None: keep[drop]=False
    p=Z.shape[1]; iu=np.triu_indices(p); P=Z[:,iu[0]]*Z[:,iu[1]]; T=W@P
    A=np.empty((m,p,p)); A[:,iu[0],iu[1]]=T; A[:,iu[1],iu[0]]=T; c=WE@Z
    inv=np.linalg.inv(A); b=(inv@c[:,:,None])[:,:,0]; df=n-p; s2=(WEE-(b*c).sum(1))/df
    s2=np.maximum(s2,1e-5*np.median(s2)); e=np.log(s2[keep])-digamma(df/2)+np.log(df/2); em=e.mean(); ev=e.var(ddof=1)-polygamma(1,df/2)
    if ev>0: d0=2*trigi(ev); s0=np.exp(em+digamma(d0/2)-np.log(d0/2))
    else: d0=np.inf; s0=np.exp(em)
    sp=(d0*s0+df*s2)/(d0+df) if np.isfinite(d0) else np.full(m,s0)
    t=b[:,1]/np.sqrt(sp*inv[:,1,1]); pv=2*stats.t.sf(np.abs(t),min(df+d0,df*m)); pv[~keep]=1; o=np.argsort(pv); q=np.empty(m); q[o]=np.minimum.accumulate((pv[o]*m/np.arange(1,m+1))[::-1])[::-1]
    return b[:,1],t,q,keep
b0,t0,q0,_=fit(X[:,:4]); bB,tB,qB,_=fit(X)
print('max |t - limma t|: ref %.2e full %.2e'%(np.abs(t0-G.t_ref).max(),np.abs(tB-G.t_full).max()))
ref=(q0<.05)&(np.abs(b0)>=.5); k=X.shape[1]-4
def score(b,q,keep=None):
    r=ref if keep is None else ref&keep
    return 100*np.mean(~((q[r]<.05)&(np.abs(b[r])>=.5))),(b[r]@b0[r])/(b0[r]@b0[r])
obs=score(bB,qB); print('reference genes',ref.sum(),'k',k,'observed lost %.1f slope %.3f'%obs)
sc=score(*[fit(np.c_[X[:,:4],X[:,-2:]])[i] for i in (0,2)]); print('scores only lost %.1f slope %.3f'%sc)
rng=np.random.default_rng(20261114); allg=np.arange(m); sig=np.where(G.signature)[0]
low=np.where(~G.signature&(G.rho_s.abs()<.2)&(G.rho_i.abs()<.2))[0]; ns=np.where(~G.signature)[0]
Q=np.c_[(G['mean']-G['mean'].mean())/G['mean'].std(),(G.sd-G.sd.mean())/G.sd.std()]
def matched():
    s=rng.choice(sig,k,replace=False); o=[]
    for i in s:
        near=ns[np.argsort(((Q[ns]-Q[i])**2).sum(1))[:50]]; o.append(rng.choice([j for j in near if j not in o]))
    return np.array(o)
draw={'Gaussian noise':lambda k:None,'Random genes':lambda k:rng.choice(allg,k,replace=False),'Random genes matched to signature genes':lambda k:matched(),'Random genes unrelated to stromal or immune score':lambda k:rng.choice(low,k,replace=False)}
rows=[];summ=[]
for name,f in draw.items():
    for kk,o,lab in ((k,obs,'full'),(2,sc,'scores')):
        if name=='Random genes matched to signature genes' and kk==2: continue
        Zs=[]
        for i in range(N):
            j=f(kk); z=rng.standard_normal((n,kk)) if j is None else E[j].T; Zs.append(((z-z.mean(0))/z.std(0),j))
        with ThreadPoolExecutor(2) as ex: R=list(ex.map(lambda q:(lambda r:score(r[0],r[2],r[3]))(fit(np.c_[X[:,:4],q[0]],q[1])),Zs))
        R=np.array(R); rows+= [(name,kk,a,b) for a,b in R]
        summ.append(dict(null=name,k=kk,compared_with=lab,draws=N,lost_median=np.median(R[:,0]),lost_p95=np.percentile(R[:,0],95),lost_max=R[:,0].max(),slope_median=np.median(R[:,1]),slope_p5=np.percentile(R[:,1],5),observed_lost=o[0],observed_slope=o[1],p_lost=(1+(R[:,0]>=o[0]).sum())/(N+1),p_slope=(1+(R[:,1]<=o[1]).sum())/(N+1))); print(summ[-1],flush=True)
pd.DataFrame(summ).to_csv(OUT+'/null_benchmark.csv',index=False); pd.DataFrame(rows,columns=['null','k','pct_lost','slope']).to_csv(OUT+'/null_draws.csv',index=False)
