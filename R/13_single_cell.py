"""13_single_cell.py - which cell types express the stage genes? (GSE132465, 23 colorectal tumours)
Pseudo-bulk per patient and cell type (tumour samples, >=20 cells), CPM, mean over patients. A gene is assigned to the
cell type with the highest mean if detected (>=1% of cells in that type); 'specific' = at least 2x the next type."""
import sys,numpy as np,pandas as pd
from scipy import stats
RAW,RES=sys.argv[1:3]
S=pd.read_csv(RAW+'/sc_pb_sum.csv.gz',index_col=0); D=pd.read_csv(RAW+'/sc_pb_det.csv.gz',index_col=0); n=pd.read_csv(RAW+'/sc_ncell.csv',index_col=0).iloc[:,0]
S=S[~S.index.duplicated()]; D=D[~D.index.duplicated()]
c=[x for x in S if x.startswith('Tumor|') and n[x]>=20 and not x.endswith('Mast cells')]; ct=pd.Series([x.split('|')[2] for x in c],c)
cpm=S[c]/S[c].sum()*1e6; M=cpm.T.groupby(ct).mean().T; det=(D[c].T.groupby(ct).sum().T)/n[c].groupby(ct).sum()
top=M.idxmax(axis=1); srt=np.sort(M.values,1); ratio=srt[:,-1]/np.maximum(srt[:,-2],1e-9); dt=pd.Series([det.loc[g,t] for g,t in top.items()],top.index)
T=pd.DataFrame(dict(top=top,ratio=ratio,det=dt)); T=pd.concat([T,M.add_prefix('CPM ')],axis=1); T['expressed']=T.det>=.01
T['specific']=T.expressed&(T.ratio>=2)
A=pd.read_csv(RES+'/de_modelA.csv').drop_duplicates('symbol').set_index('symbol'); B=pd.read_csv(RES+'/de_modelB.csv').drop_duplicates('symbol').set_index('symbol')
sA,sB=A.sig.astype(bool),B.sig.astype(bool); up=A.log2FC>0
sets={'All tested genes':A.index,'Unadjusted stage genes':A.index[sA],'Lost after adjustment':A.index[sA&~sB],'  lost, up in late':A.index[sA&~sB&up],'  lost, down in late':A.index[sA&~sB&~up],'Kept after adjustment':A.index[sA&sB],'  kept, up in late':A.index[sA&sB&up],'  kept, down in late':A.index[sA&sB&~up],'New after adjustment':A.index[~sA&sB]}
types=['Epithelial cells','Stromal cells','Myeloids','T cells','B cells']; rows=[]
bg=T.reindex(A.index); bg=bg[bg.expressed==True]
for k,g in sets.items():
    t=T.reindex(g); m=t[t.expressed==True]; r=dict(set=k,genes=len(g),in_atlas=int(t.top.notna().sum()),expressed=len(m),specific=int(m.specific.sum()))
    for x in types: r[x]=int((m.top==x).sum()); r['% '+x]=100*(m.top==x).mean()
    r['% non-epithelial']=100*(m.top!='Epithelial cells').mean(); rows.append(r)
R=pd.DataFrame(rows); R.to_csv(RES+'/single_cell_sets.csv',index=False); pd.set_option('display.width',250,'display.max_columns',40); print(R.round(1).T)
def fx(a,b,typ,lab):
    a,b=T.reindex(a),T.reindex(b); a,b=a[a.expressed==True],b[b.expressed==True]; q=[[(a.top==typ).sum(),(a.top!=typ).sum()],[(b.top==typ).sum(),(b.top!=typ).sum()]]; o,p=stats.fisher_exact(q); return dict(comparison=lab,cell_type=typ,a=q[0][0],na=sum(q[0]),b=q[1][0],nb=sum(q[1]),odds_ratio=o,p=p)
tests=[]
lost,kept=sets['Lost after adjustment'],sets['Kept after adjustment']; rest=A.index[~sA]
for typ in types: tests+=[fx(lost,rest,typ,'lost vs not stage-associated'),fx(kept,rest,typ,'kept vs not stage-associated'),fx(lost,kept,typ,'lost vs kept')]
pd.DataFrame(tests).to_csv(RES+'/single_cell_tests.csv',index=False); print(pd.DataFrame(tests).to_string())
T.reindex(A.index).assign(set=np.select([sA&~sB,sA&sB,~sA&sB],['lost','kept','new'],'none')).to_csv(RES+'/single_cell_gene_map.csv')
print(T.reindex(['SPP1','PPBP','COMP','SFRP4','TNNC1','SFTA2','TACSTD2','MUC17','LPAR3','EPCAM','COL1A1']).round(2).to_string())
