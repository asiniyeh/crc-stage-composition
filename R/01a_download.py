"""01a_download.py - fetch every public input. Usage: python3 R/01a_download.py [data_raw]
GDC STAR counts and clinical data, cBioPortal MSI and treatment history, GDC slide review, Zenodo tumour-stroma ratios,
GEO series matrices and the GSE132465 single-cell atlas (summed per patient and cell type)."""
import os,sys,json,io,tarfile,time,gzip,urllib.request,concurrent.futures as cf
import numpy as np,pandas as pd
W=sys.argv[1] if len(sys.argv)>1 else 'data_raw'; os.makedirs(W,exist_ok=True); P=["TCGA-COAD","TCGA-READ"]
def retry(f,n=10):
    """Servers drop connections now and then: wait and try again (about 10 minutes in all)."""
    for k in range(n):
        try: return f()
        except Exception as e:
            if k==n-1: raise
            print('retry',k+1,type(e).__name__,flush=True); time.sleep(min(120,5*2**k))
def _post(ep,b): return urllib.request.urlopen(urllib.request.Request('https://api.gdc.cancer.gov/'+ep,data=json.dumps(b).encode(),headers={'Content-Type':'application/json'}),timeout=600).read()
def post(ep,b): return retry(lambda:_post(ep,b))
def get(u): return retry(lambda:urllib.request.urlopen(u,timeout=300).read())
def save(u,f):
    if os.path.exists(f): return
    retry(lambda:urllib.request.urlretrieve(u,f+'.part')); os.replace(f+'.part',f)
AL='cases.samples.portions.analytes.aliquots.submitter_id'
flt={"op":"and","content":[{"op":"in","content":{"field":"cases.project.project_id","value":P}},{"op":"=","content":{"field":"analysis.workflow_type","value":"STAR - Counts"}},{"op":"=","content":{"field":"data_type","value":"Gene Expression Quantification"}},{"op":"=","content":{"field":"access","value":"open"}}]}
h=json.loads(post('files',{"filters":flt,"size":2000,"fields":"file_id,file_name,cases.submitter_id,cases.project.project_id,"+AL}))['data']['hits']
m=pd.DataFrame([dict(id=x['file_id'],name=x['file_name'],patient=x['cases'][0]['submitter_id'],project=x['cases'][0]['project']['project_id'],aliquot=x['cases'][0]['samples'][0]['portions'][0]['analytes'][0]['aliquots'][0]['submitter_id']) for x in h]); m.to_csv(W+'/manifest.csv',index=False)
cf0={"op":"in","content":{"field":"project.project_id","value":P}}
json.dump(json.loads(post('cases',{"filters":cf0,"size":2000,"expand":"diagnoses,diagnoses.treatments,demographic,follow_ups"}))['data']['hits'],open(W+'/cases.json','w'))
ids=m.id.tolist(); cols={}; genes=None
os.makedirs(W+'/star',exist_ok=True)
def fetch(c):
    """One batch of STAR files. Finished batches are kept in star/, so an interrupted download resumes."""
    f=W+'/star/'+c[0]+'.pkl'
    if os.path.exists(f): return pd.read_pickle(f)
    def one():
        out={}; t=tarfile.open(fileobj=io.BytesIO(_post('data',{"ids":c})))
        for x in t.getmembers():
            if x.name.endswith('.tsv'): out[x.name.split('/')[0]]=pd.read_csv(t.extractfile(x),sep='\t',skiprows=1,usecols=['gene_id','gene_name','gene_type','unstranded','tpm_unstranded'])
        assert len(out)==len(c); return out
    out=retry(one); pd.to_pickle(out,f+'.part'); os.replace(f+'.part',f); return out
with cf.ThreadPoolExecutor(4) as ex:
    for out in ex.map(fetch,[ids[i:i+12] for i in range(0,len(ids),12)]):
        for i,d in out.items():
            d=d[d.gene_id.str.startswith('ENSG')]
            if genes is None: genes=d[['gene_id','gene_name','gene_type']].reset_index(drop=True)
            assert (d.gene_id.values==genes.gene_id.values).all(); cols[i]=(d.unstranded.values.astype('int32'),d.tpm_unstranded.values.astype('float32'))
np.stack([cols[i][0] for i in ids]).tofile(W+'/counts.i32'); np.stack([cols[i][1] for i in ids]).tofile(W+'/tpm.f32'); genes.to_csv(W+'/genes.csv',index=False)
B='https://www.cbioportal.org/api/studies/coadread_tcga_pan_can_atlas_2018/clinical-data?pageSize=100000&clinicalDataType='
d=pd.DataFrame(json.loads(get(B+'SAMPLE'))+json.loads(get(B+'PATIENT'))); k=['MSI_SCORE_MANTIS','MSI_SENSOR_SCORE','SUBTYPE','HISTORY_NEOADJUVANT_TRTYN','ANEUPLOIDY_SCORE']
d[d.clinicalAttributeId.isin(k)].pivot_table(index='patientId',columns='clinicalAttributeId',values='value',aggfunc='first').to_csv(W+'/cbio.csv')
s='samples.portions.slides.'; o=[]
for c in json.loads(post('cases',{"filters":cf0,"size":1000,"fields":"submitter_id,samples.submitter_id,"+",".join(s+x for x in ['section_location','percent_tumor_nuclei','percent_tumor_cells','percent_stromal_cells','percent_necrosis','percent_normal_cells'])}))['data']['hits']:
    for a in c.get('samples',[]):
        for p in a.get('portions',[]):
            for l in p.get('slides',[]): o.append(dict(patient=c['submitter_id'],sample=a['submitter_id'],**l))
pd.DataFrame(o).to_csv(W+'/slides.csv',index=False)
open(W+'/tsr.csv','wb').write(get(json.loads(get('https://zenodo.org/api/records/6457559'))['files'][0]['links']['self']))
G='https://ftp.ncbi.nlm.nih.gov/geo/'; A='GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz'; U='GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz'
for u in ["platforms/GPLnnn/GPL570/annot/GPL570.annot.gz","series/GSE39nnn/GSE39582/matrix/GSE39582_series_matrix.txt.gz","series/GSE17nnn/GSE17536/matrix/GSE17536_series_matrix.txt.gz","series/GSE132nnn/GSE132465/suppl/"+A,"series/GSE132nnn/GSE132465/suppl/"+U]: save(G+u,W+'/'+u.split('/')[-1])
a=pd.read_csv(W+'/'+A,sep='\t').set_index('Index'); fh=gzip.open(W+'/'+U,'rt'); cells=[x.strip('"') for x in fh.readline().rstrip('\n').split('\t')][1:]; a=a.loc[cells]
lab,ix=np.unique((a.Class+'|'+a.Patient+'|'+a.Cell_type).values,return_inverse=True); S=[];D=[];gn=[]
for l in fh:
    j=l.index('\t'); gn.append(l[:j].strip('"')); v=np.fromstring(l[j+1:],sep='\t',dtype='float32'); S.append(np.bincount(ix,v,len(lab))); D.append(np.bincount(ix,v>0,len(lab)))
pd.DataFrame(np.array(S),gn,lab).to_csv(W+'/sc_pb_sum.csv.gz'); pd.DataFrame(np.array(D),gn,lab).to_csv(W+'/sc_pb_det.csv.gz'); pd.Series(np.bincount(ix),lab).to_csv(W+'/sc_ncell.csv')
