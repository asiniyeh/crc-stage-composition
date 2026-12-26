"""Flatten the GDC case JSON to the fields used by 01b_clean.R."""
import json,sys,csv,os
raw=sys.argv[1]; out=[]
for c in json.load(open(raw+'/cases.json')):
    D=[d for d in c.get('diagnoses',[]) if d.get('diagnosis_is_primary_disease') in (True,'true',None)] or c.get('diagnoses',[]) or [{}]
    D=[d for d in D if d.get('ajcc_pathologic_stage')] or D
    d=D[0]; m=c.get('demographic',{}) or {}
    fu=[x.get('days_to_follow_up') for x in c.get('follow_ups',[]) if x.get('days_to_follow_up') is not None]
    lf=d.get('days_to_last_follow_up'); lf=lf if lf is not None else (max(fu) if fu else None)
    out.append([c['submitter_id'],d.get('ajcc_pathologic_stage'),m.get('vital_status'),m.get('days_to_death'),lf,m.get('age_at_index'),m.get('gender') or m.get('sex_at_birth'),d.get('tissue_or_organ_of_origin')])
w=csv.writer(open(raw+'/tcga_clinical.csv','w')); w.writerow('submitter_id ajcc_pathologic_stage vital_status days_to_death days_to_last_follow_up age_at_index gender tissue_or_organ_of_origin'.split()); w.writerows(out)
