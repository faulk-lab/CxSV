#!/usr/bin/env python3
"""Classify the files that differ between the HG00318 whole-genome control run through the untagged
bundle 1d7222b69ccd and the run through the tagged panel-v1.4 bundle (post-tag check, 2026-12-15).
Reads PREFIX.files.tsv from compare_post_tag.py; for each differing file reports whether VCF record
bodies are identical (headers aside), whether text is identical after normalizing the work directory,
bundle id and commit, or the first differing lines. Writes
<REC>/comparison/control_full_genome.differing_files.tsv. Paths are those of the freya run. Stdlib only.
"""

import os,sys,re,gzip,hashlib,json
O='/mnt/sargasso1/CxSV/patient_test_runs/dosage_fix_v14_20261215/control/full_genome'
N='/mnt/sargasso1/CxSV/patient_test_runs/panel_v14_tag_20261215/control/full_genome'
rows=[l.rstrip('\n').split('\t') for l in open('/mnt/sargasso1/CxSV/patient_test_runs/panel_v14_tag_20261215/comparison/control_full_genome.files.tsv')][1:]
def norm(t):
    t=t.replace('/home/minknow/scratch/dosagefix/pc_full','<W>').replace('/home/minknow/scratch/v14tag/pc_full','<W>')
    t=t.replace('cxsv-bundle-20261214-1d7222b69ccd','<B>').replace('cxsv-bundle-20261215-cbe4ac1ec748','<B>')
    t=t.replace('1d7222b69ccdfbf3a6f1158af0f33045d89d9d92','<C>').replace('cbe4ac1ec7484b3d560533d27f1632d913c3d8af','<C>').replace('1d7222b69ccd','<C>').replace('cbe4ac1ec748','<C>')
    return t
out=[]
for p,s in rows:
    if s!='differs': 
        if s.startswith('only'): out.append((p,s,''))
        continue
    a,b=os.path.join(O,p),os.path.join(N,p)
    if p.endswith(('.pdf','.docx','.snf','.json')) and not p.endswith('scoring_params.json'):
        out.append((p,'binary/other','')); continue
    try:
        ta,tb=open(a,errors='replace').read(),open(b,errors='replace').read()
    except Exception as e:
        out.append((p,'unreadable',str(e))); continue
    if p.endswith('.vcf'):
        ba=[l for l in ta.splitlines() if not l.startswith('#')]; bb=[l for l in tb.splitlines() if not l.startswith('#')]
        hdr=[l for l in set(ta.splitlines())^set(tb.splitlines()) if l.startswith('#')]
        out.append((p,'vcf body identical' if ba==bb else 'VCF BODY DIFFERS', f'{len(ba)} records; header lines differing: '+';'.join(sorted({re.split('[=<]',h)[0] for h in hdr}))))
        continue
    if norm(ta)==norm(tb): out.append((p,'identical after path/bundle/commit normalization','')); continue
    la,lb=norm(ta).splitlines(),norm(tb).splitlines()
    d=[(x,y) for x,y in zip(la,lb) if x!=y][:2]
    out.append((p,'TEXT DIFFERS',f'{len(la)}/{len(lb)} lines; first: '+' || '.join(f'{x[:110]} -> {y[:110]}' for x,y in d)))
with open('/mnt/sargasso1/CxSV/patient_test_runs/panel_v14_tag_20261215/comparison/control_full_genome.differing_files.tsv','w') as fh:
    fh.write('path\tclass\tdetail\n')
    for r in out: fh.write('\t'.join(r)+'\n')
for r in out: print('\t'.join(r)[:330])
