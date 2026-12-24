import csv
import hashlib
import itertools
import json
import math
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np

import argparse

parser = argparse.ArgumentParser(description="Accumulate derived alleles and conservation-weighted components.")
parser.add_argument("species", choices=("sheep","goat"))
parser.add_argument("panel", type=Path)
parser.add_argument("samples", type=Path)
parser.add_argument("manifest", type=Path)
parser.add_argument("scores", type=Path)
parser.add_argument("cds", type=Path)
parser.add_argument("out", type=Path)
args = parser.parse_args()
species, prefix, out = args.species, args.panel, args.out
out.mkdir()
def table(path):
    with path.open(encoding='utf-8-sig') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))

meta = [r for r in table(args.samples) if r['species']==species]
manifest = [r for r in table(args.manifest) if r['species']==species]
chroms = {r['chromosome'] for r in manifest}
assert chroms and meta
assert len(manifest)==len(chroms) and chroms <= set(map(str,range(1,30 if species=='goat' else 27)))
def native(ext):
    return Path(str(prefix)+'.'+ext)
ids = [line.split()[1] for line in native('fam').read_text().splitlines()]
chosen = np.array([ids.index(r['sample_id']) for r in meta])
assert len(set(ids)) == len(ids) and len(set(chosen)) == len(chosen)
qc = Counter()
scores = {}
conflicts=set()
archive = args.scores
digest=hashlib.sha256()
with archive.open('rb') as handle:
    for raw in handle:
        digest.update(raw)
        fields=raw.split()
        if len(fields)!=5:
            qc['archive_bad_field_count']+=1
            continue
        key1,key2,chrom,pos,val=(field.decode() for field in fields)
        if chrom not in chroms: continue
        key=chrom+'_'+pos
        if key1!=key or key2!=key:
            conflicts.add(key)
            qc['archive_key_mismatch']+=1
            continue
        value=float(val)
        if not math.isfinite(value) or (key in scores and scores[key]!=value): conflicts.add(key)
        scores[key]=value
scores={key:val for key,val in scores.items() if val>2.5 and key not in conflicts}
qc['archive_gt2.5_nonconflicting']=len(scores)
with args.cds.open() as handle:
    cds={key for line in handle for key in line.split() if key in scores}
selected={}
for rec in manifest:
    chrom=rec['chromosome']; inp=Path(rec['input_dir']); anc=Path(rec['ancestry_dir'])
    assert json.loads((anc/'validation.json').read_text())['validated']
    with (inp/'site_mapping.tsv').open() as mapping,(anc/'run1.pvalues.txt').open() as posterior:
        assert mapping.readline().split()[11]=='BIM_row_1based'
        data=(fields for line in posterior if (fields:=line.split()) and fields[0]!='0')
        idx = 0
        for idx,(line,post) in enumerate(itertools.zip_longest(mapping,data),1):
            fields=line.split()
            assert int(fields[0])==idx==int(post[0]) and fields[1]==chrom
            key=chrom+'_'+fields[2]
            if key not in scores: continue
            counts=list(map(int,fields[5:9]));major='ACGT'[counts.index(max(counts))]
            prob=float(post[2]); confidence=max(prob,1-prob)
            if confidence<=0.7:continue
            ref,alt=fields[3:5]
            assert major in (ref,alt) and 0<=prob<=1
            aa=major if prob>=0.5 else (ref if alt==major else alt)
            offset=int(fields[11])
            assert offset not in selected
            selected[offset]=(key,ref,alt,aa,confidence,counts)
        qc['mapping_rows_chr'+chrom]=idx
width=(len(ids)+3)//4
decode=np.array([[(byte>>(2*offset))&3 for offset in range(4)] for byte in range(256)],dtype=np.uint8)
totals={(scope,cut):np.zeros((len(chosen),4)) for scope in ('autosomal','CDS') for cut in ('gt0.70','ge0.95')}
sites=Counter(); copies=Counter()
with native('bed').open('rb') as bed, native('bim').open('rb') as bim:
    assert bed.read(3)==bytes.fromhex('6c1b01')
    for idx,line in enumerate(bim,1):
        if idx not in selected: continue
        key,ref,alt,aa,conf,counts=selected.pop(idx)
        chrom,_,_,pos,a1,a2=line.decode().split()
        assert key==chrom+'_'+pos and {ref,alt}=={a1,a2}
        bed.seek(3+(idx-1)*width)
        gt=decode[np.frombuffer(bed.read(width),dtype='uint8')].ravel()[:len(ids)]
        assert len(gt)==len(ids) and not np.any(gt==1)
        dose=np.where(gt==2,1,np.where(gt==0,2*int(a1!=aa),2*int(a2!=aa)))
        assert dose.sum()==sum(counts)-counts['ACGT'.index(aa)]
        dosage=dose[chosen];hom=dosage==2;het=dosage==1;score=scores[key]
        for group,acc in totals.items():
            scope,cut=group
            if scope=='CDS' and key not in cds or cut=='ge0.95' and conf<0.95:continue
            acc[:,0]+=hom;acc[:,1]+=het;acc[:,2]+=hom*score;acc[:,3]+=het*score
            sites[group]+=1;copies[group]+=int(dosage.sum())
assert not selected and sites['autosomal','gt0.70']>0
with (out/'components.tsv').open('w') as handle:
    writer=csv.writer(handle,delimiter='\t',lineterminator='\n')
    writer.writerow(['species','sample_id','scope','confidence','sites','hom','het','hom_sum','het_sum'])
    for group,values in totals.items():
        assert int((2*values[:,0]+values[:,1]).sum())==copies[group]
        for row,(hom,het,hs,ts) in zip(meta,values):
            writer.writerow([species,row['sample_id'],*group,sites[group],int(hom),int(het),hs,ts])
(out/'validated.json').write_text(json.dumps(dict(species=species,chromosomes=sorted(chroms),score_source=str(archive),score_sha256=digest.hexdigest(),qc=dict(qc),sites={str(k):v for k,v in sites.items()}),indent=2))
