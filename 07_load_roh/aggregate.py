import csv
import json
import math
import sys
from pathlib import Path
from collections import defaultdict
from statistics import median

if len(sys.argv) < 4:
    raise SystemExit("Usage: aggregate.py samples.tsv new_directory component_dir [...]")
out = Path(sys.argv[2])
out.mkdir()
def read(path):
    with path.open(encoding='utf-8-sig') as handle:
        return list(csv.DictReader(handle,delimiter='\t'))
def write(name,rows):
    with (out/name).open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
sample_rows = read(Path(sys.argv[1]))
meta = {(r['species'], r['sample_id']): r for r in sample_rows}
assert meta and len(meta) == len(sample_rows)
done=set()
combined=defaultdict(lambda:[0,0,0,0.,0.])
hashes=defaultdict(set)
for folder in map(Path, sys.argv[3:]):
    v = json.loads((folder/'validated.json').read_text())
    species = v['species']
    hashes[species].add(v['score_sha256'])
    pairs={(species,c) for c in v['chromosomes']}
    assert pairs.isdisjoint(done);done.update(pairs)
    seen=set()
    for r in read(folder/'components.tsv'):
        key=(species,r['sample_id'],r['scope'],r['confidence'])
        assert r['species']==species and key[:2] in meta and key not in seen
        seen.add(key)
        for index,col in enumerate(('sites','hom','het','hom_sum','het_sum')):
            combined[key][index]+=(int if index<3 else float)(r[col])
    assert len(seen)==4*sum(sp==species for sp,_ in meta)
assert done=={(sp,str(ch)) for sp,end in [('goat',29),('sheep',26)] for ch in range(1,end+1)} and all(len(h)==1 for h in hashes.values())
rows=[]
for (sp,identifier,scope,conf),(sites,hom,het,hs,ts) in sorted(combined.items()):
    assert hom+het<=sites and hs>=2.5*hom and ts>=2.5*het
    rows.append(dict(meta[sp,identifier],scope=scope,confidence=conf,n_callable_sites=sites,n_hom_derived=hom,n_het=het,n_derived_deleterious_alleles=2*hom+het,sum_hom_phyloP=hs,sum_het_phyloP=ts,mean_phyloP_carried_sites=(hs+ts)/(hom+het) if hom+het else 'NA',mean_phyloP_derived_copies=(2*hs+ts)/(2*hom+het) if 2*hom+het else 'NA',weighted_burden=hs/hom+0.5*ts/het if hom and het else 'NA'))
for row in rows:
    row['n_derived_deleterious_sites']=row['n_hom_derived']+row['n_het']
    row['copies_per_million_callable']=1e6*row['n_derived_deleterious_alleles']/row['n_callable_sites'] if row['n_callable_sites'] else 'NA'
main=[r for r in rows if r['scope']=='autosomal' and r['confidence']=='gt0.70']
assert len(main)==len(meta)
write('primary.tsv',main)
write('all_scopes.tsv',rows)
for species in ('goat','sheep'):
    write(species+'_individual_load.tsv',[r for r in main if r['species']==species])
summary=[]
for sp in ('sheep','goat'):
    for scope in ('autosomal','CDS'):
        for conf in ('gt0.70','ge0.95'):
            subset=[r for r in rows if (r['species'],r['scope'],r['confidence'])==(sp,scope,conf)]
            for category in ('wild','domestic','native','improved'):
                group=[r for r in subset if (category=='domestic' and not r['category'].lower().startswith('wild')) or r['category'].lower().startswith(category)]
                for metric in ('n_derived_deleterious_alleles','mean_phyloP_carried_sites','weighted_burden'):
                    values=[float(r[metric]) for r in group if r[metric]!='NA']
                    summary.append(dict(species=sp,scope=scope,confidence=conf,category=category,metric=metric,n=len(values),median=median(values) if values else 'NA',mean=sum(values)/len(values) if values else 'NA'))
write('group_descriptive.tsv',summary)
