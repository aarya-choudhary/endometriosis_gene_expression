"""Independent Python count check for reconstructing the interactive R mapping.

This is a development validation aid, not a replacement for running the R file.
"""
import gzip
import io
import re
import pandas as pd
from pathlib import Path

ROOT=Path(__file__).resolve().parent.parent
U=ROOT/'upload'
hg=pd.read_csv(U/'hgnc_complete_set.txt',sep='\t',dtype=str,low_memory=False)
hg=hg[hg.status=='Approved'].copy()
approved=set(hg.symbol)
old={}
for row in hg.itertuples(index=False):
    for field in ('prev_symbol','alias_symbol'):
        val=getattr(row,field)
        if isinstance(val,str):
            for oldsym in val.split('|'):
                oldsym=oldsym.strip()
                if oldsym:old.setdefault(oldsym,set()).add(row.symbol)
old={k:next(iter(v)) for k,v in old.items() if len(v)==1}
ref={}
for row in hg.itertuples(index=False):
    val=getattr(row,'refseq_accession')
    if isinstance(val,str):
        for acc in val.split('|'):
            acc=re.sub(r'\.\d+$','',acc.strip())
            if acc:ref.setdefault(acc,set()).add(row.symbol)
ref={k:next(iter(v)) for k,v in ref.items() if len(v)==1}

def symbol(s, multi_repeat=True):
    if not isinstance(s,str) or not s.strip() or s.strip()=='N/A':return None,'blank'
    vals={t.strip() for t in s.split('///') if t.strip()}
    if len(vals)!=1:return None,'multiple'
    v=next(iter(vals))
    if v in approved:return v,'exact'
    if v in old:return old[v],'older'
    return None,'absent_or_ambiguous'

def summarise(df, label, expected):
    assigned=df[df.approved_gene.notna()].copy()
    sizes=assigned.groupby('approved_gene').size()
    conflicting=assigned.groupby('approved_gene').logFC.agg(lambda x:(x>0).any() and (x<0).any())
    conflict_genes=set(conflicting[conflicting].index)
    stable=assigned[~assigned.approved_gene.isin(conflict_genes)].copy()
    stable=stable.sort_values(['approved_gene','P.Value','ID']).drop_duplicates('approved_gene')
    result=(len(df),len(assigned),len(df)-len(assigned),len(sizes),len(conflict_genes),len(assigned[assigned.approved_gene.isin(conflict_genes)]),len(stable),int((stable.logFC>0).sum()),int((stable.logFC<0).sum()))
    print(label,'qual/mapped/unresolved/distinct/conflict_genes/conflict_rows/final/up/down',result,'expected',expected)
    assert result == expected, (label, result, expected)
    print('conflicts:',sorted(conflict_genes))
    return stable

for name,exp in [('GSE11691',(1546,1405,141,1173,2,4,1171,710,461)),
                 ('GSE25628',(1198,1109,89,928,0,0,928,494,434))]:
    d=pd.read_csv(U/f'{name}.top.table.tsv',sep='\t',dtype={'ID':str},low_memory=False)
    d=d[(d['P.Value']<.05)&(d.logFC.abs()>1)].copy()
    choices=[symbol(x) for x in d['Gene.symbol']]
    d['approved_gene']=[x[0] for x in choices]
    print(name,'label-rule counts',pd.Series([x[1] for x in choices]).value_counts().to_dict())
    globals()[name.replace('GSE','stable_')]=summarise(d,name,exp)

with gzip.open(U/'GPL7304_family.soft.gz','rt') as handle:
    for ln in handle:
        if ln.rstrip()=='!platform_table_begin':break
    buf=[]
    for ln in handle:
        if ln.rstrip()=='!platform_table_end':break
        buf.append(ln)
plat=pd.read_csv(io.StringIO(''.join(buf)),sep='\t',dtype=str,low_memory=False,keep_default_na=False)
print('GPL7304',plat.shape,plat.columns.tolist())
d=pd.read_csv(U/'GSE12768.top.table.tsv',sep='\t',dtype={'ID':str},low_memory=False)
d=d[(d['P.Value']<.05)&(d.logFC.abs()>1)].copy()
d=d.merge(plat[['ID','GENE SYMBOL']],on='ID',validate='one_to_one')
mapped=[symbol(x) for x in d['GENE SYMBOL']]
d['platform_gene']=[x[0] for x in mapped]
d['ref_gene']=d.ID.map(ref)
conflict=d.platform_gene.notna()&d.ref_gene.notna()&(d.platform_gene!=d.ref_gene)
rescued=d.platform_gene.isna()&d.ref_gene.notna()
d['approved_gene']=d.platform_gene.where(~conflict)
d.loc[rescued,'approved_gene']=d.loc[rescued,'ref_gene']
print('GSE12768 platform rules',pd.Series([x[1] for x in mapped]).value_counts().to_dict())
print('GSE12768 ref assign',int(d.ref_gene.notna().sum()),'rescued',int(rescued.sum()),'conflicts',d.loc[conflict,['ID','platform_gene','ref_gene']].to_dict('records'))
stable_12768=summarise(d,'GSE12768',(4984,4175,809,2615,3,8,2612,1274,1338))
for filename in ['four_series_primary_overlap_134.csv','four_series_sensitivity_8v8_overlap_94.csv']:
    export=pd.read_csv(U/filename)
    for study,stable in [('GSE12768',stable_12768),('GSE11691',stable_11691)]:
        mine=stable.set_index('approved_gene')
        selected=export.set_index('approved_gene')
        assert (mine.loc[selected.index,'ID'].astype(str).values==selected[f'{study}_probe'].astype(str).values).all(),(filename,study,'probe')
        assert (abs(mine.loc[selected.index,'logFC'].values-selected[f'{study}_logFC'].values)<.0003).all(),(filename,study,'FC')
    if filename.startswith('four_series_primary'):
        mine=stable_25628.set_index('approved_gene')
        selected=export.set_index('approved_gene')
        assert (mine.loc[selected.index,'ID'].astype(str).values==selected['GSE25628_probe'].astype(str).values).all(),(filename,'GSE25628','probe')
        assert (abs(mine.loc[selected.index,'logFC'].values-selected['GSE25628_logFC'].values)<.0003).all(),(filename,'GSE25628','FC')
    print('Representative probes agree with saved export:',filename)
