"""EF selected-model extension. Run from the standalone repository root."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv, hashlib, io, math, re, statistics
from collections import defaultdict
from functools import lru_cache
import os, subprocess, sys
from Bio import SeqIO, Phylo

H=Path(os.environ.get('EF_ORIGIN','external/archive'))/'runs'
D=H/'EF_structure'
Q=H/'research2'
F=Q/'seq'
T=Q/'fixed'
M=D/'mafft/aligned'
X=Path('external')
C60='LG+C60+F+G4'
masks=['C_core','D_confident','E_MAFFT50','E_MAFFT80']+[f'drop_bin{i}' for i in range(1,7)]+['high_occupancy','I_II_shared','B_GTPase','II_only','I_core','II_core','core_complement','C_terminal','through_II']
inputs={key:(D/key/'aln',D/'topo') for key in masks}
inputs.update(mafft=(M,T),screen=(Q/'screen.fa',Q/'screen.nwk'),free=(F,None),LGtree=(F,Q/'free/fit.treefile'))
inputs["paired"]=(X/"ef60_paired.fa",H/"EF_iq/LG+F+G4_paired/topo")
inputs["mafftLG"]=(M,T)
inputs["tight115"]=(D/"C_core/aln",X/"ef60_C_core.treefile")
inputs["tight112"]=(D/"D_confident/aln",X/"ef60_D_confident.treefile")
inputs["tightBin2"]=(D/"drop_bin2/aln",X/"ef60_drop_bin2.treefile")
inputs["tightBin5"]=(D/"drop_bin5/aln",X/"ef60_drop_bin5.treefile")
for key in ("I_core","II_core","C_terminal"):
    inputs["tight_"+key]=(D/key/"aln",X/("ef60_"+key+".treefile"))
inputs.update(copies=(F,None),sides=(F,None))
for tag in ("without_rice_1","canonical_rice_1"):
    inputs[tag]=inputs[tag+"LG"]=(X/(tag+".fa"),X/(tag+".nwk"))
def prefix(key):
    return X/('ef60_'+key)
def launch(key):
    aln,tree=inputs[key]
    if not aln.exists() and key=='paired':
        seq=SeqIO.to_dict(SeqIO.parse(F,'fasta'))
        SeqIO.write([v for n,v in seq.items() if n[:-1]+str(3-int(n[-1])) in seq],aln,'fasta-2line')
    if "rice_1" in key and not aln.exists():
        import csv
        seq=SeqIO.to_dict(SeqIO.parse(F,"fasta"))
        ref=Phylo.read(T,"newick")
        if key.startswith("without"):
            del seq["Oryza_sativa_1"]
            ref.prune("Oryza_sativa_1")
        else:
            from Bio.Seq import Seq
            rows=csv.DictReader((H.parent/"results/EF_descendant_projection.tsv").open(),delimiter="\t")
            seq["Oryza_sativa_1"].seq=Seq(next(row["projected"] for row in rows if row["accession"]=="O64937"))
        SeqIO.write(seq.values(),aln,"fasta-2line")
        Phylo.write(ref,tree,"newick",plain=True)
    p=prefix(key)
    if p.with_suffix('.iqtree').exists() and p.with_suffix('.treefile').exists() and 'Total wall-clock time used:' in p.with_suffix('.log').read_text():
        return
    if p.with_suffix('.log').exists() and not p.with_suffix('.ckp.gz').exists():
        raise RuntimeError(f'Inspect incomplete job {key} before rerunning. No checkpoint.')
    cmd=[os.environ.get('IQTREE','iqtree'),'-s',str(aln),'-m','LG+F+G4' if key.endswith("LG") else C60,'-seed','927731' if key.startswith('tight') else ('127731' if tree else '223401'),'-keep-ident','-pre',str(p)]
    cmd+=['-te',str(tree)] if tree else ['-ninit','10','-ntop','3','-nbest','2','-n','12']
    if key in ('copies','sides'):
        cmd+=['-g',str(Q/(key+'.nwk'))]
    if key.startswith("tight"):
        cmd+=["-me","0.0001"]
    with p.with_suffix('.console').open('w') as out:
        result=subprocess.run(cmd,stdout=out,stderr=subprocess.STDOUT)
    result.check_returncode()
    print(key,result.returncode,flush=True)
if __name__=='__main__' and 'fit' in sys.argv:
    with ThreadPoolExecutor(int(os.environ.get('JOBS','4'))) as pool:
        list(pool.map(launch,sys.argv[2:] or inputs))



SUP=Path('supplementary/tables')
TREES=Path('03_PHYLOGENETICS')
BUNDLE=TREES/'EF_robustness.nwk'
OUT=SUP/'S50.tsv'
LG='LG+F+G4'
def readtab(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
def table(n):
    return readtab(SUP/f'S{n:02}.tsv')
def seqs(p):
    return {r.id:str(r.seq).upper() for r in SeqIO.parse(p,'fasta')}
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
tips={a['tip']:a for a in table(2) if a['family'].startswith('EF_')}
observed=set(tips)
names={a['tip']:a for a in table(18) if a['family'].startswith('EF_')}

def read_tree(s):
    return Phylo.read(io.StringIO(s.replace(': ',':')),'newick')

def metric(s,keep,weight='pooled'):
    """Identify bipartitions from descendant sets, check distances via a second traversal."""
    tree=read_tree(s)
    allnames={t.name for t in tree.get_terminals()}
    assert len(allnames)==len(tree.get_terminals()) and keep<=allnames
    if len(tree.root)==2:
        tree.root_with_outgroup(tree.get_terminals()[0])
    sets={}
    for v in tree.find_clades(order='postorder'):
        sets[v]={v.name} if v.is_terminal() else set().union(*(sets[c] for c in v))
    splits={frozenset(side) for group in sets.values() for side in (group,allnames-group)}
    one={n for n in allnames if n.endswith('_1')}
    assert all(n.endswith('_2') for n in allnames-one)
    groups=[{n for n in keep&observed if n.endswith(str(i)) and tips[n]['side']==d}
            for i in (1,2) for d in ('AE','B')]
    restricted={frozenset(group&keep) for group in splits}
    row={'copy_split':one in splits,'AE1_B1_AE2_B2':''.join(str(int(g in restricted)) for g in groups)}
    if one not in splits:
        return row
    candidates=[(v,c) for v in tree.find_clades() for c in v if sets[c] in (one,allnames-one)]
    (left,right),=candidates
    if sets[right]==one:
        left,right=right,left
    graph=defaultdict(dict)
    for v in tree.find_clades():
        for c in v:
            graph[v][c]=graph[c][v]=c.branch_length
    edge=graph[left][right]
    post={}
    for node,other in [(left,right),(right,left)]:
        stack=[(node,other,0)]
        while stack:
            v,prev,dist=stack.pop()
            if v.is_terminal() and v.name in keep:
                post[v.name]=dist
            stack.extend((w,v,dist+b) for w,b in graph[v].items() if w!=prev)
    assert set(post)==keep
    means=[statistics.mean(d for n,d in post.items() if n.endswith(i)) for i in ('1','2')]
    pooled=statistics.mean(post.values())
    equal=statistics.mean(means)
    mean={'pooled':pooled,'copies':equal}
    if weight not in mean:
        groups=defaultdict(list)
        for n,d in post.items():
            t=names[n]
            if weight=='domains' and t['domain'] not in ['Bacteria','Archaea']:
                continue
            groups[(t['copy'],t['domain'] if weight=='domains' else t['side'])].append(d)
        mean.update(median=statistics.median(post.values()),
                    balanced=sum(post[n]*float(names[n]['weight']) for n in keep)/sum(float(names[n]['weight']) for n in keep))
        mean[weight]=mean.get(weight,statistics.mean(map(statistics.mean,groups.values())))
    v=mean[weight]
    row.update(E=edge,pre=edge/2,P=v,R=edge/(2*v),pct_R=100*(edge/(2*v)),
               mean1=means[0],mean2=means[1],equal_copy_R=edge/(2*equal))
    return row

def archive():
    bv=X/'in_p2.BV'
    if not bv.exists():
        bv=H.parent/next(a['path'] for a in table(20) if 'in_p2.BV' in a['path'])
    assert sha(bv)==next(a['sha256'] for a in table(20) if 'in_p2.BV' in a['path'])
    return bv.read_text().split(';')[0].strip()[3:].strip()+';'

def metadata(p):
    report=p.with_suffix('.iqtree').read_text()
    def value(k):
        m=re.search(k+r':\s*([-+0-9.eE]+)',report)
        return float(m[1]) if m else ''
    weights=list(map(float,re.findall(r'(?m)^\s+\d+\s+LG\+\S+\s+1.0000\s+([0-9.]+)',report)))
    result=dict(version=report.splitlines()[0],alpha=value('Gamma shape alpha'),lnL=value('Log-likelihood of the tree'),
                weight_count=len(weights),printed_zeros=weights.count(0.0),empirical=weights[0] if weights else '',
                max_weight=max(weights) if weights else '',effective=effective(weights) if weights else '',
                weights=','.join(f'{v:.4f}' for v in weights))
    log=next((f for f in [p.with_suffix('.log'),p.parent/'console',p.with_suffix('.console')] if f.exists()),None)
    if log:
        txt=log.read_text()
        result['iterations']=','.join(re.findall(r'Parameters optimization took (\d+) rounds',txt))
        result['weight_warning']='mixture weights' in txt
        result['command']=next((l.split('iqtree ')[-1] for l in txt.splitlines() if l.startswith('Command:')),'')
        if p.parent==X:
            assert 'Total wall-clock time used:' in txt and 'ERROR:' not in txt
            assert result['lnL'] and result['alpha']
            assert '-keep-ident' in result['command']
        scores=[float(v) for v in re.findall(r'(?m)^\d+\. (?:Current|Initial) log-likelihood: ([-.0-9]+)',txt)]
        result['near_zero_internal']=sum(map(int,re.findall(r'WARNING: (\d+) near-zero internal branches',report)))
        result['report_sha256']=sha(p.with_suffix('.iqtree'))
        result['runtime_s']=re.search(r'Total wall-clock time used: ([.0-9]+)',txt)[1] if 'Total wall-clock time used:' in txt else ''
        result['epsilon']=','.join(re.findall(r'epsilon = ([0-9.]+)',txt))
        result['actual_seed']=re.search(r'Random seed number: (\d+)',report)[1] if 'Random seed number:' in report else ''
        result['command']=re.sub(r'^.*? -s ', '-s ',result['command'])
        result['build']=re.search(r'built (.*)',txt.splitlines()[0])[1] if 'built ' in txt.splitlines()[0] else ''
        result['terminal_lnL_step']=scores[-1]-scores[-2] if len(scores)>1 and '-te ' in result['command'] else ''
        if p.parent==X:
            assert 'Optimal log-likelihood:' in txt or 'BEST SCORE FOUND' in txt
            result['log_sha256']=sha(log)
            result['exit_code']=0  # extension launcher required success and a complete report
            if '-te ' in result['command']:
                assert not any(b<a-.002 for a,b in zip(scores,scores[1:])),p
    return result

def effective(weights):
    return math.exp(-sum(w/sum(weights)*math.log(w/sum(weights)) for w in weights if w))

def preview():
    for p in sorted(X.glob('ef60_*.iqtree')):
        if not p.with_suffix('.treefile').exists():continue
        s=p.with_suffix('.treefile').read_text()
        r=metric(s,{v.name for v in read_tree(s).get_terminals()})
        print(p.stem, *(round(x,5) if isinstance(x,float) else x for x in [r.get('pct_R'),r.get('E'),r.get('P'),r['AE1_B1_AE2_B2'],metadata(p)['alpha'],metadata(p)['printed_zeros']]))
if __name__=='__main__' and 'preview' in sys.argv:
    preview()

def reconstruct():
    source=seqs(F)
    assert source==seqs(X/'2_LG/seq') and set(source)==observed
    assert set(seqs(M))==observed
    assert seqs(inputs['screen'][0])=={k:v for k,v in source.items() if k not in table(25)[0]['excluded'].split(',')}
    assert seqs(inputs['paired'][0])=={k:v for k,v in source.items() if k[:-1]+str(3-int(k[-1])) in source}
    assert seqs(D/'C_core/aln')==seqs(D/'C_core_C20/aln')
    assert {k:v.replace('-','') for k,v in seqs(M).items()}=={k:v.replace('-','') for k,v in source.items()}
    annotations=table(3)
    archived=table(4)
    outputs=[]
    bundle=[]
    seen={}
    def add(key,model,aln,base,top='fixed upstream',origin='archived',ref='',expected=None,tree=None,
            keep=None,rule='pooled',program='IQ-TREE',raw='',notes=''):
        n=len(outputs)
        report={}
        if raw:
            s=raw
        else:
            s=tree.read_text().strip() if tree else base.with_suffix('.treefile').read_text().strip()
            if base is not None:
                report=metadata(base)
                log=base.with_suffix('.iqtree').read_text()
                assert model in log or ('+' in model and model.split('+')[1]+'pi1' in log),(key,model)
                if 'C60' in model:assert report['weight_count']==61
        actual=tree or (base.with_suffix('.treefile') if base else None)
        if actual and actual.exists() and actual.is_relative_to(TREES):
            loc=str(actual)
        else:
            if s not in seen:
                bundle.append(s)
                seen[s]=len(bundle)
            loc=f'{BUNDLE}:{seen[s]}'
        seq=seqs(aln) if isinstance(aln,Path) else aln
        if report:
            match=re.search(r'Input data: (\d+) sequences with (\d+) amino-acid sites',log)
            if match:
                assert (int(match[1]),int(match[2]))==(len(seq),len(next(iter(seq.values())))),key
        assert len(set(map(len,seq.values())))==1
        tips={v.name for v in read_tree(s).get_terminals()}
        if keep is None:keep=set(seq)
        assert tips==set(seq),(key,tips-set(seq),set(seq)-tips)
        result=metric(s,keep,rule)
        if expected is not None:
            assert abs(result['R']-float(expected))<1e-10,(key,model,expected,result['R'])
        if 'R' in result:
            for length in ['E','P','R']:
                assert math.isfinite(result[length]) and result[length]>0
        if top=='fixed upstream' and tips==observed:
            assert splits(s)==splits(T.read_text()),key
        if key=='LGtree':
            assert splits(s)==splits((Q/'free/fit.treefile').read_text())
        if key in ('paired','screen','without_rice_1','canonical_rice_1'):
            assert splits(s)==pruned(tips)
        provenance=str(actual) if actual else notes
        row=dict(analysis=key,alignment=str(aln) if isinstance(aln,Path) else 'EF_original',tips=len(keep),
                 tree_tips=len(tips),sites=len(next(iter(seq.values()))),topology=top,model=model,
                 weighting=rule,**result,source=origin,program=program,table=ref,tree=loc,
                 source_file=provenance,tree_sha256=hashlib.sha256(s.encode()).hexdigest(),
                 alignment_sha256=hashlib.sha256(''.join(k+' '+seq[k]+'\n' for k in sorted(seq)).encode()).hexdigest(),
                 status='report complete' if report else 'retained tree',**report)
        if seq and not raw:
            row['blank_rows']=sum(not v.strip('-') for v in seq.values())
            assert not row['blank_rows']
            row['patterns']=int(re.search(r'Number of distinct site patterns: (\d+)',log)[1]) if 'Number of distinct site patterns:' in log else ''
        use_model=key.startswith('archive_') or key.startswith('codeml_')
        if not use_model:
            row['empty_tips_in_P']=0
        elif rule=='pooled':
            row['empty_tips_in_P']=len(keep-observed)
        if key in ('without_rice_1','canonical_rice_1'):
            assert len(keep)==197-int(key.startswith('without'))
        outputs.append(row)
        return row
    full={}
    for rec in table(34):
        if rec['part']!='2' or rec['fold']!='-1':continue
        model=rec['spec']
        m=rec['model'].split('+')[-1]
        tree=Path(rec['tree'])
        iq=H/'EF_iq'/(model+'_full') if m in ('LG','C20') else Q/m
        fit=iq/'fit'
        assert splits(tree.read_text())==splits(fit.with_suffix('.treefile').read_text())
        full[model]=add('full',model,F,fit,ref='S5 S6 S34',expected=rec['R'],tree=tree)
        full[model]['source_file']=str(fit.with_suffix('.treefile'))
        assert abs(metric(fit.with_suffix('.treefile').read_text(),observed)['R']-float(rec['R']))<1e-10
        add('full',model,F,fit,ref='S5 S34',tree=tree,rule='copies')
        if m in ('LG','C20'):
            p=X/('2_'+rec['model'])/'fit'
            add('standalone_refit',model,F,p,origin='standalone refit',ref='S21',tree=TREES/('2_'+rec['model']+'.nwk'))
    for rec in archived[1:]:
        key=rec['subset']
        sub=D/key
        if not key.startswith('E_MAFFT'):
            mask=[a[key.removesuffix('_C20')]=='True' for a in annotations]
            assert seqs(sub/'aln')=={n:''.join(c for c,k in zip(v,mask) if k) for n,v in source.items()},key
        else:
            seq=seqs(M)
            cutoff=int(key[-2:])/100
            mask=[all(statistics.mean(v[j]!='-' for n,v in seq.items() if n.endswith(i))>=cutoff for i in '12') for j in range(len(next(iter(seq.values()))))]
            assert seqs(sub/'aln')=={n:''.join(c for c,k in zip(v,mask) if k) for n,v in seq.items()}
        label=key.removesuffix('_C20')
        row=add(label,rec['model'],sub/'aln',sub/'fit',ref='S4',expected=rec['rho'],tree=TREES/(key+'.nwk'))
        row['source_file']=str(sub/'fit.treefile')
        assert abs(row['E']-float(rec['pre_total']))<1e-9 and abs(row['P']-float(rec['post']))<1e-10
        assert abs(metric((sub/'fit.treefile').read_text(),observed)['R']-row['R'])<1e-11
    for rec in table(11)[1:3]:
        key=rec['filter']
        fit=H/'EF_iq'/(LG+'_'+key)/'fit'
        aln=inputs['paired'][0] if key=='paired' else D/'E_MAFFT80/aln'
        if key!='paired':
            mask=[all(statistics.mean(v[j]!='-' for n,v in source.items() if n.endswith(i))>=.8 for i in '12') for j in range(232)]
            aln={n:''.join(c for c,k in zip(v,mask) if k) for n,v in source.items()}
            assert aln==seqs(D/'high_occupancy/aln')
        row=add(key,LG,aln,fit,ref='S11 S17',expected=rec['rho'])
        if key!='paired':row['alignment']='original per-copy >=80%'
    for rec in table(6):
        tag=rec['fit']
        if tag in ['LG','C10','C20','C40','C60']:continue
        base=H/'EF_iq/WAG+F+G4_full' if tag=='WAG' else Q/tag
        top={'free':'LG search','free2':'LG search second seed','freeC20':'fixed on LG search','sides':'LG four-group constraint','copies':'LG copy constraint','WAG':'fixed upstream'}[tag]
        key={'free':'free','freeC20':'LGtree','WAG':'full'}.get(tag,tag)
        tree=TREES/(tag+'.nwk')
        row=add(key,{'WAG':'WAG+F+G4','freeC20':'LG+C20+F+G4'}.get(tag,LG),F,base/'fit',top,ref='S6 S10',expected=rec['rho'],tree=tree if tree.exists() else None)
        if tag=='WAG':full[row['model']]=row
    add('screen',LG,inputs['screen'][0],Q/'screen/fit',ref='S25',expected=table(25)[0]['rho'])
    for key in ('without_rice_1','canonical_rice_1'):
        rec=next(a for a in readtab(H.parent/'results/EF_rice_refits.tsv') if a['scenario']==key)
        add(key,LG,inputs[key][0],prefix(key+'LG'),origin='new LG replay',ref='upstream EF_rice_refits',expected=rec['rho'])
    supplied=archive()
    allnames={v.name for v in read_tree(supplied).get_terminals()}
    for rec in table(12):
        if rec['family']!=next(iter(tips.values()))['family']:continue
        keep=allnames if rec['subset']=='all' else {n for n in tips if float(tips[n]['occupancy'])>=(.5 if rec['subset'].startswith('half') else 0)}
        add('archive_'+rec['subset'],LG,dict.fromkeys(allnames,'-'*232),None,'published lengths','upstream','S5 S12 S18 S19',rec['rho'],keep=keep,rule=rec['stat'],program='published CODEML',raw=supplied,notes='S20 in_p2.BV first Newick')
        outputs[-1].update(alignment='S20 EF p2',alignment_sha256=table(20)[1]['sha256'])
    for i,base in enumerate(['lg','wag','LGconstant']):
        path=H/'EF_cod'/base/'tmp0001.out'
        s=next(line.strip() for line in path.read_text().splitlines() if line.strip().startswith('(') and 'Methanocaldococcus' in line and ':' in line)
        for rec in table(17)[4+2*i:6+2*i]:
            add('codeml_'+rec['filter'],rec['model'],dict.fromkeys(allnames,'-'*232),None,'fixed upstream','archived','S17',rec['rho'],keep=observed if rec['filter']=='observed_paths' else allnames,program=rec['program'],raw=s,notes=str(path))
            outputs[-1].update(alignment='S20 EF p2',alignment_sha256=table(20)[1]['sha256'])
    for key,(aln,tree) in inputs.items():
        if key.endswith('LG'): continue
        p=prefix(key)
        if not p.with_suffix('.iqtree').exists() or 'Total wall-clock time used:' not in p.with_suffix('.log').read_text():
            print('pending',key)
            continue
        top={'free':'C60 search','LGtree':'fixed on LG search','copies':'C60 copy constraint','sides':'C60 four-group constraint'}.get(key,'fixed upstream')
        row=add(key,C60,aln,p,top,origin='new',ref='S50')
        if key=='high_occupancy':
            add('shared80',C60,aln,p,top,origin='reused identical mask',ref='S11 S50')
        if key in ('copies','sides'):
            assert '-g' in row['command'] and '-te' not in row['command']
        if key=='free':
            assert not set(row['command'].split()) & {'-te','-t','-g','-blfix'}

    add('mafft',LG,M,prefix('mafftLG'),origin='new',ref='S50')
    for r in outputs:
        if 'R' not in r: continue
        baseline=full.get(r['model'])
        if baseline:
            ref=baseline['equal_copy_R'] if r['weighting']=='copies' else baseline['R']
            r.update(full_R=ref,delta_pp=100*(r['R']-ref),relative_to_full=r['R']/ref)
    for r in outputs:
        key=r['analysis']
        if key=='standalone_refit':
            r['source_file']=r['tree']
        if key=='full' and r['model'] in (LG,'LG+C20+F+G4') and r['weighting']=='pooled':
            r['table']+=' S11 S17'
            if r['model']==LG:
                r['table']+=' S4'
        if key.startswith('drop_bin'):
            skip=[int(x['site']) for x in table(3) if x[key]=='False']
            assert skip==list(range(min(skip),max(skip)+1))
            r['omitted']=f'{min(skip)}-{max(skip)}'
        if r.get('E'):
            r['edge_at_10']=r['E']>=9.99999
        for field in ('alignment','source_file','command'):
            if field in r:
                r[field]=r[field].replace(str(H.parent)+'/','H/')
        if key.startswith('archive_'):
            r['source_file']='S20 in_p2.BV first Newick'
        if r['source']=='new LG replay':
            r['table']='S50 and EF_rice_refits.tsv'
        if key.startswith('tight'):
            r['topology']='fixed upstream, tighter restart'
        if key=='free' and r['model']==C60:
            r['table']='S50'
        if r['analysis']=='screen':
            assert set(seqs(inputs['screen'][0]))==observed-set(table(25)[0]['excluded'].split(','))
        if key=='high_occupancy':
            assert r['sites']==221
        if r['model']==C60:
            assert '1.6.12' in r['version']
        if not r.get('copy_split'):
            assert key in ('free','sides','copies','free2')
        if key in ('copies','sides') and r['model']==C60:
            target=(Q/(key+'.nwk')).read_text()
            assert splits(target)<=splits(bundle[int(r['tree'].split(':')[-1])-1])
        if key.startswith('tight'):
            assert '-me 0.0001' in r['command']
        if key=='free' and r['model']==C60:
            assert 'external/ef60_free' in r['command']
        if key=='paired':
            assert r['tips']==152
        if key=='mafft':
            assert r['sites']==234
    return outputs,bundle

@lru_cache(None)
def splits(s):
    t=read_tree(s)
    allnames={v.name for v in t.get_terminals()}
    groups={}
    for v in t.find_clades(order='postorder'):
        groups[v]={v.name} if v.is_terminal() else set().union(*(groups[c] for c in v))
    return {frozenset(min((a,allnames-a),key=lambda g:(len(g),sorted(g)))) for a in groups.values() if a and a!=allnames}

def pruned(names):
    t=Phylo.read(T,'newick')
    for k in observed-names:t.prune(k)
    out=io.StringIO()
    Phylo.write(t,out,'newick',plain=True)
    return splits(out.getvalue())

def assess(r,bundle):
    """Keep incompatible tree lengths auditable without counting them as strict LUCA estimates."""
    path,_,number=r['tree'].partition(':')
    text=bundle[int(number)-1] if number else Path(path).read_text().strip()
    tree=read_tree(text)
    terminals=tree.get_terminals()
    r['terminal_at_10']=','.join(t.name for t in terminals if (t.branch_length or 0)>=9.99999)
    r['internal_at_10']=sum((v.branch_length or 0)>=9.99999 for v in tree.get_nonterminals())
    r['shortest_internal']=min(c.branch_length for c in tree.get_nonterminals() if c.branch_length is not None)
    r['observed_groups']=r['copy_split'] and r['AE1_B1_AE2_B2']=='1111'
    r['interpretation']='observed groups recovered' if r['observed_groups'] else 'geometric diagnostic only'
    if r['analysis'].startswith(('codeml_', 'archive_')):
        r['interpretation']='historical sampling diagnostic'
    if not r['observed_groups']:
        for k in ('delta_pp','relative_to_full','full_R','LG_pct','C20_pct','C60_pct','R_gt_one'):
            r[k]=''
    if r['analysis'] in ('sides','copies','free','free2'):
        if r['model']==C60:
            search=prefix(r['analysis']).with_suffix('.log').read_text()
            r['search_steps']=int(re.search(r'Total number of iterations: (\d+)',search)[1])
            improved=re.findall(r'BETTER TREE FOUND at iteration (\d+)',search)
            r['best_iteration']=int(improved[-1]) if improved else ''
    if r['analysis'] in ('free','free2','sides','copies','LGtree'):
        r['notes']='Check group bits before interpreting the connecting edge.'
        r['table']='S50' if r['model']==C60 else 'S6 S10'
        if r['analysis']=='LGtree':
            r['topology']='fixed on higher-scoring LG search'
        if r['analysis']=='LGtree' and r['model']=='LG+C20+F+G4':
            assert '-te' in r['command'].split()
    if r['analysis'].startswith('tight'):
        r['reference_type']='secondary diagnostic'
    if r['analysis']=='paired':
        r['notes']='Both copies retained for 76 matched taxa.'
    if r['analysis']=='screen':
        r['notes']='Excluded '+table(25)[0]['excluded']
    if r['analysis'] in ('screen','paired','without_rice_1'):
        r['topology']='fixed upstream pruned to retained names'
    if r['analysis']=='shared80' and r['model']==C60:
        r['notes']='Identical to high_occupancy. One likelihood fit.'
    if r['analysis']=='full' and r['weighting']=='copies':
        r['notes']='Same tree. Only the weighting of P changes.'
    if r['analysis']=='standalone_refit':
        r['notes']='Separate execution. Compare branches before rounding.'
    if r['analysis'].startswith('archive_'):
        r['table']='S12 S18 S19 S20'
    if r['analysis'] in masks and not r['analysis'].startswith('E_MAFFT'):
        r['mask_source']='S03'
    if r['analysis'].startswith('tight'):
        r['mask_source']='S03'
    if r['analysis']=='shared80':
        r['mask_source']='S03 high_occupancy (same columns)'
    if r.get('terminal_at_10') and r['weighting']=='pooled':
        # Diagnostic with all lengths frozen. Do not change the reported estimator.
        branch=r['terminal_at_10']
        tip=next(v for v in terminals if v.name==branch)
        assert tip.branch_length==r['max_length']
        r['terminal_check_R']=r['E']*(r['tips']-1)/(2*(r['tips']*r['P']-tip.branch_length))
    if r['analysis'].startswith('tight'):
        r['optimisation']='completed, stricter stopping criterion'
    elif 'search_steps' in r:
        r['optimisation']='completed, limited topology search'
    elif r['status']=='archived branch lengths':
        r['optimisation']='archived distances only'
    elif r.get('lnL'):
        r['optimisation']='fit retained, report available'
    else:
        r['optimisation']='tree record only'
    if r.get('alpha') and r['model']==C60:
        assert math.isfinite(r['lnL']) and r['alpha']>0
        assert abs(sum(map(float,r['weights'].split(',')))-1)<.004
    if r.get('terminal_at_10'):
        r['status_note']+=' / saturated-length diagnostic: terminal near 10'
    if not r['observed_groups']:
        r['status_note']='Group test failed. '+r['status_note']
    if r['analysis'] in ('free','sides','copies','free2') and r['model']==LG:
        r['topology']={'free':'unconstrained search','free2':'unconstrained search second seed',
                       'sides':'LG four-group constraint','copies':'LG copy constraint'}[r['analysis']]
    if r['analysis']=='full' and r['weighting']=='copies':
        r['optimisation']='same likelihood optimisation'
    if r['source']=='upstream':
        r['optimisation']='supplied lengths'
    if r.get('command') and '-me 0.0001' in r['command']:
        r['requested_me']=0.0001
    elif r.get('command') and '-te ' in r['command'] and r.get('epsilon')=='0.010':
        r['requested_me']='default'
    r['analysis_id']=r['analysis']+'|'+r['model']+'|'+r['weighting']

def product(rows,tree_cache):
    """Emit ordinary proportions, percentage points and a wide comparison on matched arms."""
    block=defaultdict(dict)
    for r in rows:
        if r.get('R') is not None:
            block[r['analysis'],r['weighting']][r['model']]=r['pct_R']
    for r in rows:
        models=block[r['analysis'],r['weighting']]
        for model in (LG,'LG+C20+F+G4',C60):
            r[model.split('+')[1].replace('F','LG')+'_pct']=models.get(model,'')
        if r['analysis'].startswith(('archive_','codeml_')):
            for f in ('delta_pp','relative_to_full','full_R','LG_pct','C20_pct','C60_pct'):
                r[f]=''
        if r['analysis'].startswith('archive_') and r['weighting']=='pooled':
            r['LG_pct']=r['pct_R']
        r['R_gt_one']=r['R']>1 if 'R' in r else ''
        # S12's precomputed alternative summaries are evaluated on the archived tree only.
        if r['analysis'].startswith('archive_'):
            r['program']='CODEML source (S19)'
        if r['analysis'].startswith('tight'):
            r['reference_arm']={'tight115':'C_core','tight112':'D_confident','tightBin2':'drop_bin2','tightBin5':'drop_bin5'}.get(r['analysis'],r['analysis'].removeprefix('tight_'))
        if r['analysis']=='LGtree':
            r['table']='S6 S10' if r['model']!=C60 else 'S50'
        if r['analysis'] in ('free','free2','sides','copies','LGtree'):
            r['alignment']=str(F).replace(str(H.parent)+'/','H/')
        if r['analysis'] in ('copies','sides','free2') and r['model']==LG:
            r['table']='S6 S10'
        if r['analysis']=='full' and r['model']=='WAG+F+G4':
            r['table']='S6 S11 S17'
        if r['analysis']=='screen':
            r['alignment']='H/'+str(inputs['screen'][0].relative_to(H.parent))
        if r['analysis']=='paired' and r['source']=='archived':
            r['alignment']='original (paired names reconstructed)'
        if r['analysis']=='shared80' and r['model']==C60:
            r['table']='S11 S50'
        if r['analysis'].startswith('codeml'):
            r['program']='CODEML 4.10.7'
        if r['analysis']=='full' and r['weighting']=='copies':
            r['source']='derived from archived fit'
        if r['analysis']=='standalone_refit':
            r['source']='retained standalone'
        if r['analysis'] in ('copies','sides') and r['model']==C60:
            assert '-g' in r['command'].split()
        if r['analysis']=='shared80' and r['model']==C60:
            r['source']='same mask reused'
        if r['analysis']=='LGtree':
            r['topology']='fixed on LG search'
        if r['analysis'] in ('free','free2'):
            r['topology']='unconstrained search'
        if r['analysis'].startswith('codeml_'):
            r['sites']=232
        if r['analysis']=='full' and r['weighting']=='copies':
            r['status']='same tree, alternate weighting'
        if r['analysis'].startswith(('archive_', 'codeml_')):
            r['status']='archived branch lengths'
        if r['analysis'] in ('canonical_rice_1','without_rice_1') and r['model']==LG:
            r['table']='EF_rice_refits.tsv (upstream), S50 replay'
        if r['analysis']=='shared80' and r['model']==LG:
            r['table']='S11'
        if r.get('R') is None:
            r['status']='incompatible copy split'
        if r['analysis']=='paired' and r['model']==C60:
            r['table']='S11 S17 S50'
        if r.get('R') and r['weighting']=='pooled' and r['analysis']=='full':
            assert r['tips']==197 and r['sites']==232
        if r.get('R') and r['model']==C60:
            assert r['lnL']<0 and r['alpha']>0
            assert r['E']>0 and math.isfinite(r['P'])
        if r['analysis'].startswith('tight'):
            r['source']='new diagnostic'
        for fld in ['alignment','command','source_file']:
            if fld in r:
                r[fld]=r[fld].replace(str(H.parent)+'/','H/').replace('external/','external/')
        if r.get('E'):
            r['P_sum']=r['P']*r['tips'] if r['weighting']=='pooled' else ''
            r['R_gt_one']=r['R']>1
            r['status_note']='no weight flag' if r.get('weight_warning') is False else 'IQ-TREE mixture weight warning' if r.get('weight_warning') else ''
            r['max_length']=max(x.branch_length or 0 for x in read_tree(Path(r['tree']).read_text() if ':' not in r['tree'] else tree_cache[int(r['tree'].split(':')[-1])-1]).find_clades())
        if r['analysis'].startswith('tight'):
            baseline=next(t for t in rows if t['analysis']==r['reference_arm'] and t['model']==C60)
            r['restart_delta_pp']=r['pct_R']-baseline['pct_R']
            r['restart_gain_nats']=r['lnL']-baseline['lnL']
            assert baseline['alignment_sha256']==r['alignment_sha256']
            assert r['restart_gain_nats']>=-.002
        if r['analysis']=='shared80' and r['model']==LG:
            r['table']='S11'
        if r['analysis']=='shared80' and r['model']==C60:
            r['source']='reused identical alignment and topology'
        if r['analysis']=='mafft':
            r['alignment']='H/'+str(M.relative_to(H.parent))
        assess(r,tree_cache)
    order=['analysis','model','weighting','tips','sites','topology','E','pre','P','R','pct_R','delta_pp','relative_to_full',
           'LG_pct','C20_pct','C60_pct','source','status','tree','table']
    priority=list(dict.fromkeys(order+[k for r in rows for k in r]))
    for r in rows:
        assert all('\t' not in str(v) and '\n' not in str(v) for v in r.values())
    text=io.StringIO()
    writer=csv.DictWriter(text,fieldnames=priority,delimiter='\t',lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return text.getvalue()

def check(rows=None,trees=None):
    """Standalone audit of stored distances, topology flags and matched baseline contrasts."""
    from analysis import measure
    if rows is None:
        rows=readtab(OUT)
        trees=BUNDLE.read_text().splitlines()
    assert len(set(trees))==len(trees)
    assert len({a['analysis_id'] for a in rows})==len(rows)
    assert all(r['status']!='pending' for r in rows)
    assert {a['tree'] for a in rows if ':' in a['tree']}=={f'{BUNDLE}:{n+1}' for n in range(len(trees))}
    reps={}
    for r in rows:
        path,_,index=r['tree'].partition(':')
        s=trees[int(index)-1] if index else Path(path).read_text().strip()
        assert hashlib.sha256(s.encode()).hexdigest()==r['tree_sha256']
        tips={t.name for t in read_tree(s).get_terminals()}
        keep=tips if len(tips)==int(r['tips']) else observed
        if r['analysis']=='archive_half_sites':
            keep={n for n in observed if float(globals()['tips'][n]['occupancy'])>=.5}
        assert len(keep)==int(r['tips'])
        result=metric(s,keep,r['weighting'])
        for k,v in result.items():
            if isinstance(v,float):
                assert abs(v-float(r[k]))<1e-12,(k,r['analysis'])
            else:
                assert str(v)==r[k]
        assert (r['observed_groups']=='True')==(result['copy_split'] and result['AE1_B1_AE2_B2']=='1111')
        if r['observed_groups']=='False':
            assert not any(r[f] for f in ('LG_pct','C20_pct','C60_pct','delta_pp','relative_to_full','R_gt_one'))
        if r['analysis'].startswith('tight'):
            assert r['reference_arm']
        if r['topology'].startswith('fixed upstream') and tips==observed:
            assert splits(s)==splits((TREES/'fixed').read_text())
        if r['analysis']=='LGtree':
            assert splits(s)==splits((TREES/'free.nwk').read_text())
        if 'R' not in result:
            assert not r['R'] and r['copy_split']=='False'
            continue
        if r['weighting']=='pooled':
            e,a,b,p=measure(read_tree(s),keep)
            assert all(abs(v-float(r[k]))<1e-11 for k,v in zip(('E','mean1','mean2','P','R'),(e,a,b,p,e/(2*p))))
        if r['terminal_check_R']:
            assert len(r['terminal_at_10'].split(','))==1
            assert float(r['max_length'])>9.99999 and float(r['E'])<9.99999
            assert abs(float(r['terminal_check_R'])-float(r['E'])*(int(r['tips'])-1)/(2*(int(r['tips'])*float(r['P'])-float(r['max_length']))))<1e-11
        if r['relative_to_full']:
            assert abs(float(r['R'])/float(r['full_R'])-float(r['relative_to_full']))<1e-12
            assert abs((float(r['R'])-float(r['full_R']))*100-float(r['delta_pp']))<1e-10
        if r['model']==C60:
            assert len(r['weights'].split(','))==61
            assert abs(sum(map(float,r['weights'].split(',')))-1)<.004
            assert float(r['alpha'])>0
            if r['analysis'] in ('free','copies','sides'):
                assert int(r['search_steps'])==12 and '-te' not in r['command'].split()
                assert ('-g' in r['command'].split())==(r['analysis']!='free')
        if r['weighting']=='pooled':
            reps[r['analysis'],r['model']]=r
    if rows:
        assert {(k,C60) for k in inputs if not k.endswith("LG")}<=reps.keys()
    # Distinguish true searches from fixed optimisation and detect tree reuse.
    fresh={r['log_sha256']:r for r in rows if r['log_sha256']}
    assert len(fresh)==len(inputs) and all(r['exit_code']=='0' for r in fresh.values())
    assert len({r['source_file'] for r in fresh.values()})==len(fresh)
    assert len({r['analysis'] for r in rows if r['reference_arm']})==7
    assert {r['analysis'] for r in rows if r['reference_arm']}=={k for k in inputs if k.startswith('tight')}
    assert all(a['actual_seed'] and float(a['runtime_s'])>0 for a in fresh.values())
    for r in rows:
        if r['reference_arm']:
            base=reps[r['reference_arm'],C60]
            assert r['alignment_sha256']==base['alignment_sha256']
            assert abs(float(r['restart_delta_pp'])-float(r['pct_R'])+float(base['pct_R']))<1e-10
            assert abs(float(r['restart_gain_nats'])-float(r['lnL'])+float(base['lnL']))<1e-8
        if r['analysis']=='full' and r['weighting']=='copies':
            other=reps['full',r['model']]
            assert r['tree']==other['tree']
            assert abs(float(other['equal_copy_R'])-float(r['R']))<1e-12
        if r['analysis']=='free' and r['model']==C60:
            assert r['topology']=='unconstrained search' and '-t' not in r['command'].split()
    assert reps['shared80',C60]['tree']==reps['high_occupancy',C60]['tree']
    for key in ('paired','screen','C_core','D_confident','high_occupancy','E_MAFFT50','E_MAFFT80','mafft','shared80'):
        assert reps[key,LG]['alignment_sha256']==reps[key,C60]['alignment_sha256']
    assert len({reps['drop_bin'+str(i),C60]['alignment_sha256'] for i in range(1,7)})==6
    assert reps['LGtree',C60]['tree']!=reps['free',C60]['tree']
    assert reps['free',C60]['alignment_sha256']==reps['full',C60]['alignment_sha256']
    for key in ('LGtree','free','copies','sides'):
        assert reps[key,C60]['tree_sha256']
        assert reps[key,C60]['alignment_sha256']==reps['full',C60]['alignment_sha256']
    for r in rows:
        if r['weighting']=='pooled' and r['P_sum']:
            assert abs(float(r['P_sum'])-int(r['tips'])*float(r['P']))<1e-9
    assert {(z['analysis'],z['model']) for z in rows if z['analysis'].startswith('drop_bin')}=={(f'drop_bin{j}',m) for j in range(1,7) for m in [LG,C60]}
    for i in range(1,7):
        assert reps[f'drop_bin{i}',LG]['alignment_sha256']==reps[f'drop_bin{i}',C60]['alignment_sha256']
    for r in rows:
        for model,short in ((LG,'LG_pct'),('LG+C20+F+G4','C20_pct'),(C60,'C60_pct')):
            if r[short] and r['weighting']=='pooled':
                assert float(r[short])==float(reps[r['analysis'],model]['pct_R'])
    for rec in table(4):
        tag=rec['subset'].removesuffix('_C20')
        fit=reps['full' if tag=='A_original' else tag,rec['model']]
        assert abs(float(fit['R'])-float(rec['rho']))<1e-10
    for rec in table(6):
        tag=rec['fit']
        result=reps['LGtree' if tag=='freeC20' else tag if tag in ('free','free2','copies','sides') else 'full',
                    'LG+C20+F+G4' if tag=='freeC20' else 'WAG+F+G4' if tag=='WAG' else LG if tag in ('LG','free','free2','sides','copies') else f'LG+{tag}+F+G4']
        assert abs(float(result['R'])-float(rec['rho']))<1e-10
    for r in table(34):
        if r['part']=='2' and r['fold']=='-1':
            z=reps['full',r['spec']]
            assert abs(float(z['R'])-float(r['R']))<1e-11
    for rec in table(11):
        key=rec['filter']
        a=reps[key,rec['model']]
        assert abs(float(a['R'])-float(rec['rho']))<1e-11
    for model in (LG,C60):
        block=[float(reps[f'drop_bin{j}',model]['pct_R']) for j in range(1,7)]
        print(model,'deletions (%)',min(block),statistics.median(block),max(block))
    print('PASS:',len(rows),'rows,',len(trees),'additional unique trees. Checked splits, paths, masks and contrasts.')

def export():
    rows,trees=reconstruct()
    pending=set(inputs)-{a['analysis'] for a in rows}-{k for k in inputs if k.endswith('LG')}
    assert not pending,pending
    payload=product(rows,trees)
    check(list(csv.DictReader(io.StringIO(payload),delimiter='\t')),trees)
    text='\n'.join(trees)+'\n'
    if BUNDLE.exists():
        assert BUNDLE.read_text()==text,'Preserve previous trees. Check source Newick before changing bundle.'
    else:
        BUNDLE.write_text(text)
    OUT.write_text(payload)

if __name__=='__main__':
    if 'audit' in sys.argv:
        rows,trees=reconstruct()
        print('rows',len(rows),'additional trees',len(trees))
        check(list(csv.DictReader(io.StringIO(product(rows,trees)),delimiter='\t')),trees)
    if 'export' in sys.argv:
        export()
    if 'check' in sys.argv:
        check()
