"""Numerical and publication checks, executed without optional inference inputs."""
from analysis import *
from io import StringIO
import sys, re, math
from PIL import Image
from openpyxl import load_workbook

def check(b,tag):
    if not b:
        raise ValueError(tag)
    print('PASS',tag)
def verify():
    assert __debug__
    simple=Phylo.read(StringIO('(a_1:1,b_1:3,(c_2:2,d_2:4):4);'),'newick')
    check(np.allclose(measure(simple),[4,2,3,2.5]),'unique connecting split and descendant distances')
    check(np.allclose(measure(simple,{'a_1','d_2'}),[4,1,4,2.5]),'observed-tip selection')
    check(np.isclose(ratio(4,2,3),.8),'half-edge and equal-copy algebra')
    check(scale(4330,4200,130) is None and scale(4330,4200,200) is None,'nonpositive window')
    check(np.isclose(scale(4330,4200,50),scale(4.33,4.2,.05)) and scale(4330,4200,50)==52.5,'unit conversion')
    try:
        measure(Phylo.read(StringIO('(a_1:1,b_2:1,(c_1:2,d_2:4):3);'),'newick'))
    except (AssertionError,IndexError):
        pass
    else:
        raise ValueError('unresolved split accepted')
    seed=json.loads(Path('results/summary.json').read_text())
    def table(n):
        return pd.read_table(tables/f'S{n:02}.tsv')
    r=table(5)
    assert np.allclose(r.edge/(2*r.pooled),r.R)
    check(np.allclose(r.equalCopy,r.edge/(r.post1+r.post2)),'copy-weight sensitivity')
    check(np.allclose(pd.DataFrame(seed['divergence']).R,r.R),'precision ledger')
    check(np.allclose(r.query("model=='LG archive'").R,[.10993,.71140,.08143,.18359,.15836],atol=.00001),'five historical targets')
    g=table(13)
    i=table(14)
    check((g.windowMyr==g.originMa-g.lucaMa-g.delayMyr).all(),'window units')
    check((g.fold.isna()==(g.windowMyr<=0)).all(),'invalid outcomes blank')
    assert not g.duplicated(['family','model','originMa','lucaMa','delayMyr']).any()
    assert not i.duplicated(['family','model','lucaMa','assumedFold']).any()
    for sample in [g,i]:
        z=sample.merge(r[['family','model','R','lower','upper']],suffixes=('_input',''),on=['family','model'],validate='many_to_one')
        if 'fold' in sample:
            expected=z.R*z.lucaMa/z.windowMyr.where(z.windowMyr>0)
            weight=z.lucaMa/z.windowMyr.where(z.windowMyr>0)
            value,lo,hi='fold','low','high'
            assert np.allclose(sample.fold,pd.DataFrame(seed['grid']).fold,equal_nan=True)
        else:
            expected=z.R*z.lucaMa/z.assumedFold
            weight=z.lucaMa/z.assumedFold
            value,lo,hi='requiredMyr','lowMyr','highMyr'
            assert np.allclose(z.duplicationMa,z.lucaMa+expected)
            assert np.allclose(sample.requiredMyr,pd.DataFrame(seed['inverse']).requiredMyr)
        assert np.allclose(z[value],expected,equal_nan=True)
        for x,y in [(lo,'lower'),(hi,'upper')]:
            assert np.allclose(z[x],z[y]*weight,equal_nan=True)
    check(True,f'{len(g)} forward and {len(i)} inverse rows including propagated paired bounds')
    assert len(table(9))==200 and len(table(22))==400
    q=table(9)
    a=q.pre_total/(2*q.post)*4200/130
    b=table(42).query("family=='EF_Tu_G'")
    check(np.allclose(a.quantile([.025,.975]),b[["branchLow","branchHigh"]].values[0]*4200/130),"LG paired endpoints")
    check(len(table(2))==833 and not table(2).duplicated(['family','tip']).any(),'sequence roster')
    check((table(23).groupby(['part','model']).sites.sum().unstack().diff(axis=1).iloc[:,1]==0).all(),'paired predictive exposure')
    full=table(33)
    train=table(32)
    site=table(31)
    keys=['family','model']
    assert len(train)==75 and len(full)==25 and train.training_hash.nunique()==15
    assert table(30).query("role=='test'").groupby(['family','column']).size().eq(1).all()
    assert train.training_error.abs().max()<.01 and table(44).mismatch.eq(0).all()
    assert np.allclose(site.groupby(keys+['fold']).log_score.sum().sort_index(),train.set_index(keys+['fold']).test.sort_index())
    assert np.allclose(train.groupby(keys).test.sum().sort_index(),full.set_index(keys).test.sort_index())
    chosen=table(43).set_index('family')
    assert full.loc[full.chosen].set_index('family').model.sort_index().equals(chosen.model.sort_index())
    assert full.loc[full.chosen].largestScore.all()
    check(True,'paired partitions, training replay, shared splits, site scores and five predictive winners')
    draws=table(35)
    assert draws.success.all() and np.allclose(draws.edge/(2*draws.pooled),draws.R)
    for (family,model),d in draws.groupby(keys):
        fit=table(36).set_index(keys).loc[family,model]
        assert np.allclose(d.R.quantile([.025,.975]),[fit.lower,fit.upper])
    check(len(draws)==98000,'joint conditional draws and endpoints')
    # Every exported mark is checked against the retained point fit or its paired draws.
    source=Path('figures/source_data')
    def layer(panel):
        return pd.read_table(source/(panel+'.tsv'),float_precision='round_trip')
    assert len(layer('1A'))==30
    assert set(layer('1A').phase)=={'ancestral','subsequent'}
    w=layer('2A').iloc[0]
    assert w.earthMa==table(29).query("role=='milestone'").ageMa.astype(int).item()
    assert w.originMa-w.delayMyr==w.duplicationMa==w.lucaMa+w.windowMyr
    assert w.windowMyr==80
    archive=table(18)
    paths=archive[archive.family.isin(chosen.index)]
    assert paths.groupby('family').size().tolist()==[246]*5 and (paths.occupancy>0).sum()==833
    assert not paths.duplicated(['family','tip']).any()
    check(True,'1,230 individual source paths and 833 nonempty rows')
    assert not (source/'2D.tsv').exists()
    check(True,'schematic edges and Earth, start, duplication and LUCA ages')
    # Retain the archived score decision independently of panel ordering.
    primary=table(36).query('primary').set_index('family')
    winners=full.loc[full.groupby('family').test.idxmax()].set_index('family')
    assert primary.model.sort_index().equals(winners.model.sort_index())
    assert primary.n.eq(10000).all() and primary.model.str.endswith('C60').sum()==4
    assert primary.loc[primary.part==5,'model'].item().endswith('C40')
    assert len(layer("1B"))==25 and len(layer("1C"))==5
    assert layer('1B').groupby('family').model.nunique().eq(5).all()
    check(True,'five matched conditional fits and all 25 discrete profiles')
    for tag in ['1B','1C','2B','2C']:
        frame=layer(tag)
        ref=table(36) if tag=='1B' else table(36).query("primary")
        merged=frame.merge(ref[keys+['R','lower','upper']],on=keys,suffixes=('','_ref'),validate='many_to_one')
        assert len(merged)==len(frame) and len(merged[keys].drop_duplicates())==len(ref)
        if tag.startswith('1'):
            assert np.allclose(merged.R,merged.R_ref)
            if tag=='1C':
                for bound in ['lower','upper']:
                    assert np.allclose(merged[bound],merged[bound+'_ref'])
        else:
            if tag=='2B':
                assert merged.originMa.eq(4330).all() and merged.delayMyr.eq(0).all()
                width=merged.originMa-merged.lucaMa-merged.delayMyr
                assert width.gt(0).all()
                assert np.allclose(merged.low,merged.lower*merged.lucaMa/width)
                assert np.allclose(merged.high,merged.upper*merged.lucaMa/width)
            else:
                width=merged.duplicationMa-merged.lucaMa
                assert merged.fold.isna().equals(width.le(0))
                assert merged.duplicationMa.max()<=w.earthMa
                assert (merged.rateClass==np.where(width>0,np.digitize(merged.fold,[1,3,10,30,100]),-1)).all()
                assert merged.groupby('family').size().eq(81*55).all()
            assert np.allclose(merged.fold,merged.R*merged.lucaMa/width.where(width>0),equal_nan=True)
        check(True,tag+' quantitative values and family-model identity')
    historical=table(36).query("part==2 and model=='LG+C60' or part!=2 and model=='LG+C20'")
    assert len(historical)==5
    assert np.allclose(historical.sort_values('part').R,table(43).sort_values('part').oldR)
    check(True,'earlier EF C60 plus C20 scheme reconciled separately')
    reference=layer('2B').query('lucaMa==4200').set_index('family')
    archive=table(45).query('originMa==4330 and lucaMa==4200 and delayMyr==0').set_index('family')
    assert len(reference)==len(archive)==5
    for name,r in primary.iterrows():
        sample=draws[(draws.family==name)&(draws.model==r.model)]
        interval=(sample.R * 4200 / (4330-4200)).quantile([.025,.975])
        u=reference.loc[name]
        assert np.allclose([u.low,u.high],interval)
        assert np.allclose(archive.loc[name,['fold','low','high']].astype(float),[u.fold,*interval])
        assert np.isclose(u.fold,(r.R*4.2)/(.13))
    check(True,'five point curves and supplemental 4200 Ma intervals vs transformed paired draws')
    article=Path('manuscript/manuscript.tex').read_text()
    citations={k.strip() for group in re.findall(r'\\cite\{([^}]+)\}',article) for k in group.split(',')}
    entries=re.findall(r'\\bibitem\{([^}]+)\}',article)
    assert citations == set(entries) and len(entries)==len(set(entries))
    assert seed['projectTitle'] in article
    labels=re.findall(r'\\label\{([^}]+)\}',article)
    assert len(labels)==len(set(labels))
    assert set(re.findall(r'\\(?:eqref|ref)\{([^}]+)\}',article)) <= set(labels)
    methods=Path('supplementary/SUPPLEMENTARY_METHODS.md').read_text()
    body,refs=methods.split('## Supplementary references')
    numbers=re.findall(r'^(\d+)\. ',refs,re.M)
    assert numbers==list(map(str,range(1,16)))
    assert set(re.findall(r'\[(\d+)\]',body)) <= set(numbers)
    assert all(1<=int(n)<=50 for n in re.findall(r'\bS(\d+)\b',article.split(r'\begin{thebibliography}')[0]))

    assert len(table(50))==103
    for n in (1,2):
        assert f'../figures/figure{n}.png' in article
        with Image.open(f'figures/figure{n}.png') as pic:
            pic.verify()
    rates_panel=Path('figures/main/Figure2.svg').read_text()
    assert '95% intervals at' not in rates_panel
    assert 'Duplication at 4.33 Ga' in rates_panel
    register=pd.read_table('supplementary/SUPPLEMENTARY_MAPPING.tsv')
    for tag in ['1A','1B','1C','2A','2B','2C']:
        rows=register[(register.main_figure==int(tag[0])) & (register.panel==tag[1])]
        assert (rows.output=='figures/source_data/'+tag+'.tsv').any()
    check(True,'figure source links and chronology labels')
    for f in [1,2]:
        names=[p.stem for p in Path('figures/panels').glob(f'{f}*.pdf')]
        assert set(names)=={str(f)+a for a in 'ABC'}
    assert len(list(Path('figures/main').glob('Figure*.pdf')))==2
    check(True,'LaTeX title, citations and two plates')
    from ef_robustness import check as verify_ef
    verify_ef()
    check(True,'S50 EF split, independent distance reconstruction and reference checks')
    if '--publication' in sys.argv:
        book=load_workbook('supplementary/SUPPLEMENTARY_TABLES.xlsx',read_only=True)
        assert len(book.sheetnames)==52
        for j in range(1,51):
            name=f'S{j:02}'
            sheet=book[name]
            matrix=pd.read_table(tables/f'{name}.tsv',keep_default_na=False,low_memory=False)
            lines=sheet.values
            assert list(next(lines))==list(matrix.columns)
            for row, (expected, observed) in enumerate(zip(matrix.itertuples(index=False,name=None), lines, strict=True), 2):
                for field, (x, y) in enumerate(zip(expected, observed, strict=True), 1):
                    if x == y or (x == '' and y is None):
                        continue
                    if isinstance(x, (float, int)) and isinstance(y, (float, int)) and math.isclose(x, y, rel_tol=1e-14, abs_tol=1e-15):
                        continue
                    raise ValueError(f'{name} row {row} field {field}: {x!r} vs {y!r}')
        check(True,'all 50 workbook sheets match TSV headers, counts and cell values')
        for f in [1,2]:
            for ext in ['png','pdf','svg','tiff']:
                assert Path(f'figures/main/Figure{f}.{ext}').stat().st_size>1000
            stem=Path('figures/main')/f'Figure{f}'
            svg=stem.with_suffix('.svg').read_text()
            assert '<text ' in svg and 'font-family:' in svg and 'font: ' not in svg
            assert '<image ' not in svg
            with Image.open(stem.with_suffix('.png')) as pic:
                assert pic.width>2200
        assert Path('manuscript/manuscript.pdf').is_file()
        mapping=pd.read_table('supplementary/SUPPLEMENTARY_MAPPING.tsv')
        assert mapping.claim_id.is_unique and len(mapping)>10
        assert len(list(tables.glob('*.tsv')))==50
        for path in mapping.input.tolist()+mapping.output.tolist():
            assert Path(path).exists(),path
        assert set(zip(mapping.main_figure,mapping.panel)) >= {(int(tag),letter) for tag in '12' for letter in 'ABC'}
        check(True,'claim register and supplementary count')
if __name__=='__main__':
    verify()
