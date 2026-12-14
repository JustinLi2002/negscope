"""Independent checks of raw ROC integration, AP extrema and paired deletions."""
from itertools import product, combinations
import csv
import json

import numpy as np
import pytest

from negscope import compare, InputError
from negscope.cli import main

def metrics(y, score, wt, alpha, pi):
    from sklearn.metrics import roc_auc_score, average_precision_score
    val = roc_auc_score(y, score, sample_weight=wt, max_fpr=alpha)
    raw = .5*alpha**2 + (2*val-1)*(alpha-.5*alpha**2)
    s = np.where(y, pi/np.sum(wt[y==1]), (1-pi)/np.sum(wt[y==0]))
    return np.array([raw,average_precision_score(y,score,sample_weight=wt*s)])

@pytest.mark.parametrize("alpha", [.01,.05,.45,.65,1.])
def test_weighted_tied_extremes(alpha):
    pytest.importorskip("sklearn")
    rng=np.random.default_rng(17)
    for _ in range(8):
        y=np.repeat([1,0],[4,8])
        e=np.r_[np.ones(9),np.zeros(3)]
        a,b=rng.integers(0,4,(2,len(y)))
        wt=rng.uniform(.05,4,len(y))
        W=rng.uniform(.02,.82)
        pi=rng.uniform(.05,.9)
        g=compare(label=y,score_a=a,score_b=b,eligible=e,weight=wt,target_w=W,
                  max_fpr=alpha,ap_share=pi).groups[0]
        w=wt.copy()
        w[4:9]*=(1-W)/w[4:9].sum()
        w[9:]*=W/w[9:].sum()
        def diff(av,bv):
            return metrics(y,av,w,alpha,pi)-metrics(y,bv,w,alpha,pi)
        for key,value in [('lower',diff(np.r_[a[:9],[5]*3], np.r_[b[:9],[-1]*3])),
                          ('upper',diff(np.r_[a[:9],[-1]*3],np.r_[b[:9],[5]*3])),
                          ('D_target',diff(a,b))]:
            np.testing.assert_allclose([g['score_bounds'][m][key] for m in ('pAUC@'+str(alpha),'AP')],
                                       value,atol=1e-12)

@pytest.mark.parametrize("alpha", [.01,.1,.5,.8,1.])
def test_ceiling(alpha):
    for offset in [0, -.0001, .0001]:
        w=min(alpha,.5)+offset
        g=compare(label=[1,0],eligible=[1,1],score_a=[1,0],score_b=[0,1],
                  target_w=w,max_fpr=alpha).groups[0]
        assert (g["score_bounds"]["pAUC@"+str(alpha)]["lower"]>0)==(offset<0)

def test_trim_against_exhaustive_deletions():
    rng=np.random.default_rng(82)
    n,m=4,5
    y=np.r_[np.ones(3),np.zeros(n+m)]
    e=np.r_[np.ones(3+n),np.zeros(m)]
    for _ in range(8):
        a,b=rng.integers(0,5,(2,len(y)))
        W=rng.random()
        caps=[(i/n,j/m) for i,j in product(range(n),range(m))]
        def all_gaps(start,num):
            result=[]
            for k in range(num):
                values=[]
                for left in combinations(range(start,start+num),num-k):
                    def auc(x):
                        d=x[:3,None]-x[list(left)]
                        return np.mean((d>0)+.5*(d==0))
                    values.append(auc(a)-auc(b))
                result.append(values)
            return result
        oc,uc=all_gaps(3,n),all_gaps(3+n,m)
        g=compare(label=y,eligible=e,score_a=a,score_b=b,target_w=W,trim=caps).groups[0]["deletion"]
        hits={'target':[],'change':[]}
        for row in g["curve"]:
            i,j=row["k_O"],row["k_U"]
            pairs=list(product(sum(oc[:i+1],[]),sum(uc[:j+1],[])))
            for field,z in [('target',[(1-W)*x+W*y for x,y in pairs]),('change',[W*(y-x) for x,y in pairs])]:
                np.testing.assert_allclose(row[field],[min(z),max(z)],atol=1e-13)
                if min(z)<=1e-12 and max(z)>=-1e-12:
                    hits[field].append(max(i/n,j/m))
            np.testing.assert_allclose(row["eligible_only"],
                [(1-W)*min(oc[i])-W,(1-W)*max(oc[i])+W],atol=1e-13)
        for key,h in hits.items():
            hit=g['first_loss'][key]
            assert (hit['cap'] if hit else None)==(min(h) if h else None)

def test_projection_and_unmeasured_controls():
    kw=dict(label=[1,1,0,0,0],eligible=[1]*5,score_a=[1,3,1,2,2],
            score_b=[2,3,1,1,1],bootstrap=24,cluster=list('aabbc'),trim=[.4],ap_share=.25,max_fpr=.1)
    g=compare(target_counts=(3,1),**kw).groups[0]
    l,h=g['ci95']['D_O']
    np.testing.assert_allclose(g['fixed_W_projection'],[.75*l-.25,.75*h+.25])
    assert 'first_loss' not in g["deletion"]
    assert 'D_target' not in g['score_bounds']['AP']
    assert 'fixed_W_projection' not in compare(**kw).groups[0]

@pytest.mark.parametrize('bad',[dict(trim=-.01), dict(trim=1),dict(trim='0,0,0'),
    dict(trim=.1,weight=[1,2,1]),dict(max_fpr=float('nan')),dict(max_fpr=0),dict(max_fpr=1.001)])
def test_reject(bad):
    with pytest.raises(InputError):
        compare(label=[1,0,0],score_a=[0,1,2],score_b=[0,2,2],eligible=[1]*3,**bad)

def test_cli_files(tmp_path):
    p=tmp_path/'case.csv'
    p.write_text("y,e,a,b\n1,1,1,1\n0,1,1,0\n0,0,0,1\n")
    out=tmp_path/'test'
    assert main(['compare',str(p),'--label','y','--eligible','e','--score-a','a','--score-b','b',
                 '--max-fpr','.05','--max-fpr','1','--ap','--trim','0.5,0.25','--out',str(out)])==0
    j=json.loads(out.with_suffix('.json').read_text())['groups'][0]
    assert j['score_bounds']['pAUC@1.0']['lower']==j['point']['id_lo']
    assert j['deletion']['curve'][0]['cap_U']==.25
    assert 'deletions' in out.with_suffix('.md').read_text('utf8')
    d=next(csv.DictReader(out.with_suffix('.tsv').open(encoding='utf8'),delimiter='\t'))
    assert float(d['pAUC@0.05_lower'])==j['score_bounds']['pAUC@0.05']['lower']
    assert 'trim0_target_max' in d
