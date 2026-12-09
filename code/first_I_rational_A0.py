#!/usr/bin/env python3
"""Bounded exact original P*A0 identity at the rational collision13 point.

No function-field chart assumption is used: all original 495 quartic rows
are replayed after a constant QQ Dixon solve.
"""
import itertools,json,struct,time
from pathlib import Path
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,prepare

def run(scratch,expected=None):
    start=time.monotonic();spec=prepare(scratch/'source');base=scratch/'source';k=fmpq(-3);tau=fmpq(4,3)
    model=json.loads((base/'work/5889_double_surface_conditional_model.json').read_text())
    ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));dest=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9)))
    def evaluate(text):
        dd={}
        for e,c in fmpq_mpoly(text,ctx).to_dict().items():dd[e[:9]]=dd.get(e[:9],fmpq(0))+c*k**e[9]*tau**e[10]
        return dest.from_dict(dd)
    W=dest.gens();Q=[evaluate(s)for s in model['quadrics']];P=evaluate(model['P'])
    pc=fmpq_mpoly_ctx.get(('k','tau'));A0=sum((fmpq_mpoly(c,pc)(k,tau)*w for c,w in zip(spec['A0']['linear_coefficients'],W)),dest.constant(0));target=P*A0
    pf=[];payload=(base/'work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=16;cache={}
    for index in range(717):
        key,cells=struct.unpack_from('<II',payload,pos);pos+=8;dd={}
        for _ in range(cells):
            word,nt=struct.unpack_from('<QI',payload,pos);pos+=12;m=tuple((word>>(4*j))&15 for j in range(9));coef=fmpq(0)
            for _ in range(nt):
                ex,ln=struct.unpack_from('<II',payload,pos);pos+=8
                if 675<=index<708:
                    if ex not in cache:cache[ex]=k**(ex&255)*tau**(ex>>8)
                    coef+=int(payload[pos:pos+ln])*cache[ex]
                pos+=ln
            if coef:dd[m]=coef
        if 675<=index<708:pf.append(dest.from_dict(dd))
    sources=[q*W[i]*W[j]for q in Q for i in range(9)for j in range(i,9)]+pf
    from first_I_other_curves_rank_bound import extra_pfaffians
    sources.extend(evaluate(s)for s in extra_pfaffians(base))
    mons=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),4)];ds=[s.to_dict()for s in sources];td=target.to_dict()
    C=[[d.get(m,fmpq(0))for d in ds]for m in mons];T=[td.get(m,fmpq(0))for m in mons];p=1009
    def mod(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
    M=nmod_mat([[mod(c)for c in row]for row in C],p);R,rk=M.rref();cols=[next(j for j in range(M.ncols())if R[i,j])for i in range(rk)]
    aug=nmod_mat([row+[mod(T[i])]for i,row in enumerate(M.tolist())],p);print('RATIONAL_A0_RANK',rk,'augmented',aug.rank(),'seconds',time.monotonic()-start,flush=True)
    assert aug.rank()==rk,'old33 Pf sources insufficient at rational point'
    if expected:
        cols=expected['selected_sources'];weights=[fmpq(s)for s in expected['weights']]
    else:
        N=nmod_mat([[M[i,j]for i in range(M.nrows())]for j in cols],p);RR,nrk=N.rref();assert nrk==rk
        rows=[next(j for j in range(N.ncols())if RR[i,j])for i in range(rk)]
        A=fmpq_mat([[C[i][j]for j in cols]for i in rows]);B=fmpq_mat([[T[i]]for i in rows]);X=A.solve(B,algorithm='dixon');weights=[X[i,0]for i in range(rk)]
    for i in range(495):assert sum((C[i][j]*w for j,w in zip(cols,weights)),fmpq(0))==T[i],('rational A0 original row',i)
    # Every extra normalization is a power of nonzero k (plus constants).
    report=json.loads((base/'work/5894_double_surface_conditional_source_report.json').read_text())
    for content in report['extra_parameter_contents']+model['parameter_contents']+[model['embedding_common_denominator']]:assert fmpq_mpoly(content,pc)(k,tau)
    assert any(T);assert sum((C[0][j]*w for j,w in zip(cols,weights)),fmpq(0))!=T[0]+1
    result={'status':'EXACT_ALL495_QQ_ORIGINAL_PA0_AT_REFLECTED_MINUS3_FOURTHIRDS','point':['-3','4/3'],'selected_sources':cols,'weights':list(map(str,weights)),'all_original_rows':495,'extra_contents_nonzero':True,'changed_target_negative':'REJECTED'}
    scratch.mkdir(parents=True,exist_ok=True);(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS_RATIONAL_ORIGINAL_PA0',time.monotonic()-start,flush=True);return result

if __name__=='__main__':run(ROOT/'work/first_I_rational_A0')
