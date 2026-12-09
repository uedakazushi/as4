#!/usr/bin/env python3
"""Bounded factored-prime input for direct NF integer columns.

The GMP residual backend is separate from the signed128 backend. It keeps
the same prime-pattern64,degree64,core5000,front1000,digits4096,600s gates,
and adds an exact4096-bit input/residual-size gate. No AS claim here.
"""
import argparse,json,math,time
from pathlib import Path
from flint import fmpz_poly,nmod_poly,nmod_mat
from sympy import prevprime
from first_I_reflected_regular_points import ROOT,archive
from first_I_quadratic_integer_profile import prepare_integer

def export(scratch,pole='C1',curve=15,cached=None):
    start=time.monotonic();r=json.loads(cached.read_text())if cached else prepare_integer(scratch/'integer',pole,curve)
    assert r['pole']==pole and r['original_curve']==curve
    norm=next(v for v in archive('research_inputs/first_I_quadratic_scalar_pole_norms.json')if v['pole']==pole and v['original_curve']==curve);factor=next(v for v in norm['factors']if v['degree']>3);assert r['field_polynomial']==factor['polynomial']
    g=fmpz_poly(r['field_polynomial']);d=g.degree();assert d<=64;Z=fmpz_poly([])
    sources=[{int(i):fmpz_poly(v)for i,v in s.items()}for s in r['sources']];target={int(i):fmpz_poly(v)for i,v in r['target'].items()}
    # Rank selection is an input choice; every original495 row must replay.
    selected=None
    for prime in [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
        q=nmod_poly(g.coeffs(),prime)
        for h,e in q.factor()[1]:
            if h.degree()!=1:continue
            k=-int(h[0])*pow(int(h[1]),-1,prime)%prime
            M=nmod_mat([[int(s.get(i,Z)(k))%prime for s in sources]for i in range(495)],prime);R,rk=M.rref()
            aug=nmod_mat([row+[int(target.get(i,Z)(k))%prime]for i,row in enumerate(M.tolist())],prime)
            if rk and rk==aug.rank():selected=prime,k,M,R,rk;break
        if selected:break
    assert selected,'finite rank-selection point budget exhausted'
    prime,k,M,R,n=selected;assert n<=500
    # A leftmost pivot basis after sorting by exact integer-term count is
    # a minimum-weight column-matroid basis at this rank-selection point.
    # This changes the input basis while retaining the source-term gate.
    weights=[sum(sum(bool(v)for v in q.coeffs())for q in s.values())for s in sources]
    oldcols=[next(j for j in range(M.ncols())if R[i,j])for i in range(n)]
    order=sorted(range(len(sources)),key=lambda j:(weights[j],j))
    MM=nmod_mat([[M[i,j]for j in order]for i in range(495)],prime);RS,rank_sparse=MM.rref();assert rank_sparse==n
    cols=[order[next(j for j in range(MM.ncols())if RS[i,j])]for i in range(n)]
    print('SPARSE_INPUT_BASIS','old_terms',sum(weights[j]for j in oldcols),'new_terms',sum(weights[j]for j in cols),flush=True)
    N=nmod_mat([[M[i,j]for i in range(495)]for j in cols],prime);RR,nrk=N.rref();assert nrk==n;rows=[next(j for j in range(495)if RR[i,j])for i in range(n)]
    trial=2**23;best=None
    for ix in range(64):
        trial=int(prevprime(trial));q=nmod_poly(g.coeffs(),trial)
        if q.degree()!=d:continue
        fs=list(q.factor()[1])
        if any(e!=1 for h,e in fs):continue
        score=max(h.degree()for h,e in fs)
        if best is None or score<best[0]:best=score,trial
        if score<=6:break
    assert best and best[0]*n<=6000 and best[0]*n-5000<=1000,('64-prime pattern gate',best)
    p=best[1];G=nmod_poly(g.coeffs(),p);G*=pow(int(G.leading_coefficient()),-1,p);factors=[h for h,e in G.factor()[1]];CRT=[]
    for h in factors:
        q=G//h;gg,s,t=q.xgcd(h);assert gg.degree()==0;E=q*s*pow(int(gg[0]),-1,p)%G
        for j in range(h.degree()):CRT.append([int((E*nmod_poly([0]*j+[1],p)%G)[a])for a in range(d)])
    terms=[];rowbound=[0]*495
    for j,c in enumerate(cols):
        for i,f in sources[c].items():
            for a,v in enumerate(f.coeffs()):
                v=int(v)
                if v:terms.append((i,j,a,v));rowbound[i]+=abs(v)
    assert len(terms)<=1000000,'source-term1000000 gate'
    rhs=[list(map(int,target.get(i,Z).coeffs()))for i in range(495)];bound=max(sum(map(abs,v))for v in rhs)+2*p*(max(rowbound)+sum(abs(int(v))for v in g.coeffs()))
    assert bound.bit_length()<=4096,'GMP residual4096bit size gate'
    out=scratch/'native';out.mkdir(parents=True,exist_ok=True);md=2*d-2
    (out/'header.txt').write_text(f'{p} 495 {n} {d} {md} 5000 4096 600 {len(terms)} {len(factors)}\n')
    (out/'g.txt').write_text(' '.join(map(str,g.coeffs()))+'\n');(out/'rows.txt').write_text(' '.join(map(str,rows))+'\n')
    with(out/'source.txt').open('w')as fp:
        for i,j,a,v in terms:fp.write(f'{i} {j} {a} {v}\n')
    (out/'rhs.txt').write_text(''.join(str(len(v))+' '+' '.join(map(str,v))+'\n'for v in rhs))
    (out/'factors.txt').write_text(''.join(str(h.degree())+' '+' '.join(str(int(h[a]))for a in range(h.degree()+1))+'\n'for h in factors))
    (out/'crt.txt').write_text('\n'.join(' '.join(map(str,v))for v in CRT)+'\n')
    record={key:r[key]for key in ['pole','original_curve','field_polynomial','tau_numerator','tau_denominator','source_scales','target_scale']}
    for key in ['new_quadric_maps','new_source_layout']:
        if key in r:record[key]=r[key]
    record.update(status='DIRECT_NF_GMP_INPUT_ONLY_NOT_MEMBERSHIP',selected_sources=cols,selected_rows=rows,prime=p,factor_degrees=[h.degree()for h in factors],rank_selection_point=[prime,k],source_terms=len(terms),integer_residual_bound_bits=bound.bit_length(),max_coefficient_bits=r['max_coefficient_bits'],backend='AS4_BIG_RESIDUAL GMP4096bit',native_caps={'seconds':600,'digits':4096,'core':5000,'full_component':6000,'front':1000})
    (scratch/'input.json').write_text(json.dumps(record,indent=2)+'\n');print('DIRECT_NF_GMP_INPUT_READY',pole,curve,'degree',d,'rank',n,'terms',len(terms),'boundbits',bound.bit_length(),'factors',record['factor_degrees'],'seconds',time.monotonic()-start,flush=True);return record

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--pole',choices=['C1','C2'],default='C1');ap.add_argument('--curve',type=int,choices=[15,38],default=15);ap.add_argument('--cached',type=Path);a=ap.parse_args();export(ROOT/('work/first_I_'+a.pole+'_field_padic_F'+str(a.curve)),a.pole,a.curve,a.cached)
