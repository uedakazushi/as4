#!/usr/bin/env python3
"""Bounded factored-prime input for two-component integer theta columns."""
import argparse,json,time
from pathlib import Path
from flint import fmpz_poly,nmod_poly,nmod_mat
from sympy import prevprime
from first_I_reflected_regular_points import ROOT
from first_I_quadratic_scalar_norms import WITNESSES,parameters

def export(path,scratch,extension=False,aggregate=False):
    start=time.monotonic();r=json.loads(path.read_text());g=fmpz_poly(r['field_polynomial']);d=g.degree();assert d<=(128 if aggregate else 64)and(not aggregate or extension)
    Z=fmpz_poly([]);sources=[{int(i):tuple(fmpz_poly(q)for q in pair)for i,pair in dd.items()}for dd in r['sources']];target={int(i):tuple(fmpz_poly(q)for q in pair)for i,pair in r['target'].items()}
    pp,kk,tt=WITNESSES[r['pole'],r['original_curve']];a,b,c=parameters(r['pole']);theta=int(a(kk))*tt%pp
    def value(dd,i):u,v=dd.get(i,(Z,Z));return (int(u(kk))+theta*int(v(kk)))%pp
    M=nmod_mat([[value(dd,i)for dd in sources]for i in range(495)],pp);n=M.rank()
    assert n<=500 and nmod_mat([row+[value(target,i)]for i,row in enumerate(M.tolist())],pp).rank()==n
    weights=[sum(sum(sum(bool(c)for c in q.coeffs())for q in pair)for pair in dd.values())for dd in sources];order=sorted(range(len(sources)),key=lambda i:(weights[i],i))
    R,rk=nmod_mat([[M[i,j]for j in order]for i in range(495)],pp).rref();assert rk==n
    cols=[order[next(j for j in range(len(order))if R[i,j])]for i in range(n)]
    RR,rk=nmod_mat([[M[i,j]for i in range(495)]for j in cols],pp).rref();assert rk==n;rows=[next(j for j in range(495)if RR[i,j])for i in range(n)]
    trial=2**23;best=None
    for ix in range(64):
        trial=int(prevprime(trial));q=nmod_poly(g.coeffs(),trial)
        if q.degree()!=d:continue
        fs=list(q.factor()[1])
        if any(e!=1 for h,e in fs):continue
        score=max(h.degree()for h,e in fs)
        if best is None or score<best[0]:best=score,trial
        if score<=6:break
    print('THETA_PRIME_PATTERN64_BEST',best,'rank',n,flush=True)
    if extension:
        assert best and n*n*d<=5000**2,'aggregate compressed Fq coefficient-storage gate'
    else:assert best and best[0]*n<=6000 and best[0]*n-5000<=1000,'unchanged modular component/front gates'
    p=best[1];G=nmod_poly(g.coeffs(),p);G*=pow(int(G.leading_coefficient()),-1,p);factors=[h for h,e in G.factor()[1]];CRT=[]
    for h in factors:
        q=G//h;hh,s,t=q.xgcd(h);assert hh.degree()==0;E=q*s*pow(int(hh[0]),-1,p)%G
        for j in range(h.degree()):CRT.append([int((E*nmod_poly([0]*j+[1],p)%G)[a])for a in range(d)])
    ell=[fmpz_poly(r['ell0']),fmpz_poly(r['ell1'])];L=nmod_poly(ell[1].coeffs(),p);assert L.gcd(G).degree()==0
    md=max([q.degree()+d-1 for j in cols for pair in sources[j].values()for q in pair if q]+[q.degree()+d-1 for q in ell]+[q.degree()for pair in target.values()for q in pair if q]);assert md<=(256 if aggregate else 160)
    if aggregate:assert 2*495*(md+1)<=200000 and all(h.degree()<=64 for h in factors)
    terms=[];rowbound=[0]*495
    for j,col in enumerate(cols):
        for i,pair in sources[col].items():
            for t,q in enumerate(pair):
                for a,c in enumerate(q.coeffs()):
                    c=int(c)
                    if c:terms.append((i,j,a,t,c));rowbound[i]+=abs(c)
    assert len(terms)<=1000000 and 2*495<=1000
    rhs=[[list(map(int,q.coeffs()))for q in target.get(i,(Z,Z))]for i in range(495)]
    bound=max(sum(map(abs,q))for pair in rhs for q in pair)+2*p*(max(rowbound)+sum(abs(int(v))for v in g.coeffs())+sum(abs(int(v))for q in ell for v in q.coeffs()));assert bound.bit_length()<=4096
    out=scratch/'native';out.mkdir(parents=True,exist_ok=True)
    (out/'header.txt').write_text(f'{p} 495 {n} {d} {md} 5000 4096 600 {len(terms)} {len(factors)}\n');(out/'g.txt').write_text(' '.join(map(str,g.coeffs()))+'\n');(out/'rows.txt').write_text(' '.join(map(str,rows))+'\n')
    (out/'ell.txt').write_text(''.join(str(len(q.coeffs()))+' '+' '.join(map(str,q.coeffs()))+'\n'for q in ell))
    with(out/'source.txt').open('w')as fp:
        for v in terms:fp.write(' '.join(map(str,v))+'\n')
    (out/'rhs.txt').write_text(''.join(str(len(q))+' '+' '.join(map(str,q))+'\n'for pair in rhs for q in pair))
    (out/'factors.txt').write_text(''.join(str(h.degree())+' '+' '.join(str(int(h[a]))for a in range(h.degree()+1))+'\n'for h in factors))
    (out/'crt.txt').write_text('\n'.join(' '.join(map(str,v))for v in CRT)+'\n')
    inp={k:r[k]for k in ['pole','original_curve','field_polynomial','ell0','ell1','substitution']};inp.update(status='THETA_INPUT_ONLY_NOT_MEMBERSHIP',selected_sources=cols,selected_rows=rows,prime=p,factor_degrees=[h.degree()for h in factors],source_terms=len(terms),integer_residual_bound_bits=bound.bit_length(),max_k_degree=md,inverse_backend='compressed_Fq_with_aggregate25m_coefficient_storage'if extension else'unrolled_Fp_core5000_full6000_front1000',aggregate_global_fields=aggregate)
    (scratch/'input.json').write_text(json.dumps(inp,indent=2)+'\n');print('THETA_INTEGER_INPUT_READY',r['pole'],r['original_curve'],'rank',n,'terms',len(terms),'boundbits',bound.bit_length(),'seconds',time.monotonic()-start,flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('profile',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--extension-matrices',action='store_true');ap.add_argument('--aggregate-fields',action='store_true');a=ap.parse_args();export(a.profile,a.output,a.extension_matrices,a.aggregate_fields)
