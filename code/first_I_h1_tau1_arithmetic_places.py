#!/usr/bin/env python3
"""Further closed fibers:primitive algebras and separating declared places.

120s/2GiB,one at most48-dimensional algebra and one primitive linear form T+i+k.
No simple-root assumption:separation proves the original order has the
declared residue,even when a chosen primitive basis is not integral at the selected prime.
"""
import hashlib,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,nmod_poly
from first_I_reflected_regular_points import ROOT,archive


def compute(index,prime,ci=1,ck=1):
    signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic()
    inp=archive('certificates/first_I_h1_uniform_Koszul_open.json.gz')
    fs=[fmpq_poly([fmpq(x)for x in q])for q in inp['squarefree_exception_factors']if len(q)>2]
    f=fs[index-1];d=f.degree();assert d in[6,12] and len(f.factor()[1])==1
    n=4*d;T=fmpq_poly([0,1]);D0=T*(T-4)*(T-3);M=fmpq_mat(n,n)
    def add(col,sector,poly):
        poly=poly%f
        for e,c in enumerate(poly.coeffs()):M[sector*d+e,col]+=c
    for a in range(2):
        for b in range(2):
            sector=a+2*b
            for e in range(d):
                col=sector*d+e
                add(col,sector,T**(e+1));add(col,1-a+2*b,ci*(-1 if a else 1)*T**e);add(col,a+2*(1-b),ck*(D0 if b else fmpq_poly([1]))*T**e)
    v=fmpq_mat([[int(j==0)]for j in range(n)]);K=fmpq_mat(n,n)
    for j in range(n):
        for i in range(n):K[i,j]=v[i,0]
        v=M*v
    assert K.rank()==n;Ki=K.inv();assert K*Ki==fmpq_mat([[int(i==j)for j in range(n)]for i in range(n)])
    chi=M.charpoly();assert chi.degree()==n and chi.gcd(chi.derivative()).degree()==0
    scalar,factors=chi.factor();assert all(e==1 for q,e in factors)
    maps=[fmpq_poly([Ki[j,index]for j in range(n)])for index in[1,d,2*d]]
    def compose(poly,value,g):
        out=fmpq_poly([])
        for c in reversed(poly.coeffs()):out=(out*value+c)%g
        return out
    records=[];p=prime;x=nmod_poly([0,1],p)
    def reduced(poly):
        assert all(int(c.denominator)%p for c in poly.coeffs())
        return nmod_poly([int(c.numerator)*pow(int(c.denominator),-1,p)%p for c in poly.coeffs()],p)
    ff=reduced(f);assert ff(1)==0
    for g,e in factors:
        tau,ii,k=[q%g for q in maps]
        assert not compose(f,tau,g)and not(ii*ii+1)%g and not(k*k-tau*(tau-4)*(tau-3))%g
        places=[]
        roots=[r for r in range(p)if r*r%p==6]
        assert len(roots)==2
        for imag in[r for r in range(p)if(r*r+1)%p==0]:
            for kappa in roots:
                alpha=(1+ci*imag+ck*kappa)%p
                if reduced(g)(alpha):continue
                gcds=[];separating=True
                for other in[r for r in range(p)if(r*r+1)%p==0]:
                    q=(nmod_poly([alpha-ci*other],p)-x)**2-ck*ck*x*(x-4)*(x-3)
                    h=ff.gcd(q);gcds.append([int(c)for c in h.coeffs()])
                    if other==imag:
                        if h.degree()<=0:separating=False
                        while h.degree()>0:
                            h,remainder=divmod(h,x-1)
                            if remainder:separating=False;break
                    elif h.degree()!=0:separating=False
                if separating:places.append({'prime':p,'T_residue':1,'i_residue':imag,'k_residue':kappa,'primitive_residue':alpha,'full_original_order_separation_gcds':gcds})
        records.append({'irreducible_field_polynomial':list(map(str,g.coeffs())),'degree':int(g.degree()),'T_i_k_polynomial_maps':[[str(c)for c in q.coeffs()]for q in[tau,ii,k]],'positive_separating_places':places})
        print('H1_CLOSED_COMPONENT',g.degree(),'places',[(r['prime'],r['i_residue'])for r in places],flush=True)
    report={'status':'H1_TAU1_CLOSED_ORIGINAL_ORDER_SEPARATING_PLACE_DISCOVERY','primitive_linear_form':[1,ci,ck],'parameter_factor':list(map(str,f.coeffs())),'primitive_charpoly':list(map(str,chi.coeffs())),'dimension':n,'records':records,'all_components_have_declared_prime_place':all(r['positive_separating_places']for r in records),'source_hash':hashlib.sha256((ROOT/'code/first_I_tau_line_h1_quadratic_tensor.py').read_bytes()).hexdigest()}
    signal.alarm(0);print('H1_CLOSED_PLACE_DISCOVERY',report['all_components_have_declared_prime_place'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--index',type=int,required=True);parser.add_argument('--prime',type=int,required=True);parser.add_argument('--ci',type=int,default=1);parser.add_argument('--ck',type=int,default=1);args=parser.parse_args();report=compute(args.index,args.prime,args.ci,args.ck);p=ROOT/'work'/('first_I_h1_tau1_F'+str(args.index)+'_arithmetic_places_c'+str(args.ci)+'_d'+str(args.ck)+'.json');assert not p.exists();p.write_text(json.dumps(report,indent=2)+'\n')
