"""Univariate actual scalar norm factors on the D1-zero h1 cover.

Fieldcoordinate100/40000bits/1m products unchanged.Separate scalar norms
keep1600/250000bits (Gaussian QQ norm3200),whole600s/2GiB,120s stages.
"""
import itertools,json,signal,time
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_diagonal_h1_Q_zero_chart_Koszul_witnesses import run as original
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def run(mode,chart=0):
    start=time.monotonic();B,F,E,t,tt,n,xi,rho,R,W,P,up,um,eu,em,a,amin,ann,canon,L,pair,sig,sample,previous=original(mode,chart);stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();zero,one=E.zero,E.one;total=lambda xs:sum(xs,zero);D=fmpq_poly([1]);records=[];scalar_products=0;scalar_max_degree=0
    def polynomial(p):
        d=p.to_dict();return fmpq_poly([d.get((j,),0)for j in range(max((m[0]for m in d),default=-1)+1)])
    def add(p):
        nonlocal D
        if not p or p.degree()<=0:return
        p=p//p.gcd(p.derivative());p=p/p.leading_coefficient();D=D*p//D.gcd(p);D/=D.leading_coefficient()
    def det(A):
        out=zero
        for pm in itertools.permutations(range(len(A))):
            v=one
            for i,j in enumerate(pm):v*=A[i][j]
            out+=(-1 if sum(pm[i]>pm[j]for i in range(len(A))for j in range(i+1,len(A)))%2 else 1)*v
        return out
    def scalar_norm(c):
        nonlocal scalar_products,scalar_max_degree
        def bound(z):
            nonlocal scalar_max_degree
            for q in[z.real,z.imag,z.den]:
                dd=q.to_dict();assert len(dd)<=100000
                for d in q.degrees():scalar_max_degree=max(scalar_max_degree,int(d));assert d<=1600
                assert all(abs(int(a.numerator)).bit_length()<=250000 and int(a.denominator).bit_length()<=250000 for a in dd.values())
            return z
        def mul(a,b):
            nonlocal scalar_products
            scalar_products+=1;assert scalar_products<=1000000;return bound(a*b)
        v,s1=primitive({0:c},B);nn=v[0].norm();w,s2=primitive({0:nn},B);ww=w[0];bb=bound(mul(ww.a.raw,ww.a.raw)-mul(mul(F.square.raw,ww.b.raw),ww.b.raw));s14=mul(s1.raw,s1.raw);s14=mul(s14,s14);raw=mul(mul(s14,mul(s2.raw,s2.raw)),bb)
        for p in[raw.real,raw.imag,raw.den]:
            dd=p.to_dict();assert len(dd)<=100000 and max(map(int,p.degrees()))<=1600;assert all(abs(int(c.numerator)).bit_length()<=250000 and int(c.denominator).bit_length()<=250000 for c in dd.values())
        aa,cc,den=[polynomial(p)for p in[raw.real,raw.imag,raw.den]];num=aa*aa+cc*cc;assert num.degree()<=3200 and num;add(num);add(den);factors=num.factor()[1];return{'actual_element':encode(c),'first_scalar':encode(s1),'second_scalar':encode(s2),'reduced_scalar_norm':{key:[[list(map(int,m)),str(a)]for m,a in sorted(q.to_dict().items())]for key,q in[('real',bb.real),('imag',bb.imag),('den',bb.den)]},'Gaussian_QQ_norm_numerator':list(map(str,num.coeffs())),'Gaussian_norm_denominator':list(map(str,den.coeffs())),'QQ_norm_numerator_factors':[[list(map(str,p.coeffs())),e]for p,e in factors]}
    def unit(label,c,indices):
        data=scalar_norm(c);records.append({'label':label,'indices':indices,'norm':data});print('Q_ZERO_UNIT_NORM',mode,label,'factors',[(fmpq_poly([fmpq(c)for c in x]).degree(),e)for x,e in[(r[0],r[1])for r in data['QQ_norm_numerator_factors']]],'seconds',time.monotonic()-start,flush=True)
    def select(M,r,label,colslist):
        for rows in itertools.combinations(list(range(len(M)))[chart%len(M):]+list(range(len(M)))[:chart%len(M)],r):
            for cols in colslist:
                if nmod_mat([[sample(M[i][j])for j in cols]for i in rows],1009).det():unit(label,det([[M[i][j]for j in cols]for i in rows]),{'rows':list(rows),'columns':list(cols)});return
        raise AssertionError(('no proper sample minor',label))
    right=[[total(R[k][4*b+c]*up[c]for c in range(4))for b in[0,2,3]]for k in range(6)];left=[[total(R[k][4*c+b]*up[c]for c in range(4))for b in[0,2,3]]for k in range(6)];select(right,3,'right_nil',[(0,1,2)]);select(left,3,'left_nil',[(0,1,2)]);free=next(j for j in range(6)if j not in previous['nil_rows']);unit('ann_basis',ann[0][free],{'free_coordinate':free});unit('a_independence',a[3],{'coordinate':3})
    for tag,x in[('canonical',eu),('second',a)]:
        stage();extra=[[total(R[k][4*b+c]*x[c]for c in range(4))for b in range(4)]for k in range(6)];M=[r+e for r,e in zip(right,extra)];select(M,5,tag+'_rank5',[(0,1,2,3+i,3+j)for i,j in itertools.combinations(list(range(4))[chart%4:]+list(range(4))[:chart%4],2)])
    unit('pairing',det(pair),{'rows':[0,1],'columns':[0,1]})
    poles=set()
    def walk(c):
        if hasattr(c,'raw'):
            q=polynomial(c.den);poles.add(tuple(map(str,q.coeffs())));add(q)
        elif hasattr(c,'a')and hasattr(c,'b'):walk(c.a);walk(c.b)
        elif isinstance(c,(list,tuple)):
            for x in c:walk(x)
    walk([F.square,E.square,R,W,P,a,ann,canon,L,pair]);x=fmpq_poly([0,1]);allowed=x*(x*x-1)*(x*x+1)*(x**4-2*x**3+2*x*x+2*x+1)*(x*x+2*x-1)*(x*x-2*x-1)*(x**4-8*x**3+2*x*x+8*x+1);add(allowed);extra=D//D.gcd(allowed);factor=D.factor()[1];out={'status':'EXACT_Q_ZERO_ZERO_SCALAR_NORM_LOCALIZATION_DISCOVERY','mode':mode,'chart':chart,'original_witnesses':previous,'units':records,'all_regular_scalar_denominators':[list(v)for v in sorted(poles)],'D':list(map(str,D.coeffs())),'Ddegree':D.degree(),'D_factors':[[list(map(str,p.coeffs())),e]for p,e in factor],'extra_outside_Q_model_domain':list(map(str,extra.coeffs())),'extra_degree':extra.degree(),'base_max_degree':B.max_degrees,'base_products':B.multiplications,'scalar_norm_max_degree':scalar_max_degree,'scalar_norm_products':scalar_products};(ROOT/f'work/first_I_diagonal_h1_Q_zero_{mode}_chart{chart}_norm_discovery_report.json').write_text(json.dumps(out,indent=2)+'\n');print('Q_ZERO_NORM_LOCALIZATION',mode,'Ddegree',D.degree(),'extraDegree',extra.degree(),'seconds',time.monotonic()-start,flush=True);return out


if __name__=='__main__':
    import sys
    mode=sys.argv[1];start=time.monotonic()
    try:run(mode,int(sys.argv[2])if len(sys.argv)>2 else 0)
    except Exception as e:(ROOT/f'work/first_I_diagonal_h1_Q_zero_{mode}_norm_discovery_STOP.json').write_text(json.dumps({'status':'Q_ZERO_NORMS_BOUNDED_STOP','mode':mode,'seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
