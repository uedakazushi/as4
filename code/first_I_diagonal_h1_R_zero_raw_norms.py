"""Raw scalar norm-formula atlas on R0;no enlarged field coordinates.

Input original witness coordinates<=100/40000bits. Only scalar determinant
formula leaves use1600/250000bits/100000terms/1m products,QQ-norm3200;
120s stages/600s whole/2GiB inherited from the witness builder.
"""
import itertools,json,signal,time
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_diagonal_h1_R_zero_chart_Koszul_witnesses import run as original
from first_I_reflected_regular_points import ROOT


def run(mode,chart=0):
    start=time.monotonic();B,F,E,u,tt,n,xi,rho,R,W,P,up,um,eu,em,a,amin,ann,canon,L,pair,sig0,sample0,previous=original(mode,chart);signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));native=[F.square,E.square,R,W,P,up,um,eu,em,a,amin,ann,canon,L,pair];K=B.native;products=0;maxdegree=0;maxterms=0;D=fmpq_poly([1]);records=[]
    def bound(c):
        nonlocal maxdegree,maxterms
        for q in[c.real,c.imag,c.den]:
            dd=q.to_dict();maxterms=max(maxterms,len(dd));assert len(dd)<=100000
            for d in q.degrees():maxdegree=max(maxdegree,int(d));assert d<=1600
            assert all(abs(int(v.numerator)).bit_length()<=250000 and int(v.denominator).bit_length()<=250000 for v in dd.values())
        return c
    def smul(a,b):
        nonlocal products
        products+=1;assert products<=1000000;return bound(a*b)
    def sadd(a,b):return bound(a+b)
    assert not E.square.b;dx,dr=F.square.raw,E.square.a.raw;weights=[K.one,dx,dr,smul(dx,dr)]
    class Raw:
        def __init__(self,v):self.v=tuple(v);assert len(self.v)==4
        def __bool__(self):return any(self.v)
        def __neg__(self):return Raw([-c for c in self.v])
        def __add__(self,c):return Raw([sadd(a,b)for a,b in zip(self.v,raw(c).v)])
        __radd__=__add__
        def __sub__(self,c):return self+-raw(c)
        def __rsub__(self,c):return raw(c)+-self
        def __mul__(self,c):
            c=raw(c);out=[K.zero]*4
            for i,a in enumerate(self.v):
                if not a:continue
                for j,b in enumerate(c.v):
                    if not b:continue
                    v=smul(a,b)
                    if i&j:v=smul(v,weights[i&j])
                    out[i^j]=sadd(out[i^j],v)
            return Raw(out)
        __rmul__=__mul__
        def conjugate(self):return Raw([self.v[0],self.v[1],-self.v[2],-self.v[3]])
    def raw(c):return c if isinstance(c,Raw)else Raw([K(c),K.zero,K.zero,K.zero])
    def convert(c):return Raw([x.raw for x in[c.a.a,c.a.b,c.b.a,c.b.b]])
    zero,one=raw(0),raw(1);R=[[convert(c)for c in row]for row in R];up,um,eu,em,a,amin=[[convert(c)for c in v]for v in[up,um,eu,em,a,amin]];ann=[[convert(c)for c in row]for row in ann];pair=[[convert(c)for c in row]for row in pair];sig=lambda c:Raw([c.v[0],-c.v[1],c.v[2],-c.v[3]]);total=lambda v:sum(v,zero)
    def polynomial(q):
        dd=q.to_dict();return fmpq_poly([dd.get((j,),0)for j in range(max((int(m[0])for m in dd),default=-1)+1)])
    def addpoly(q):
        nonlocal D
        if not q or q.degree()<=0:return
        q=q//q.gcd(q.derivative());q/=q.leading_coefficient();D=D*q//D.gcd(q);D/=D.leading_coefficient()
    def enc(c):return{key:[[list(map(int,m)),str(v)]for m,v in sorted(q.to_dict().items())]for key,q in[('real',c.real),('imag',c.imag),('den',c.den)]}
    def base_sample(c):
        def ev(q):return sum(int(v.numerator)%1009*pow(int(v.denominator)%1009,-1,1009)*pow(2,int(m[0]),1009)for m,v in q.to_dict().items())%1009
        d=ev(c.den);assert d;return(ev(c.real)+469*ev(c.imag))*pow(d,-1,1009)%1009
    xr=3*pow(2,-1,1009)%1009;rr=451 if mode=='quadratic'else 1
    def sample(c):return(sum(base_sample(v)*pow(xr,j%2,1009)*pow(rr,j//2,1009)for j,v in enumerate(c.v)))%1009
    def det(M):
        out=zero
        for pm in itertools.permutations(range(len(M))):
            term=one
            for i,j in enumerate(pm):term*=M[i][j]
            out+=-term if sum(pm[i]>pm[j]for i in range(len(M))for j in range(i+1,len(M)))%2 else term
        return out
    def norm(c):
        a0,a1,b0,b1=c.v;v0=sadd(sadd(smul(a0,a0),smul(dx,smul(a1,a1))),-smul(dr,sadd(smul(b0,b0),smul(dx,smul(b1,b1)))));v1=smul(K(2),sadd(smul(a0,a1),-smul(dr,smul(b0,b1))));out=sadd(smul(v0,v0),-smul(dx,smul(v1,v1)));aa,bb,dd=[polynomial(q)for q in[out.real,out.imag,out.den]];num=aa*aa+bb*bb;assert num and num.degree()<=3200 and len(num.coeffs())<=100000;assert all(abs(int(v.numerator)).bit_length()<=250000 and int(v.denominator).bit_length()<=250000 for v in num.coeffs());addpoly(num);addpoly(dd);ff=num.factor()[1];product=fmpq_poly([1])
        for q,e in ff:product*=q**int(e)
        assert product*num.leading_coefficient()/product.leading_coefficient()==num
        return{'scalar_formula_coordinates':[enc(v)for v in c.v],'actual_expanded_Gaussian_norm4':enc(out),'Gaussian_QQ_norm_numerator':list(map(str,num.coeffs())),'Gaussian_norm_denominator':list(map(str,dd.coeffs())),'QQ_norm_numerator_factors':[[list(map(str,q.coeffs())),int(e)]for q,e in ff]}
    def unit(label,c,indices):records.append({'label':label,'source_indices':indices,'norm':norm(c)});print('R_RAW_SCALAR_NORM',mode,chart,label,'maxscalar',maxdegree,'seconds',time.monotonic()-start,flush=True)
    transforms=[lambda z:z,lambda z:z.conjugate(),sig,lambda z:sig(z.conjugate())]
    def select(M,r,label,colslist):
        combo=zero;values=[0]*4;terms=[]
        for rows in itertools.combinations(list(range(len(M)))[chart%len(M):]+list(range(len(M)))[:chart%len(M)],r):
            for cols in colslist:
                vv=[int(nmod_mat([[sample(phi(M[i][j]))for j in cols]for i in rows],1009).det())for phi in transforms]
                if not any(vv[k]and not values[k]for k in range(4)):continue
                lam=next(lam for lam in range(1,6)if all((values[k]+lam*vv[k])%1009 for k in range(4)if values[k]or vv[k]));combo+=lam*det([[M[i][j]for j in cols]for i in rows]);values=[(v+lam*w)%1009 for v,w in zip(values,vv)];terms.append({'coefficient':lam,'rows':list(rows),'columns':list(cols)})
                if all(values):unit(label,combo,{'positive_minor_combination':terms});return
        raise AssertionError(('no full four-sector positive source-minor combination',mode,label))
    right=[[total(R[k][4*b+c]*up[c]for c in range(4))for b in[0,2,3]]for k in range(6)];left=[[total(R[k][4*c+b]*up[c]for c in range(4))for b in[0,2,3]]for k in range(6)];select(right,3,'right_nil',[(0,1,2)]);select(left,3,'left_nil',[(0,1,2)]);free=next(j for j in range(6)if j not in previous['nil_rows']);unit('ann_basis',ann[0][free],{'coordinate':free});chosen=None
    for lam in range(9):
        c=a[0]+lam*a[2]+lam*lam*a[3]
        if all(sample(phi(c))for phi in transforms):chosen=lam,c;break
    assert chosen;lam,c=chosen;unit('a_independence',c,{'linear_functional':[1,0,lam,lam*lam]})
    for label,x in[('canonical',eu),('second',a)]:
        extra=[[total(R[k][4*b+c]*x[c]for c in range(4))for b in range(4)]for k in range(6)];M=[r+e for r,e in zip(right,extra)];select(M,5,label+'_rank5',[(0,1,2,3+i,3+j)for i,j in itertools.combinations(list(range(4))[chart%4:]+list(range(4))[:chart%4],2)])
    unit('pairing',det(pair),{'rows':[0,1],'columns':[0,1]});poles=set()
    def walk(c):
        if hasattr(c,'raw'):q=polynomial(c.den);poles.add(tuple(map(str,q.coeffs())));addpoly(q)
        elif hasattr(c,'a')and hasattr(c,'b'):walk(c.a);walk(c.b)
        elif isinstance(c,(list,tuple)):
            for z in c:walk(z)
    walk(native);x=fmpq_poly([0,1]);allowed=x*(x*x-1)*(x*x+1)*(2*x*x-1)*(2*x*x+1)*(2*x**4-2*x**3-x*x+2*x+1)*(2*x**4+2*x**3-x*x-2*x+1)*(4*x**4+1)*(2*x**4-x*x+1)*(4*x**8-6*x**6+5*x**4-2*x*x+1)*(4*x**6-4*x**4+x*x+1);addpoly(allowed);out={'status':'EXACT_R_CURVE_SEVEN_RAW_SCALAR_NORMS_AND_ALL_NATIVE_SOURCE_POLES','mode':mode,'chart':chart,'original_native_witnesses':previous,'all7_scalar_norm_formula_data':records,'all_native_coordinate_poles':[list(p)for p in sorted(poles)],'D':list(map(str,D.coeffs())),'Ddegree':D.degree(),'allowed_model_domain':list(map(str,allowed.coeffs())),'native_coordinate_max_degree':B.max_degrees,'raw_scalar_max_degree':maxdegree,'raw_scalar_max_terms':maxterms,'raw_scalar_products':products};signal.alarm(0);(ROOT/f'work/first_I_diagonal_h1_R_zero_{mode}_chart{chart}_raw_norms_report.json').write_text(json.dumps(out,indent=2)+'\n');print('R_RAW_ALL_SEVEN_NORMS',mode,chart,'Ddegree',D.degree(),'native',B.max_degrees,'scalar',maxdegree,'products',products,'seconds',time.monotonic()-start,flush=True);return out


if __name__=='__main__':
    import sys
    run(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 0)
