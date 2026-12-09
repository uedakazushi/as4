"""Expand retained indexed h1 norms as scalar elimination expressions only.

No coefficient-field operation or frozen helper is changed.Input field
coordinates retain100/40000bits;scalar norm formula leaves1600/250000bits,
100000terms/1m scalar products,120s per norm,600s whole,2GiB.
"""
import hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from first_I_reflected_regular_points import ROOT,archive
INPUT='certificates/first_I_diagonal_h1_indexed_closed_Koszul_open.json.gz'


def run(input_path=INPUT,output_name="first_I_diagonal_h1_global_scalar_norm_factors_report.json"):
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.signal(signal.SIGALRM,lambda s,f:(_ for _ in()).throw(TimeoutError('declared scalar norm stage/whole budget')));signal.alarm(120);n,t=sp.symbols('n t');K=GaussianMultivariateFunctionField(n,t);nr,tr=K(n),K(t);T=tr*tr;A=nr+T-7;d1=(T-4)*(nr*nr-6*nr+4*T-7);aa=-(T-4)*(nr*nr*T-3*nr*nr-8*nr*T+26*nr+T*T+7*T-35)/A**2;bb=tr*(nr-3)*(T-4)/A**2;products=0;maxdegree=[0,0];maxterms=0;records=[];old=archive(input_path)
    def bound(c):
        nonlocal maxterms
        for q in[c.real,c.imag,c.den]:
            dd=q.to_dict();maxterms=max(maxterms,len(dd));assert len(dd)<=100000,'scalar100000terms'
            for j,d in enumerate(q.degrees()):maxdegree[j]=max(maxdegree[j],int(d));assert d<=1600,'scalar_norm_degree1600'
            assert all(abs(int(a.numerator)).bit_length()<=250000 and int(a.denominator).bit_length()<=250000 for a in dd.values()),'scalar250000bit'
        return c
    def mul(a,b):
        nonlocal products
        products+=1;assert products<=1000000,'scalar1mproducts';return bound(a*b)
    def add(a,b):return bound(a+b)
    def zero(level):return K.zero if level==0 else(zero(level-1),zero(level-1))
    squares={1:d1,2:(aa,bb),3:((T-4,K.zero),(K.zero,K.zero))}
    def plus(level,a,b):return add(a,b)if not level else(plus(level-1,a[0],b[0]),plus(level-1,a[1],b[1]))
    def negative(level,a):return-a if not level else(negative(level-1,a[0]),negative(level-1,a[1]))
    def times(level,a,b):
        if not level:return mul(a,b)
        ac=times(level-1,a[0],b[0]);bd=times(level-1,a[1],b[1]);ad=times(level-1,a[0],b[1]);bc=times(level-1,a[1],b[0]);return(plus(level-1,ac,times(level-1,squares[level],bd)),plus(level-1,ad,bc))
    def norm(level,a):return plus(level-1,times(level-1,a[0],a[0]),negative(level-1,times(level-1,squares[level],times(level-1,a[1],a[1]))))
    def decode(c,level):
        if level:return(decode(c[0],level-1),decode(c[1],level-1))
        def poly(lit):
            assert all(max(m)<=100 and abs(int(fmpq(v).numerator)).bit_length()<=40000 and int(fmpq(v).denominator).bit_length()<=40000 for m,v in lit),'retained_field_coordinate_caps';return K.context.from_dict({tuple(m):fmpq(v)for m,v in lit})
        return GaussianMultivariateFraction(K,poly(c['real']),poly(c['imag']),poly(c['den']))
    def encode(c):return{key:[[list(map(int,m)),str(v)]for m,v in sorted(q.to_dict().items())]for key,q in[('real',c.real),('imag',c.imag),('den',c.den)]}
    def ev(c,im):
        def pol(q):return sum(int(a.numerator)%1009*pow(int(a.denominator)%1009,-1,1009)*pow(2,m[0],1009)*pow(3,m[1],1009)for m,a in q.to_dict().items())%1009
        d=pol(c.den);assert d;return(pol(c.real)+im*pol(c.imag))*pow(d,-1,1009)%1009
    def factors(q):
        if not q:return[]
        _,ff=q.factor();out=[];product=K.polynomial_one
        for f,e in ff:
            product*=f**e;out.append({'polynomial':[[list(map(int,m)),str(a)]for m,a in sorted(f.to_dict().items())],'exponent':int(e),'bidegree':list(map(int,f.degrees()))})
        assert product*q.leading_coefficient()/product.leading_coefficient()==q
        return out
    report={'status':'GLOBAL_H1_SCALAR_NORM_FACTOR_DISCOVERY_IN_PROGRESS','input_sha256':hashlib.sha256((ROOT/input_path).read_bytes()).hexdigest(),'records':records}
    try:
        for j,rec in enumerate(old['all_twelve_actual_unit_norms']):
            signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));c=decode(rec['actual_tower_element'],3)
            for level in[3,2,1]:c=norm(level,c)
            assert c;matches=[]
            for w in rec['both_Gaussian_finite_witnesses']:v=ev(c,w['i']);assert v==w['determinant'];matches.append({'i':w['i'],'determinant':int(v)})
            if not c.imag:num=c.real;power=2
            elif not c.real:num=c.imag;power=2
            else:
                num=c.real*c.real+c.imag*c.imag;power=1
                dd=num.to_dict();assert len(dd)<=100000 and all(d<=3200 for d in num.degrees());assert all(abs(int(v.numerator)).bit_length()<=250000 and int(v.denominator).bit_length()<=250000 for v in dd.values())

            ff=factors(num);denf=factors(c.den);records.append({'index':j,'label':rec['label'],'actual_expanded_Gaussian_norm':encode(c),'QQ_norm_numerator_factor_base_power':power,'QQ_norm_numerator_factors':ff,'denominator_factors':denf,'both_old_8dim_operator_witnesses_matched':matches});report.update(scalar_max_degrees=list(maxdegree),scalar_products=products,scalar_max_terms=maxterms);(ROOT/'work'/output_name).write_text(json.dumps(report,indent=2)+'\n');print('GLOBAL_H1_NORM_FACTOR',j,rec['label'],'factorDegrees',[x['bidegree']for x in ff],'maxdegree',maxdegree,'seconds',time.monotonic()-start,flush=True)
        report['status']='ALL12_GLOBAL_H1_INDEXED_SCALAR_NORMS_EXACTLY_EXPANDED_AND_FACTORED';signal.alarm(0)
    except Exception as e:report.update(status='BOUNDED_GLOBAL_H1_SCALAR_NORM_EXPANSION_STOP',error=repr(e));raise
    finally:report['seconds']=time.monotonic()-start;(ROOT/'work'/output_name).write_text(json.dumps(report,indent=2)+'\n')
    return report


if __name__=='__main__':
    import sys
    run(*sys.argv[1:])
