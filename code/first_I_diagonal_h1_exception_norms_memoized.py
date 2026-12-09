"""Cached finite-basis source norms over the26 exact intersection field points.

No large bivariate norm is expanded. Quotient degrees<=16,1m products,
250000bit scalar coefficients,120s per field/600s whole,2GiB.
Both t signs,Gaussian signs and all8 coefficient-algebra points are included
by exact finite-free scalar norms,not a finite-prime observation.
"""
from flint import fmpq,fmpq_poly
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction


class ScalarField:
    def __init__(self,g):self.g=g;self.products=0;self.maxbits=0;self.zero=Scalar(self,fmpq_poly([]));self.one=Scalar(self,fmpq_poly([1]));self.generator=Scalar(self,fmpq_poly([0,1]))
    def __call__(self,x):
        if isinstance(x,Scalar):assert x.F is self;return x
        return Scalar(self,x if isinstance(x,fmpq_poly)else fmpq_poly([fmpq(x)]))


class Scalar:
    def __init__(self,F,v):
        self.F=F;self.v=v%F.g
        for a in self.v.coeffs():F.maxbits=max(F.maxbits,abs(int(a.numerator)).bit_length(),int(a.denominator).bit_length());assert F.maxbits<=250000
    def __bool__(self):return bool(self.v)
    def __eq__(self,x):
        if isinstance(x,NativeQuadraticFraction):return NotImplemented
        return self.v==self.F(x).v
    def __neg__(self):return Scalar(self.F,-self.v)
    def __add__(self,x):
        if isinstance(x,NativeQuadraticFraction):return NotImplemented
        return Scalar(self.F,self.v+self.F(x).v)
    __radd__=__add__
    def __sub__(self,x):return self+-self.F(x)
    def __rsub__(self,x):return self.F(x)+-self
    def __mul__(self,x):
        if isinstance(x,NativeQuadraticFraction):return NotImplemented
        self.F.products+=1;assert self.F.products<=1000000;return Scalar(self.F,self.v*self.F(x).v)
    __rmul__=__mul__
    def __truediv__(self,x):
        x=self.F(x);d,u,v=x.v.xgcd(self.F.g);assert d.degree()==0 and d[0];return self*Scalar(self.F,u/d[0])
    def __rtruediv__(self,x):return self.F(x)/self
    def __pow__(self,k):
        if k<0:return(self.F.one/self)**(-k)
        return Scalar(self.F,self.v**int(k))


def compute(fields,chart):
    reports=[]
    for field in fields['fields']:
        g=fmpq_poly([fmpq(c)for c in field['n_minpoly']]);K=ScalarField(g);T=K(fmpq_poly([fmpq(c)for c in field['T_image']]));J=NativeQuadraticFunctionField(K,T);M=NativeQuadraticFunctionField(J,J(-1));embed=lambda c:NativeQuadraticFraction(M,J(K(c)),J.zero);n=embed(K.generator);t=NativeQuadraticFraction(M,J.generator,J.zero);im=M.generator;A=n+t*t-7;d1=(t*t-4)*(n*n-6*n+4*t*t-7);a=-(t*t-4)*(n*n*t*t-3*n*n-8*n*t*t+26*n+t**4+7*t*t-35)/A**2;b=t*(n-3)*(t*t-4)/A**2;F=NativeQuadraticFunctionField(M,d1);lift=lambda c:NativeQuadraticFraction(F,c,M.zero);E=NativeQuadraticFunctionField(F,lift(a)+F.generator*lift(b));Q=NativeQuadraticFunctionField(E,NativeQuadraticFraction(E,lift(t*t-4),F.zero));tower=[M,F,E,Q]
        polynomial_cache={};leaf_cache={};npowers=[K.one];Tpowers=[K.one]
        def polynomial(lit):
            key=tuple((tuple(m),str(c))for m,c in lit)
            if key in polynomial_cache:return polynomial_cache[key]
            even,odd=K.zero,K.zero
            for powers,c in lit:
                i,j=map(int,powers)
                while len(npowers)<=i:npowers.append(npowers[-1]*K.generator)
                while len(Tpowers)<=j//2:Tpowers.append(Tpowers[-1]*T)
                term=K(fmpq(c))*npowers[i]*Tpowers[j//2]
                if j%2:odd+=term
                else:even+=term
            out=NativeQuadraticFraction(M,NativeQuadraticFraction(J,even,odd),J.zero);polynomial_cache[key]=out;return out
        def leaf(c):
            key=tuple((k,tuple((tuple(m),str(v))for m,v in c[k]))for k in['real','imag','den'])
            if key not in leaf_cache:leaf_cache[key]=(polynomial(c['real'])+im*polynomial(c['imag']))/polynomial(c['den'])
            return leaf_cache[key]
        def decode(c,k):return leaf(c)if k==0 else NativeQuadraticFraction(tower[k],decode(c[0],k-1),decode(c[1],k-1))
        def positive(value):
            if not value:return {'nonzero':False}
            inv=K.one/value;assert value*inv==K.one;return{'value':list(map(str,value.v.coeffs())),'inverse_mod_minpoly':list(map(str,inv.v.coeffs()))}
        poles=[]
        for lit in chart['all_regular_coordinate_denominator_polynomials']:poles.append(positive(polynomial(lit).norm().norm()))
        norms=[]
        for rec in chart['all_twelve_actual_unit_norms']:
            c=decode(rec['actual_tower_element'],3)
            for _ in range(5):c=c.norm()
            norms.append({'label':rec['label'],'unit':positive(c)})
        reports.append({'n_minpoly':field['n_minpoly'],'T_image':field['T_image'],'n_degree':field['degree'],'all_t_signs_and_Gaussian_signs_included':True,'all_final_coordinate_pole_norms':poles,'all12_exact_scalar_source_unit_norms':norms,'all_units_nonzero':all(x['unit'].get('nonzero',True)for x in norms),'scalar_products':K.products,'max_scalar_coefficient_bits':K.maxbits});print('THIRD_CHART_ALL_EXCEPTION_NORMS',field['degree'],'products',K.products,'bits',K.maxbits,'zeros',[x['label']for x in norms if x['unit'].get('nonzero')is False],flush=True)
    return reports
