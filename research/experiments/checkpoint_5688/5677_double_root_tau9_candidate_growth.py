from pathlib import Path
import json,gzip,sys,time,itertools,functools,math
sys.path.insert(0,'code');sys.path.insert(0,'work')
import importlib.util
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat
from exact_number_field_polynomial import NumberFieldPolynomial
import sympy as S
st=time.monotonic();spec=importlib.util.spec_from_file_location('double_model','work/5668_double_cubic_fixed_xy_model.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);m=mod.build_double_cubic_sample_model('.');lit=json.load(open('work/5676_double_root_tau9_components.json'));q=fmpq_poly([fmpq(c)for c in lit['univariate_polynomial_coefficients']]);nf=NumberFieldPolynomial(q);zz=fmpq_poly([]);oo=fmpq_poly([1]);kk=fmpq_poly([0,1]);u=S.Symbol('u');sq=sum(S.Rational(str(c))*u**j for j,c in enumerate(q.coeffs()));assert S.Poly(sq,u,extension=S.I).is_irreducible
small=fmpq_mpoly_ctx.get(('r','z'));r,z=small.gens();rp=fmpq_mpoly(lit['w4_polynomial'],small);dd=rp.to_dict();assert all(a==0 for a,b in dd);R=fmpq_poly([dd.get((0,j),0)for j in range(max(b for a,b in dd)+1)])%q;ws=[zz]*7;ws[4]=R;ws[5]=kk;ws[6]=oo;cx=fmpq_mpoly_ctx.get(('s',)+tuple('w'+str(i)for i in range(7)))
for text in lit['linear_conditions']:
    poly=fmpq_mpoly(text,cx);terms=poly.to_dict();hit=next(j for j in range(4)if any(e[j+1]for e in terms));leading=fmpq(0);rest=zz
    for ex,c in terms.items():
        assert sum(ex)==1 and ex[0]==0;k=next(j for j in range(7)if ex[j+1])
        if k==hit:leading+=c
        else:rest+=ws[k]*c
    ws[hit]=-rest/leading%q
point=json.load(gzip.open('work/5670_double_point_witnesses/tau9.json.gz','rt'));L=[[fmpq(c)for c in row]for row in point['linear_forms']];piv=point['linear_pivot_columns'];free=point['linear_free_columns'];assert len(piv)==5 and len(free)==7;Z=[zz]*12
for k,v in zip(free,ws):Z[k]=v
for i,k in enumerate(piv):Z[k]=-sum((Z[j]*L[i][j]for j in free),zz)%q
V=[v*3**b%q for v,b in zip(Z,m['weights'])]
def ev(poly):
    out=zz
    for ex,c in poly.to_dict().items():
        term=fmpq_poly([c*3**int(ex[12])])
        for j,e in enumerate(ex[:12]):
            if e:term=term*V[j]**int(e)%q
        out=(out+term)%q
    return out
CC=[[ev(p)for p in row]for row in m['C']]
@functools.cache
def pf(ix):
    if not ix:return oo
    return sum(((-1)**(j+1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zz)%q
P=pf(tuple(range(6)));assert P and all(not ev(p)for p in m['Q']);assert all(not pf(ix)for ix in itertools.combinations(range(12),8));print('ALL_FOUR_CONJUGATE_ORIGINAL_CANDIDATES_PUNIT_RANK6_VERIFIED',time.monotonic()-st,flush=True)
# Gaussian pair arithmetic over the irreducible quartic field.
class E:
    __slots__=('a','b')
    def __init__(self,a=zz,b=zz):self.a=a if isinstance(a,fmpq_poly)else fmpq_poly([a]);self.b=b if isinstance(b,fmpq_poly)else fmpq_poly([b])
    def __bool__(self):return bool(self.a or self.b)
    def __add__(self,v):
        if not isinstance(v,E):v=E(v)
        return E(self.a+v.a,self.b+v.b)
    __radd__=__add__
    def __neg__(self):return E(-self.a,-self.b)
    def __mul__(self,v):
        if not isinstance(v,E):v=E(v)
        return E((self.a*v.a-self.b*v.b)%q,(self.a*v.b+self.b*v.a)%q)
    __rmul__=__mul__
zero=E();one=E(1);ii=E(0,1);frame=[[zero]*12 for _ in range(16)]
for j,entries in enumerate([[(1,fmpq(1,2)),(4,fmpq(1,2))],[(3,fmpq(1,2)),(12,fmpq(1,2))],[(7,fmpq(1,2)),(13,fmpq(1,2)),(0,-1)],[(11,fmpq(1,2)),(14,fmpq(1,2))],[(15,1),(2,fmpq(-1,2)),(8,fmpq(-1,2))],[(5,1),(10,1),(0,5),(2,fmpq(17,8)),(8,fmpq(17,8)),(6,fmpq(3,2)),(9,fmpq(3,2))]]):
    for at,c in entries:frame[at][j]=E(c)
for j,(a,b)in enumerate(itertools.combinations(range(4),2)):frame[4*a+b][j+6]=ii;frame[4*b+a][j+6]=-ii
rels=[[sum((frame[w][j]*E(CC[j][col])for j in range(12)),zero)for w in range(16)]for col in range(6)]
for rel in rels:
    den=math.lcm(*(int(c.denominator)for v in rel for p in [v.a,v.b]for c in p.coeffs()));content=math.gcd(*(int(c*den)for v in rel for p in [v.a,v.b]for c in p.coeffs()));scale=fmpq(den,content)
    for j,v in enumerate(rel):rel[j]=E(v.a*scale,v.b*scale)
result={}
for degree in [3,4]:
    begin=time.monotonic();dim=4**degree;nrows=6*(degree-1)*4**(degree-2);A=fmpq_mat(8*nrows,8*dim);k=0
    for rel in rels:
        for shift in range(degree-1):
            for before in itertools.product(range(4),repeat=shift):
                for after in itertools.product(range(4),repeat=degree-2-shift):
                    vec={}
                    for ab,c in enumerate(rel):
                        if not c:continue
                        word=before+divmod(ab,4)+after;ix=0
                        for a in word:ix=4*ix+a
                        vec[ix]=c
                    for e in range(8):
                        basis=E(kk**e if e<4 else zz,kk**(e-4)if e>=4 else zz)
                        for ix,c in vec.items():
                            v=c*basis
                            for j,co in enumerate(v.a.coeffs()):A[8*k+e,8*ix+j]=co
                            for j,co in enumerate(v.b.coeffs()):A[8*k+e,8*ix+4+j]=co
                    k+=1
    assert k==nrows;rank=A.rank();assert rank%8==0;hh=dim-rank//8;result[str(degree)]=hh;print('EXACT_ALL_FOUR_DOUBLE_CANDIDATES_HILBERT',degree,hh,'QQrank',rank,'seconds',time.monotonic()-begin,flush=True)
report={'status':'PASS_EXACT_GROWTH_OF_FOUR_ORIGINAL_CANDIDATES_EXHAUSTION_LIFTS_PENDING','field_modulus':list(map(str,q.coeffs())),'Gaussian_extension_irreducible':True,'x':'5','y':'17/4','t':'3','V_coefficients':[list(map(str,v.coeffs()))for v in V],'hilbert_dimensions':result,'seconds':time.monotonic()-st};Path('work/5677_double_root_tau9_candidate_growth.json').write_text(json.dumps(report,indent=2)+'\n')
