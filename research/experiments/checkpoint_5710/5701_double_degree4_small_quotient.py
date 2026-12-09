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
from flint import nmod_mat,nmod_poly
stage=time.monotonic();basis=[E(kk**e,zz)if e<4 else E(zz,kk**(e-4))for e in range(8)]
def encode(v):return [v.a[j]for j in range(4)]+[v.b[j]for j in range(4)]
def realify(M):
    nr,nc=len(M),len(M[0]);out=fmpq_mat(8*nr,8*nc)
    for i,row in enumerate(M):
        for j,c in enumerate(row):
            if not c:continue
            for k,bb in enumerate(basis):
                for e,v in enumerate(encode(c*bb)):
                    if v:out[8*i+e,8*j+k]=v
    return out
for prime in S.primerange(1000,3000):
    prime=int(prime)
    if prime%4!=1:continue
    try:
        rat=lambda c:int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
        qm=nmod_poly([rat(c)for c in q.coeffs()],prime);lin=[p for p,e in qm.factor()[1]if p.degree()==1]
        if not lin:continue
        root=(-int(lin[0][0])*pow(int(lin[0][1]),-1,prime))%prime;ip=[p for p,e in nmod_poly([1,0,1],prime).factor()[1]if p.degree()==1];iroot=(-int(ip[0][0])*pow(int(ip[0][1]),-1,prime))%prime
        def sample(v):return (sum(rat(c)*pow(root,j,prime)for j,c in enumerate(v.a.coeffs()))+iroot*sum(rat(c)*pow(root,j,prime)for j,c in enumerate(v.b.coeffs())))%prime
        check=[sample(c)for row in rels for c in row]
        break
    except (ValueError,ZeroDivisionError):continue
else:raise AssertionError('NO_GOOD_SPLIT_PRIME')
print('POSITIVE_SELECTION_EMBEDDING',prime,root,iroot,time.monotonic()-stage,flush=True)
R2=nmod_mat([[sample(c)for c in row]for row in rels],prime);R2r,r2=R2.rref();assert r2==6;piv2=[next(j for j in range(16)if R2r[i,j])for i in range(6)];free2=[j for j in range(16)if j not in piv2];B2=realify([[rels[i][j]for j in piv2]for i in range(6)]);det2=B2.det();assert det2
src3=[]
for rel in rels:
    for shift in range(2):
        for letter in range(4):
            v=[zero]*64
            for ab,c in enumerate(rel):
                a,b=divmod(ab,4);ix=16*a+4*b+letter if shift==0 else 16*letter+4*a+b;v[ix]=c
            src3.append(v)
AM=nmod_mat([[sample(c)for c in row]for row in src3],prime);RR,r3=AM.rref();assert r3==44;wordp=[next(j for j in range(64)if RR[i,j])for i in range(44)];TT,rt=AM.transpose().rref();sourcep=[next(j for j in range(48)if TT[i,j])for i in range(44)];assert rt==44;free3=[j for j in range(64)if j not in wordp];BF=[[src3[j][i]for i in wordp]for j in sourcep];B3=realify(BF);rhs=fmpq_mat(352,20)
for i,j in enumerate(sourcep):
    for k,word in enumerate(free3):
        for e,c in enumerate(encode(-src3[j][word])):rhs[8*i+e,k]=c
print('SMALL_DEGREE3_DIXON_START',time.monotonic()-stage,flush=True);XX=B3.solve(rhs,algorithm='dixon');assert B3*XX==rhs;nf3=[[zero]*20 for _ in range(64)]
for k,word in enumerate(free3):nf3[word][k]=one
for i,word in enumerate(wordp):
    for k in range(20):nf3[word][k]=E(fmpq_poly([XX[8*i+e,k]for e in range(4)]),fmpq_poly([XX[8*i+4+e,k]for e in range(4)]))
for rel in src3:
    for k in range(20):assert not sum((c*nf3[word][k]for word,c in enumerate(rel)if c),zero)
print('SMALL_DEGREE3_ALL48_RELATIONS_AND20BASIS_EXACT',time.monotonic()-stage,flush=True)
M4=[[zero]*60 for _ in range(80)]
for j,rel in enumerate(rels):
    for k,suffix in enumerate(free2):
        x,y=divmod(suffix,4)
        for ab,c in enumerate(rel):
            if not c:continue
            a,b=divmod(ab,4);word=16*b+4*x+y
            for v in range(20):
                if nf3[word][v]:M4[20*a+v][10*j+k]=M4[20*a+v][10*j+k]+c*nf3[word][v]
QQ4=realify(M4);print('SMALL_DEGREE4_640_BY480_QQ_RANK_START',time.monotonic()-stage,flush=True);rank4=QQ4.rank();assert rank4==344;H4=80-rank4//8;assert H4==37
report={'status':'PASS_INDEPENDENT_EXACT_QUOTIENT_REPLAY_OF_FIXED_DOUBLE_POINT_H4_37','prime_for_positive_selection_only':prime,'kappa_mod_prime':root,'i_mod_prime':iroot,'A2_word_basis':free2,'A2_pivot_realification_det':str(det2),'A3_pivot_words':wordp,'A3_source_columns':sourcep,'A3_basis_words':free3,'A3_all48_original_relation_vectors_reduced_zero':True,'A3_dimension':20,'A4_quotient_matrix_field_shape':[80,60],'A4_quotient_matrix_QQ_shape':[640,480],'A4_exact_QQ_rank':rank4,'A4_dimension':H4,'argument':'A4=(V tensor A3)/(R tensor A2), since R tensor R lies in V tensor I3. All selected blocks checked exactly overQQ, all original degree3 sources checked; full quotient degree4 rank computed.','seconds_after_original_field_and_relations':time.monotonic()-stage,'total_seconds':time.monotonic()-st};Path('work/5701_double_degree4_small_quotient.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['total_seconds'],flush=True)
