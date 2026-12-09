from pathlib import Path
import sys,json,time,functools,itertools
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
st=time.monotonic();hs,ts=S.symbols('h t');K=GaussianMultivariateFunctionField(hs,ts);F=IteratedQuadraticAlgebra(K,2);E=F.generator;H,T=F(K(hs)),F(K(ts));U=H**3
BB=(T-E)**2/(2*(3-E*T));AA=BB+1;Y=(AA*U+BB)/(H*H);X=(BB*U+AA)/H
assert X==1/H+Y*H-H*H
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('v4','v5','hh','x','y','t'))
@functools.cache
def mon(eh,ex,ey,et):return H**eh*X**ex*Y**ey*T**et
@functools.cache
def rat(c):return F(K(S.Rational(int(c.numerator),int(c.denominator))))
def coeffs(text):
 out={}
 for ex,co in fmpq_mpoly(text,pc).to_dict().items():
  a,b,eh,exx,ey,et=map(int,ex);out[(a,b)]=out.get((a,b),F.zero)+rat(co)*mon(eh,exx,ey,et)
 return out
qq=[coeffs(q)for q in ref['quadrics']];a2=sum((v*(-2*H/T)**b for(a,b),v in qq[1].items()if a+b==2),F.zero);b2=sum((v*(-2*H/T)**b for(a,b),v in qq[1].items()if a+b==1),F.zero);assert not qq[1].get((0,0),F.zero)
W=-T*a2/b2;sv,fv=T,-2*H;den=coeffs(ref['auxiliary_denominator'])[(0,0)]
def eval_at(text):return sum((v*sv**a*fv**b*W**(1-a-b)for(a,b),v in coeffs(text).items()),F.zero)
aux=[eval_at(q)/den for q in ref['auxiliary_numerators']];aux_u,g,j=aux;C=T*fv-aux_u
V=[F.zero]*12;V[4]=sv;V[5]=fv;V[7]=g;V[9]=j;V[11]=W;V[1]=2*H*((Y-2*H)*sv-T*fv+aux_u);V[3]=(Y-2*H)*sv-2*aux_u;V[6]=C;V[8]=H*aux_u
rows=[[coeffs(q).get((0,0),F.zero)for q in row]for row in ref['linear_rows']];V[0]=-sum((a*v for k,(a,v)in enumerate(zip(rows[0],V))if k!=0),F.zero)/rows[0][0];V[2]=-sum((a*v for k,(a,v)in enumerate(zip(rows[1],V))if k!=2),F.zero)*F(3)/2;V[10]=-sum((a*v for k,(a,v)in enumerate(zip(rows[2],V))if k!=10),F.zero)
assert V[0]+2*V[7]==-4 and all(not sum((a*v for a,v in zip(row,V)),F.zero)for row in rows)
assert all(not sum((v*sv**a*fv**b*W**(2-a-b)for(a,b),v in q.items()),F.zero)for q in qq)
CC=[[F.zero]*12 for _ in range(12)]
for(a,b),row in zip(itertools.combinations(range(12),2),ref['global_kernel_numerator']):CC[a][b]=sum((coeffs(q).get((0,0),F.zero)*v for q,v in zip(row,V)),F.zero);CC[b][a]=-CC[a][b]
@functools.cache
def pf(ix):
 if not ix:return F.one
 return sum(((-1)**(j+1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
P=pf(tuple(range(6)));assert P
assert all(not pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2))
print('FRESH_ALL15_PHI_AND_PUNIT_PASS',time.monotonic()-st,flush=True)
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
report={'status':'PASS_EXACT_TWO_PARAMETER_PT4_BOUNDARY_MODEL','variables':['h','t'],'epsilon_square':2,'x':encode(X),'y':encode(Y),'B':encode(BB),'C':encode(C),'V':list(map(encode,V)),'P':encode(P),'seconds':time.monotonic()-st};Path('work/5503_constructed_boundary_two_parameter_model.json').write_text(json.dumps(report,indent=2)+'\n')
for label,v in [('C',C),('w',W),('P',P)]:print(label,'a=',v.a,'b=',v.b,flush=True)
print('BOUNDARY_MODEL_COMPLETE',time.monotonic()-st,flush=True)
