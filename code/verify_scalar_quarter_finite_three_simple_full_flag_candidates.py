"""Complete primitive candidate coverage,including the nonregular boundary."""
import json
from pathlib import Path
from itertools import product,permutations
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
import verify_scalar_quarter_finite_three_simple_full_flag_reduction as red
from scalar_quarter_nonreduced_211_cas import replay
from scalar_quarter_finite_three_simple_full_flag_family import coordinates,boundary_coordinates,matrix,filtered_elimination
from exact_multivariate_hilbert import hilbert
ROOT=Path(__file__).resolve().parents[1];D=red.D;v=D['symbols'];z=s.Symbol('z');Cn,solutions,polys,pf=filtered_elimination(D);r,x=v[6],v[8];h,u=s.symbols('h u');allvars=list(v)+[h,u];reports=[]
def fmt(p):
 parts=[]
 for mon,co in s.Poly(s.expand(p),*allvars,domain=s.QQ).terms():
  word='*'.join(str(a)+('^'+str(e)if e>1 else'')for a,e in zip(allvars,mon)if e);parts.append(str(co)+('*'+word if word else''))
 return '+'.join(parts).replace('+-','-')or'0'
def cas(name,eq,variables,targets,unit=False):
 checks=''
 for p in targets:
  if unit:checks+='if(reduce(poly(1),G)!=0){ERROR("Unit expected");}'
  else:
   checks+='poly f='+fmt(p)+';int found=0;for(int e=1;e<=4;e++){if(reduce(f^e,G)==0){found=1;}}if(found==0){ERROR("Necessary power missing");}'
 script='ring rr=0,('+','.join(map(str,variables))+'),dp;ideal J='+','.join(fmt(p)for p in eq)+';ideal G=slimgb(J);'+checks+'ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("FULL_FLAG_CANDIDATE_PASS");quit;';rep=replay(script,name,subdir='finite_three_simple_full_flag_candidates',marker='FULL_FLAG_CANDIDATE_PASS',timeout=35);reports.append(rep)
eq=polys+[h*pf.as_numer_denom()[0]-1,u*r*(r+1)-1];variables=[v[j]for j in(3,5,6,7,8,10)]+[h,u];conic=(r*r-1)*x*x+2*r*(r+1)*x+r*r+2*r;targets=[v[7]**2-1,(2*v[10]-v[7])*(2*v[10]+3*v[7]),(v[7]+1)*(2*v[10]-v[7]),(v[7]-1)*(v[3]+x),(v[7]+1)*(v[3]-x),(v[7]+1)*(2*v[5]-x),(v[7]-1)*(2*v[10]+1)*(2*v[5]+x),(v[7]-1)*(2*v[10]-3)*(2*v[5]-3*x),(v[7]+1)*conic];cas('generic_three_branch_cover',eq,variables,targets);cas('branch3_xone_excluded',eq+[v[7]+1,2*v[10]-3,x-1],variables,[s.Integer(1)],True)
# Exact S3 transforms on the full tensor frame,not just set-theoretic labels.
Z=D['frame'];rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();left=s.Matrix(12,16,lambda j,k:ZI[j,rr.index(k)]if k in rr else 0)
def action(A,C):
 T=left*s.kronecker_product(A,A)*Z;assert Z*T==s.kronecker_product(A,A)*Z;return T*C*T.T

def normalized(C):
 vv=[s.factor(C[j,k])for j,k in D['free_pairs']];lo,off=vv[0],vv[2];assert lo!=0 and off!=0
 return [s.factor(a*lo**(D['weights'][j][1]-1)/off**D['weights'][j][1])for j,a in enumerate(vv)]
for perm,su in(((2,1,0),{v[7]:-1,v[10]:-s.Rational(1,2),v[3]:-x,v[5]:3*x/2}),((1,0,2),{v[7]:-1,v[10]:s.Rational(3,2),v[3]:-x,v[5]:-x/2})):
 A=s.zeros(4);A[3,3]=1
 for j,k in enumerate(perm):A[k,j]=1
 cv=normalized(action(A,Cn.subs(su)));print('BRANCH_TRANSFORM',perm,flush=True);assert cv[7]==1 and cv[10]==s.Rational(1,2) and s.factor(cv[3]-cv[8])==0 and s.factor(2*cv[5]-cv[8])==0
# On branch1 the conic is necessary;the explicit inverse proves all affine solutions occur.
zz=-(x*(r+1)+r)/(r*(x+1));num=s.cancel((zz*zz-2)*r-2).as_numer_denom()[0];assert s.rem(s.Poly(num,x),s.Poly(conic,x)).is_zero
vals=coordinates(z);CC=matrix(D,vals);X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];AI=DM.from_Matrix(CC.extract(X,X)).convert_to(s.QQ.frac_field(z)).inv().to_Matrix();assert(CC.extract(Y,Y)-CC.extract(Y,X)*AI*CC.extract(X,Y)).applyfunc(s.cancel)==s.zeros(6);print('EXPLICIT_CURVE_RANK_PASS',flush=True);P=s.factor(D['pfaffian'].as_expr().subs(dict(zip(v,vals))));assert s.cancel(P-16*(z+1)*(z*z-2)**3/(z**4*(z+2)**3))==0
print('EXPLICIT_CURVE_PFAFFIAN_PASS',flush=True)
# Entire low-product-zero boundary:primitive equations plus the already proved Q_j.
su={v[0]:1,v[1]:1,v[2]:1,v[6]:0}
def boundary_sub(p):
 for j,a in((0,1),(1,1),(2,1),(6,0)):p=p.compose(D['variables'][j],D['ring'](a))
 return p
bp={}
for p in D['generators']+red.Q:
 p=boundary_sub(p)
 if p:p=p.monic();bp[tuple(p.terms())]=p
beq=[p.as_expr()for p in bp.values()]+[h*boundary_sub(D['pfaffian']).as_expr()-1];bt=[v[3],v[5],v[8],v[4]+2,v[7]**2-1,v[10]-1+v[7]/2,v[11]-2*v[7],v[9]-1+2*v[7],v[12]-1-2*v[7],v[13]-1+v[7],v[14]+4*v[7]];cas('zero_low_product_two_points',beq,[v[j]for j in range(15)if v[j]not in su]+[h],bt)
B=matrix(D,boundary_coordinates());Bm=matrix(D,boundary_coordinates(-1));A=s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,1,0],[0,0,0,-1]]);assert action(A,B)==Bm;R=(Z*B[:,:6]).applyfunc(s.expand);K=s.QQ_I;relations=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(relations,K,5);assert dims==[1,4,10,20,35,59]
# Full isomorphism and stabilizer check:only identity or b/c exchange can preserve branch1.
actions=[]
for perm in permutations(range(3)):
 A=s.zeros(4);A[3,3]=1
 for j,k in enumerate(perm):A[k,j]=1
 cv=normalized(action(A,CC));actions.append({'permutation':perm,'v7':str(cv[7]),'v10':str(cv[10])})
 if perm==(0,1,2):assert all(s.cancel(a-b)==0 for a,b in zip(cv,vals))
 elif perm==(0,2,1):assert all(s.cancel(a-b.subs(z,2/z))==0 for a,b in zip(cv,vals))
 else:assert cv[7]==-1
assert s.factor(z+2/z-((2/z)+2/(2/z)))==0
certificate={'status':'PASS','scope':'All AS full-flag candidates are the explicit curve z!=0,-1,-2,+/-sqrt2;boundarytwo points excluded byA5=59. Curve iso iffzprime=z or2/z,AutcommonGm,conditionalonlyonregularity.','primitive_CAS':reports,'pfaffian':str(P),'boundary_dimensions':dims,'boundary_stages':stages,'S3_actions':actions,'limitations':['Curve regularity is proved separately;independentaudit,novelty,andglobalclassificationremainopen.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_full_flag_candidates_certificate.json').write_text(json.dumps(certificate,indent=2,default=str)+'\n');print('PASS:all fullflagcandidatecoverage,conic,twoboundaryexclusions,completeconditionalisoAut',flush=True)
