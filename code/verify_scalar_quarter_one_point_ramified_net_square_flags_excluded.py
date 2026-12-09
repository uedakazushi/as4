"""Exact all-coefficient exclusion of the R0 square direction c."""
import json
from pathlib import Path
from itertools import combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic,INDEX,WORDS
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_one_point_ramified_net_square_flags_excluded'
a,b,c,d=Y;u,v,z,w,x,y=s.symbols('u v z w x y')
def ordered_det(B,pars):
 dom=s.QQ_I.poly_ring(*pars);mat=DomainMatrix.from_Matrix(B).convert_to(dom).to_list();fac=dom.one;n=len(mat)
 while n and mat[0][0]and mat[0][0].is_ground:
  p=mat[0][0];fac*=p;inv=dom.exquo(dom.one,p);top=mat[0];mat=[[mat[i][j]-mat[i][0]*inv*top[j]if mat[i][0]and top[j]else mat[i][j]for j in range(1,n)]for i in range(1,n)];n-=1
 if n<=4:
  from itertools import permutations
  val=dom.zero
  for perm in permutations(range(n)):
   term=dom.one
   for i,j in enumerate(perm):term*=mat[i][j]
   val+=(-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n))*term
 else:val=DomainMatrix(mat,(n,n),dom).det()
 return dom.to_sympy(fac*val)


p,q,r,k=s.symbols('p q r k');pars=[p,q,r,k];ij=list(combinations(range(11),2));perm=[INDEX[(word[::-1])[1:]+(word[::-1])[:1]]for word in WORDS];phaseinv=[s.Integer(1)]*5+[s.I]*6;colphase=s.diag(*[phaseinv[j]*phaseinv[l]for j,l in ij]);D=s.diag(*([1]*5+[-s.I]*6))
P=[c*c,b*d,b*c+d*d]
def model(name):
 ell={'b':b,'d':d,'bpd':b+d,'cpd':c+d,'generic':b+c+k*d}[name]
 forms={'b':[c*c+p*a*d,b*d+q*a*c,b*c+d*d+r*a*c],'d':[c*c+p*a*b,b*d+q*a*c,b*c+d*d+r*a*b],'bpd':[c*c+p*a*c+q*a*d,b*d+r*a*c,b*c+d*d],'cpd':[c*c+p*a*b,b*d+q*a*d,b*c+d*d+r*a*b],'generic':[c*c+p*a*c+q*a*d,b*d,b*c+d*d+r*a*d]}[name]
 return [a*a,a*ell]+forms
def Mof(U):
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);return s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,l])-s.kronecker_product(Z[:,l],Z[:,j]),s.I)for j,l in ij])
proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());assert len(proof['families'])==8
expected={'b':(3,1,s.Rational(1,4096)),'d':(3,1,s.Rational(1,32768)),'bpd':(1,1,-s.Rational(1,16384)),'cpd':(3,-8,-s.Rational(1,65536)),'generic':(1,k,k*(k*k+1)**2/16384),'generic_0':(1,1,-s.Rational(1,16384)),'generic_i':(3,4,s.I/65536),'generic_mi':(3,4,-s.I/65536)}
for rec in proof['families']:
 name=rec['name'];n,kdet,mdet=expected[name];tag='generic' if name.startswith('generic_')else name;U=model(tag);M=Mof(U);Mp=M*colphase;bar=Mp.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I}));R=((Mp+bar)/2).applyfunc(s.expand)
 if name.startswith('generic_'):
  kv={'generic_0':0,'generic_i':s.I,'generic_mi':-s.I}[name];U=[f.subs(k,kv)for f in U];M=M.subs(k,kv);R=R.subs(k,kv);Mp=M*colphase
 assert all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U)) and len(rec['U'])==5
 assert(Mp-R+s.I*R[perm,:]).applyfunc(s.expand)==s.zeros(256,55)
 N=s.Matrix(rec['N']);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n)
 assert s.expand(ordered_det(N[:,rec['kernel_pivot']],pars)-kdet)==0
 rows,cols=rec['real_constraint_rows'],rec['real_constraint_cols'];assert len(rows)==len(cols)==55-n and s.expand(ordered_det(R[rows,cols],pars)-mdet)==0
 A=s.zeros(11);coeff=s.symbols('z0:'+str(n))
 for val,(j,l)in zip(N.T*s.Matrix(coeff),ij):A[j,l]=val;A[l,j]=-val
 C0=(D*A*D).applyfunc(s.expand);assert C0==s.Matrix(rec['C'])
 def pf4(ix):
  j,l,m,h=ix;return s.expand(C0[j,l]*C0[m,h]-C0[j,m]*C0[l,h]+C0[j,h]*C0[l,m])
 rad=[(-1)**j*pf4(tuple(l for l in range(5)if l!=j))for j in range(5)];H=[s.expand(sum(rad[j]*C0[j,5+l]for j in range(5)))for l in range(6)];assert H==[0]*6
 print('FULL_KERNEL_AND_H_ZERO',name,flush=True)
# Check all six original lift coefficients and invertible shear normalizers.
coeff=s.symbols('u0:6');db,dc,dd=s.symbols('db dc dd');delta=s.Matrix([db,dc,dd]);assert len(proof['normalizers'])==5
for rec in proof['normalizers']:
 ell=s.sympify(rec['ell']);other=list(map(s.sympify,rec['other']));lead=next(v for v in [b,c,d]if ell.coeff(v)==1);quot={lead:s.expand(lead-ell)}
 full=[a*a,a*ell]+[f+a*(coeff[2*j]*other[0]+coeff[2*j+1]*other[1])for j,f in enumerate(P)]
 diff=[s.expand((f.subs({b:b+db*a,c:c+dc*a,d:d+dd*a},simultaneous=True)-f)/a).subs(a,0).subs(quot,simultaneous=True).expand()for f in P]
 T=s.Matrix([f.coeff(v)for f in diff for v in other]).jacobian(delta);assert T==s.Matrix(rec['T']);rows=rec['pivot'];assert s.expand(T[rows,:].det()-s.sympify(rec['det']))==0 and not s.sympify(rec['det']).free_symbols
 shift=-T[rows,:].inv()*s.Matrix([coeff[j]for j in rows]);new=s.Matrix(coeff)+T*shift;assert all(s.expand(new[j])==0 for j in rows)
 target=[a*a,a*ell]+[s.expand(f+a*(new[2*j]*other[0]+new[2*j+1]*other[1]))for j,f in enumerate(P)];Q=s.Matrix.hstack(*map(tensor_quad,target));im=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs({b:b+shift[0]*a,c:c+shift[1]*a,d:d+shift[2]*a},simultaneous=True)))for f in full]);rr=list(Q.T.rref()[1]);base=(Q[rr,:].inv()*im[rr,:]).applyfunc(s.cancel);assert(Q*base-im).applyfunc(s.expand)==s.zeros(16,5) and s.expand(base.det())==1
 assert all(s.expand(f-g)==0 for f,g in zip(target,[f.subs(dict(zip([p,q,r],[new[j]for j in rec['free']])),simultaneous=True)for f in model(rec['name'])]))
 print('ALL_COEFFICIENT_SHEAR_NORMALIZATION',rec['name'],flush=True)
for dep in ['scalar_quarter_one_point_remaining_net_stabilizers','scalar_quarter_one_point_ramified_net_c_square_flag_excluded']:
 assert json.loads((ROOT/'certificates'/f'{dep}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,one-support plane R0=<c²,bd,bc+d²>,all flags containing a².','new_full_kernel_charts':8,'new_all_H_zero_count':8,'generic_direction_exceptions':['k=0','k=i','k=-i'],'square_flag_orbit_cover':['b+c+kd','b+d','b','c+d','c','d'],'conclusion':'Every square-containing flag and every lift coefficient of R0 is excluded.','limitations':['Square-free R0 flags and all R1 lifts remain; independent audit and global classification incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all R0 square-containing flags excluded')
