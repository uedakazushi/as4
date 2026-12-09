"""Exact character coordinates of constructed family, then GF target-membership discovery."""
import sys,json,gzip,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as sy
from sympy.polys.matrices import DomainMatrix as DM
from flint import fmpq,nmod_mat
from scalar_quarter_fixed_projection_kernel import PAIRS,Y
from scalar_quarter_native_pfaffians import native_pfaffians
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
start=time.monotonic();record=json.loads(gzip.decompress(Path('work/2549_form_III_J_character_kernel.json.gz').read_bytes()));z=sy.Symbol('z',real=True);N=sy.Matrix([[sy.sympify(c,locals={'z':z})for c in row]for row in record['polynomial_kernel']]);E=sy.Matrix([[sy.sympify(c,locals={'z':z})for c in row]for row in record['eigenframe']]);weights=record['kernel_characters'];frameweights=record['frame_characters'];x,y,u,w=sy.symbols('x y u w',real=True);data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(c for c in data['charts']if c['chart']=='v_one');params=[x,y,u,w];Nu=sy.Matrix([[sy.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:z*z,u:0,w:0})for c in row]for row in rec['polynomial_kernel']]);q=z*z;v=sy.Matrix([(3*q*q+1)/(2*q*q),(-q*q-2*q+1)/(2*q),-1,1/q,(-3*q*q+2*q-1)/(4*q),2-q,(q*q+1)**2/(4*q),(-q*q+2*q+1)/2,(-3*q*q+2*q-1)/(2*q),(q*q+1)/2,1,0]);Cu=sy.zeros(12)
for co,(i,j)in zip(Nu*v,PAIRS):Cu[i,j]=sy.cancel(co);Cu[j,i]=-Cu[i,j]
a,b,c,d=Y;U0=[a*b,a*d,b*d-a*a,c*d,d*d-a*c];Fu=sy.Matrix.hstack(*[tensor_quad(q)for q in U0+[b*c+a*a+z*z*a*c]],*[sy.I*k for k in WEDGES]);gi=sy.diag(1,z,z**-2,z**-1);back=sy.kronecker_product(gi,gi)*Fu;Kg=sy.QQ_I.frac_field(z);EE=DM.from_Matrix(E).convert_to(Kg);BB=DM.from_Matrix(back).convert_to(Kg);_,free=EE.transpose().rref();H=EE.extract(free,range(12)).inv()*BB.extract(free,range(12));assert(EE*H-BB).is_zero_matrix;field=sy.QQ.frac_field(z);H=DM.from_Matrix(H.to_Matrix()).convert_to(field);CC=H*DM.from_Matrix(Cu).convert_to(field)*H.transpose();raw=CC.to_list();cv=DM([[raw[i][j]]for i,j in PAIRS],(66,1),field);NN=DM.from_Matrix(N).convert_to(field);_,free=NN.transpose().rref();point=NN.extract(free,range(12)).inv()*cv.extract(free,[0]);assert(NN*point-cv).is_zero_matrix;p=[row[0]for row in point.to_list()];anchors=[next(j for j in range(12)if weights[j]==char and p[j])for char in [0,1]];symbols=sy.symbols('v:12');target_expr=[];labels=[]
for j in range(12):
 k=anchors[weights[j]]
 if j==k:continue
 expr=sy.cancel(p[k].as_expr()*symbols[j]-p[j].as_expr()*symbols[k]);target_expr.append(expr**2);labels.append('L'+str(j)+'_square')
ipa,ima=anchors;target_expr.append(p[ima].as_expr()**2*symbols[ipa]**2-p[ipa].as_expr()**2*symbols[ima]**2);labels.append('two_point_quad')

# Pull the original v11*(v11+lambda*v10) through the full original kernel map.
Hi=H.inv();entries=NN.to_list();mapping=[]
for j in range(12):
 Cj=[[field.zero]*12 for _ in range(12)]
 for row,(a0,b0)in enumerate(PAIRS):Cj[a0][b0]=entries[row][j];Cj[b0][a0]=-entries[row][j]
 oldC=Hi*DM(Cj,(12,12),field)*Hi.transpose();oldC=oldC.to_list();upper=[oldC[a0][b0]for a0,b0 in PAIRS];vv0=[upper[k]for k in rec['compact_free_rows']];assert(DM.from_Matrix(Nu).convert_to(field)*DM([[c]for c in vv0],(12,1),field)-DM([[c]for c in upper],(66,1),field)).is_zero_matrix;mapping.append(vv0)
M=DM([list(row)for row in zip(*mapping)],(12,12),field).to_list();ell10=sum((co.as_expr()*symbols[j]for j,co in enumerate(M[10])),sy.Integer(0));ell11=sum((co.as_expr()*symbols[j]for j,co in enumerate(M[11])),sy.Integer(0));root=sy.Poly(sy.expand(ell11*(ell11+z*z*ell10)),*symbols,domain=field)
for parity in [0,1]:
 expr=sy.expand(sum((co*sy.prod(v**e for v,e in zip(symbols,mon))for mon,co in root.terms()if sum(weights[j]*int(mon[j])for j in range(12))%2==parity),sy.Integer(0)))
 if expr:target_expr.append(expr);labels.append('original_root_character'+str(parity))
native=native_pfaffians(N,(z,),());ctx=native['context']
def primitive(expr):
 poly=sy.Poly(sy.expand(expr),*symbols,domain=field);den=sy.Poly(1,z,domain=sy.QQ)
 for co in poly.coeffs():den=sy.lcm(den,sy.Poly(field.from_sympy(co).denom.as_expr(),z,domain=sy.QQ))
 expr=sy.cancel(expr*den.as_expr());pp=sy.Poly(expr,*symbols,z,domain=sy.QQ)
 return ctx.from_dict({m:fmpq(int(co.p),int(co.q))for m,co in pp.terms()})
quads=[primitive(expr)for expr in target_expr];P=native['SS'];targets=[P*qq for qq in quads]
target_parities=[]
for qq in quads:
 chars={sum(weights[j]*int(mon[j])for j in range(12))%2 for mon in qq.to_dict()};assert len(chars)==1;target_parities.append(next(iter(chars)))
prime=1000000007;at=2

def evaluate(pp):
 out={}
 for m,co in pp.to_dict().items():
  mm=tuple(map(int,m[:12]));cc=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(at,int(m[-1]),prime)%prime;out[mm]=(out.get(mm,0)+cc)%prime
 return{m:c for m,c in out.items()if c}

tt=list(map(evaluate,targets));assert evaluate(P)and all(evaluate(qq)for qq in quads);membership=[False]*len(targets);ranks={};shapes={};pfgf=[(sum(frameweights[j]for j in ix)%2,evaluate(pp))for ix,pp in native['sources']]
for parity in [0,1]:
 ids=[j for j,v in enumerate(target_parities)if v==parity]
 if not ids:continue
 ss=[]
 for char,pp in pfgf:
  for j in range(12):
   if(char+weights[j])%2!=parity:continue
   row0={}
   for mon,co in pp.items():mm=list(mon);mm[j]+=1;row0[tuple(mm)]=co
   ss.append(row0)
 ts=[tt[j]for j in ids];mons=sorted({m for pp in ss+ts for m in pp});lookup={m:j for j,m in enumerate(mons)}
 def row(pp):
  out=[0]*len(mons)
  for mon,co in pp.items():out[lookup[mon]]=co
  return out
 print('GF_III_CHARACTER_TARGET_MATRIX_READY',parity,len(ss),len(mons),'TARGETS',len(ts),'SECONDS',time.monotonic()-start,flush=True);RR,rank=nmod_mat([row(pp)for pp in ss],prime).rref();piv=[next(j for j in range(RR.ncols())if RR[i,j])for i in range(rank)];TT=[row(pp)for pp in ts];coeff=nmod_mat([[rr[j]for j in piv]+[0]*(RR.nrows()-rank)for rr in TT],prime);rem=nmod_mat(TT,prime)-coeff*RR
 for i,targetid in enumerate(ids):membership[targetid]=not any(int(rem[i,j])for j in range(rem.ncols()))
 ranks[str(parity)]=rank;shapes[str(parity)]=[len(ss),len(mons)]
report={'scope':'Exact character-coordinate family/target expressions, but necessitymembershiptestGFONLY; no universalQQmembership/coverageproof','family_character_point':[str(sy.factor(co.as_expr()))for co in p],'anchors':anchors,'target_labels':labels,'target_quadrics':[str(qq)for qq in quads],'source_shapes':shapes,'target_parities':target_parities,'GF_parameter':at,'GF_prime':prime,'GF_source_ranks':ranks,'GF_target_membership':membership,'seconds':time.monotonic()-start};Path('work/2552_form_III_root_character_membership.json').write_text(json.dumps(report,indent=2)+'\n');print('GF_III_EVEN_CHARACTER_TARGET_MEMBERSHIP',list(zip(labels,membership)),'SECONDS',time.monotonic()-start,flush=True)
