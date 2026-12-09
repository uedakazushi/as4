from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('nn=native_pfaffians')[0];exec(compile(prefix,'original_half_top','exec'))
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import Matrix,certify
from verify_clifford_ore_repeated import modular_pivots
from flint import nmod_mat
rho=s.Symbol('rho',real=True);fam=json.loads(Path('work/3381_formIII_half_new_family.json').read_text());vtop=s.Matrix([s.sympify(c,locals={'rho':rho})for c in fam['v']]);C=s.zeros(12)
for co,(i,j)in zip(N.subs(ell,s.Rational(1,2))*vtop,PAIRS):C[i,j]=co;C[j,i]=-co
a,b,c,dd=Y;frame=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+s.Rational(1,2)*a*c]],*[s.I*q for q in WEDGES]);X=s.Matrix([[s.sympify(c,locals={'rho':rho})for c in row]for row in fam['normalized_SS_to_wedge_graph']]);relations=frame*s.eye(6).col_join(X);Wmat=frame*C*frame.T;W=[co for co in Wmat];base=GaussianMultivariateFunctionField(rho);F=None
uu=s.Symbol('uu');ww=1+s.I;AA=(8*rho-4)*ww-16*rho+4;BB=(4*rho-1)*ww-4*rho;vv=-AA*(uu+1)/BB;f3=(16*rho-8)*uu**2+2*rho*vv**2+(-8*rho**2+8*rho-1)*ww**2+(32*rho-8)*uu+8*rho*vv+16*rho**2+16*rho-2;K=s.QQ_I.frac_field(rho);poly=s.Poly(s.cancel(f3),uu,domain=K).monic();assert poly.degree()==2;bcoef=K.to_sympy(poly.rep.to_list()[1]);ccoef=K.to_sympy(poly.rep.to_list()[2]);delta=s.factor(s.cancel(bcoef*bcoef-4*ccoef),extension=s.I);print('HALF_CYCLE_QUADRATIC','b',s.factor(bcoef),'c',s.factor(ccoef),'delta',delta,time.monotonic()-start,flush=True)
F=NativeQuadraticFunctionField(base,base.from_sympy(delta));fb=lambda e:F(base.from_sympy(s.cancel(e)));theta=F.generator;up=(-fb(bcoef)+theta)/2;vp=-fb(AA/BB)*(up+1);first=[F.one,up,vp,fb(ww)];RR=[[fb(co)for co in row]for row in relations.tolist()];wd=[fb(co)for co in W];prime=17;im=4;at=0

def sample_base(c):
 def ev(p):return sum(int(v.numerator)*pow(int(v.denominator),-1,prime)*pow(at,int(m[0]),prime)for m,v in p.to_dict().items())%prime
 den=ev(c.den);assert den;return(ev(c.real)+im*ev(c.imag))*pow(den,-1,prime)%prime
roots=[z for z in range(prime)if z*z%prime==sample_base(F.square)];assert roots;root=roots[0]
def sample(c):return(sample_base(c.a)+root*sample_base(c.b))%prime

def solve(M,cols):
 # M rows6 x4, normalize first coordinate to one, solve last3 from3 independent equations.
 mat=[[row[j]for j in cols]for row in M];inds=modular_pivots(s.Matrix([[sample(co)for co in row]for row in mat]).T);assert len(inds)==3;A=[[mat[i][j]for j in range(3)]+[-M[i][0]]for i in inds]
 for k in range(3):
  p=next(i for i in range(k,3)if A[i][k]);A[k],A[p]=A[p],A[k];iv=F.one/A[k][k];A[k]=[v*iv for v in A[k]]
  for i in range(3):
   if i!=k:
    co=A[i][k];A[i]=[a-co*b for a,b in zip(A[i],A[k])]
 q=[F.one]+[A[i][3]for i in range(3)];assert all(not sum((row[j]*q[j]for j in range(4)),F.zero)for row in M);return q
cycle=[first]
for j in range(4):
 p=cycle[-1];M=[[sum((p[i]*RR[4*i+k][col]for i in range(4)),F.zero)for k in range(4)]for col in range(6)];q=solve(M,[1,2,3]);print('EXACT_HALF_FOURCYCLE_EDGE',j,[sample(c)for c in p],time.monotonic()-start,flush=True)
 if j<3:cycle.append(q)
 else:assert all(not(a-b)for a,b in zip(q,first))
gf=json.loads(Path('work/3389_half_apolar_GF_filtration.json').read_text());point_vectors=[tuple(p['p'])for p in gf['points']];generic=cycle+[[F.zero,F.one,F.zero,F.zero],[F.zero,F.zero,F.one,F.zero]];by_sample={tuple(map(sample,p)):p for p in generic};assert set(by_sample)==set(point_vectors);points=[by_sample[p]for p in point_vectors];tabledata=json.loads(Path('work/3391_half_point_span_filtration_GF.json').read_text());table={int(k):tuple(v)for k,v in tabledata['table'].items()};spaces={int(k):[points[j]for j in ids]for k,ids in tabledata['spaces'].items()};assert all(not(wd[RIGHT[j]]+fb(s.I)*wd[j])for j in range(256));prime=101;im=10;at=2;roots=[z for z in range(prime)if z*z%prime==sample_base(F.square)];assert roots;root=roots[0];print('GENERIC_CERT_SAMPLE',prime,im,at,root,flush=True)
print('HALF_GENERIC_FILTRATION_START',len(table),time.monotonic()-start,flush=True)
Hpoly=s.Poly((4*rho-1)*(4*rho+1)*(8*rho**2-4*rho+1)*(128*rho**4-256*rho**3+248*rho**2-108*rho+17),rho,domain=s.QQ_I)
def polynomial_unit(expr):
 p=s.Poly(expr,rho,domain=s.QQ_I);assert not p.is_zero
 while p.degree()>0:
  gg=p.gcd(Hpoly);assert gg.degree()>0,('unexpected_closed_pole',p.as_expr());p=p.exquo(gg)
 return True
def uniform_unit(nn):
 assert nn;polynomial_unit(s.sympify(str(nn.real),locals={'rho':rho})+s.I*s.sympify(str(nn.imag),locals={'rho':rho}));polynomial_unit(s.sympify(str(nn.den),locals={'rho':rho}))
uniform_unit(F.square)
for pp in points:
 for cc in pp:
  polynomial_unit(s.sympify(str(cc.a.den),locals={'rho':rho}));polynomial_unit(s.sympify(str(cc.b.den),locals={'rho':rho}))
fil=certify(wd,F,sample,prime,spaces,points,table,int(tabledata['full_space_id']),unit_callback=uniform_unit);norms=fil.pop('pivot_norms');assert all(norms)
def base_record(c):return{'real':str(c.real),'imag':str(c.imag),'den':str(c.den)}
def field_record(c):return[base_record(c.a),base_record(c.b)]
rec={'status':'PASS_ALL_CLOSED_HALF_FAMILY_H_OPEN_KOSZUL_FILTRATION','rho':'rho','P':'4rho-1','point_quadratic_b':str(bcoef),'point_quadratic_c':str(ccoef),'point_square':str(delta),'embedding':[prime,im,at,root],'points':[[field_record(c)for c in p]for p in points],'spaces':tabledata['spaces'],'filtration':fil,'pivot_norms':[base_record(c)for c in norms],'nonzero_pivot_norm_count':len(norms),'uniform_open':str(Hpoly.as_expr()),'scope':'Exact finite apolar filtration with every initial denominator and all202 pivot norms units on explicitHopen. Allclosedfibers onH!=0 covered. WrittenAS theorem integration and boundary fibers still pending.','seconds':time.monotonic()-start};Path('work/3396_half_uniform_open_Koszul_filtration.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print('PASS_GENERIC_HALF_KOSZUL_FILTRATION',len(norms),time.monotonic()-start,flush=True)
