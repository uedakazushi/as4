"""Complete scalar +/-i three-commutator layer, all coefficient boundaries."""
from pathlib import Path
from itertools import combinations,product
from functools import lru_cache
import json,sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_projections import CASES
from verify_x_full22 import exact_hilbert_from_coefficients
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_three_commutators_complete'
x,y,z,h=s.symbols('x y z h');a,b,c,d=Y

def pf(M):
 if M.rows==0:return s.S.One
 return s.expand(sum((-1)**j*M[0,j]*pf(M.extract([k for k in range(1,M.rows) if k!=j],[k for k in range(1,M.rows) if k!=j])) for j in range(1,M.rows)))

def matrices():
 data=json.loads((ROOT/'certificates/scalar_quarter_three_commutators_projections_certificate.json').read_text())
 for rec in data['full_cyclic_kernels']:
  N=s.Matrix.hstack(*[s.Matrix([s.sympify(v) for v in row]) for row in rec['kernel_coordinates']]);T=N[:3,:];piv=T.rref()[1];right=s.zeros(N.cols,3)
  for i,j in enumerate(piv):right[j,:]=T[:,piv].inv()[i,:]
  NB=N*right;hh=T.nullspace()
  if hh:NB=NB.row_join(N*hh[0])
  coord=(NB*s.Matrix([x,y,z,h][:NB.cols])).applyfunc(s.expand);B=s.zeros(9)
  pairs=list(combinations(range(3),2))+[(j,3+k) for j in range(3) for k in range(6)]+[(3+i,3+j) for i,j in combinations(range(6),2)]
  for t,(i,j) in zip(coord,pairs):B[i,j]=t;B[j,i]=-t
  yield rec['case'],B

def action(name,images,expected):
 qs=CASES[name];Q=s.Matrix.hstack(*map(tensor_quad,qs));L=[]
 for q in qs:
  v=tensor_quad(s.expand(q.subs(dict(zip(Y,images)),simultaneous=True)));L.append(Q.gauss_jordan_solve(v)[0])
 L=s.Matrix.hstack(*L);A=s.Matrix([[0,x,y],[-x,0,z],[-y,-z,0]]);D=L*A*L.T
 actual=s.Matrix([D[0,1],D[0,2],D[1,2]]);assert (actual-s.Matrix(expected)).applyfunc(s.expand)==s.zeros(3,1)
 return {'images':list(map(str,images)),'SS_action':list(map(str,expected)),'determinant':str(s.factor(s.Matrix(images).jacobian(Y).det()))}

def pbw(R):
 inv=[(j,i) for j in range(4) for i in range(j)];C=R*(R[[4*i+j for i,j in inv],:].inv());rules={}
 for col,ij in enumerate(inv):
  rules[ij]={(i,j):-C[4*i+j,col] for i,j in product(range(4),repeat=2) if (i,j)!=ij and C[4*i+j,col]}
  assert all(i<=j and (i,j)<ij for i,j in rules[ij])
 @lru_cache(None)
 def normal(word):
  for k in range(len(word)-1):
   if word[k:k+2] in rules:
    out={}
    for ij,coef in rules[word[k:k+2]].items():
     for v,t in normal(word[:k]+ij+word[k+2:]).items():out[v]=s.expand(out.get(v,0)+coef*t)
    return {v:t for v,t in out.items() if t}
  return {word:s.S.One}
 def first(word,k):
  out={}
  for ij,coef in rules[word[k:k+2]].items():
   for v,t in normal(word[:k]+ij+word[k+2:]).items():out[v]=s.expand(out.get(v,0)+coef*t)
  return {v:t for v,t in out.items() if t}
 overlaps=[]
 for i,j,k in combinations(range(4),3):
  word=(k,j,i);assert first(word,0)==first(word,1);overlaps.append(word)
 return {'rules':{str(ij):{str(w):str(v) for w,v in rr.items()} for ij,rr in rules.items()},'four_overlaps':overlaps}

def main():
 rank_records=[];Bs=dict(matrices())
 expected={
 'twisted_cubic':[x**3,x*x*y,x*x*z,x*y*y,x*y*z,x*z*z,y**3,y*y*z,y*z*z,z**3],
 'conic_line':[x**3,x*x*y,x*x*z,x*y*y,x*y*z,y**3,y*y*z,y*z*z],
 'chain_lines':[x*x*y,x*y*y,x*y*z,y**3,y*y*z,y*z*z],
 'double_structure':[y*y*z,y*z*z,z**3]}
 for name,B in Bs.items():
  pp8=[s.factor(pf(B.extract(J,J))) for J in combinations(range(9),8)]
  if name=='common_factor':
   G=s.groebner([v for v in pp8 if v],x,y,z,h,extension=s.I);assert list(G)==[x*h**3,y*h**3,z*h**3]
   pp6=[pf(B.subs(h,0).extract(J,J)) for J in combinations(range(9),6)];assert not any(pp6)
   rank_records.append({'case':name,'pf8_ideal':list(map(str,G)),'all_pf6_at_h0_zero':True});continue
  assert not any(pp8)
  pp6=[s.factor(pf(B.extract(J,J))) for J in combinations(range(9),6)]
  G=s.groebner([v for v in pp6 if v],x,y,z,extension=s.I);assert list(G)==expected[name]
  rank_records.append({'case':name,'all_pf8_zero':True,'pf6_ideal':list(map(str,G))})
 # Exact transformations, retaining all scalar and shear parameters.
 A,D,H,C,J,t=s.symbols('A D H C J t',nonzero=True)
 actions={}
 actions['TC_unipotent']=action('twisted_cubic',[a,b+t*a,c+2*t*b+t*t*a,d+3*t*c+3*t*t*b+t**3*a],[x+t*y+t*t*z,y+2*t*z,z])
 actions['TC_reverse']=action('twisted_cubic',[d,c,b,a],[-z,-y,-x])
 actions['TC_diagonal']=action('twisted_cubic',[A*a,D*b,D**2/A*c,D**3/A**2*d],[D**5/A*x,D**6/A**2*y,D**7/A**3*z])
 actions['CL']=action('conic_line',[A*a,C*a+D*b,C*C/A*a+2*C*D/A*b+D*D/A*c+J*d,H*d],[A*D*D*H*x+C*D*D*H*y,D**3*H*y,A*J*D*H*y+A*D*H*H*z])
 L,E=s.symbols('L E',nonzero=True)
 actions['CH']=action('chain_lines',[A*a+C*c,H*b,L*c,D*d+E*b],[A*H*H*L*x+A*H*L*E*y,A*H*L*D*y,C*H*L*D*y+H*L*L*D*z])
 actions['CH_reverse']=action('chain_lines',[d,c,b,a],[-z,-y,-x])
 actions['DS_y']=action('double_structure',[a,b+t*a,c,d+t*c],[x,y+t*z,z])
 actions['DS_x']=action('double_structure',[a,b,c,d+t*a],[x-t*z,y,z])
 # Every rank-six coefficient is carried to one of these seven points by the manuscript's formulas.
 points={'twisted_cubic':[(1,0,0),(0,1,0)],'conic_line':[(0,1,0),(1,0,0),(1,0,1)],'chain_lines':[(0,1,0)],'double_structure':[(0,0,1)]}
 excluded={('twisted_cubic',(1,0,0)):(4,37),('conic_line',(1,0,0)):(3,22),('conic_line',(1,0,1)):(3,22),('double_structure',(0,0,1)):(3,23)}
 records=[]
 for name,ps in points.items():
  Z=s.Matrix.hstack(*map(tensor_quad,CASES[name]),*K)
  for p in ps:
   B=Bs[name].subs(dict(zip((x,y,z),p)));F=(Z*B*Z.T).applyfunc(s.expand);w=s.Matrix(list(F))
   assert F.rank()==6 and B[:3,:].rank()==3 and s.Matrix(4,64,list(F)).rank()==4
   assert cyclic(w,s.I).applyfunc(s.expand)==s.zeros(256,1)
   R=s.Matrix.hstack(*F.columnspace());R=R.T.rref()[0].T
   record={'case':name,'SS':p,'relations':[[str(v) for v in row] for row in R.T.tolist()]}
   if (name,p) in excluded:
    degree,dimension=excluded[(name,p)];rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k])) for i,j in product(range(4),repeat=2) if R[4*i+j,k]] for k in range(6)]
    dims,cert=exact_hilbert_from_coefficients(rel,s.QQ_I,degree);assert dims[-1]==dimension;record.update(excluded=True,hilbert=dims,quotient_certificate=cert)
   else:record.update(excluded=False,PBW=pbw(R))
   records.append(record)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete scalar Nakayama +/-i with c=3, using the preceding zero-SS classification.',
  'rank_loci':rank_records,'symbolic_generator_actions':actions,'seven_representatives':records,
  'survivors_nonzero_SS':['twisted_cubic SS=(0,1,0)','conic_line SS=(0,1,0)','chain_lines SS=(0,1,0)'],
  'limitations':['Nonzero-SS scalar +/-i c<=2 and other global Nakayama strata remain.','Independent audit and novelty remain pending.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n');print('PASS: full rank loci, all normalizing actions, four Hilbert exclusions, three PBW survivors; c=3 complete with zero-SS theorem')
if __name__=='__main__':main()
