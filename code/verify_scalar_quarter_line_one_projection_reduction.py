"""Exhaustive c=2 scalar +/-i line intersection dimension1 reduction to five projections."""
from pathlib import Path
from itertools import combinations,product
import json,sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_line_one_projection_reduction'
a,b,c,d=Y;e0,e1,e2=s.symbols('e0 e1 e2')
CHARTS={'square_full':[a*a,a*c+e0*b*b,b*d,a*d+b*c+e1*b*b],'square_align':[a*a,a*c+e0*b*b,a*d+e1*b*b,b*c+e2*b*b],'square_other':[a*a,a*c+e0*b*b,b*c+e1*b*b,b*d],'product_full':[a*b,a*c+e0*b*b,b*d+e1*a*a,a*d+b*c],'product_align':[a*b,a*c+e0*b*b,a*d+e1*b*b,b*c+e2*a*a],'product_other':[a*b,a*c+e0*b*b,b*c+e1*a*a,(a-b)*d]}
SURVIVORS={('square_align',(0,1,0)):'S1',('square_other',(0,0)):'S2',('product_align',(0,0,0)):'P1',('product_align',(0,1,0)):'P2',('product_other',(0,0)):'P3'}

def kernel(qs):
 ZZ=list(map(tensor_quad,qs))+K;pairs=list(combinations(range(10),2));basis=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i])for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I)for j in range(45)]);ns=M.nullspace();dim=len(ns);tt=s.symbols('t:'+str(dim));B=s.zeros(10)
 if ns:
  N=s.Matrix.hstack(*ns);assert (M*N).applyfunc(s.cancel)==s.zeros(256,dim);co=N*s.Matrix(tt)
  for v,(i,j)in zip(co,pairs):B[i,j]=v;B[j,i]=-v
 return M,ns,tt,B

def main():
 A,B,C,D=s.symbols('A B C D',nonzero=True);u,v,w,x=s.symbols('u v w x');chart_reports=[];records=[]
 for name,qs in CHARTS.items():
  es=[e0,e1,e2]if 'align'in name else[e0,e1];p0=[q.subs({e0:0,e1:0,e2:0})for q in qs[1:]];sq=[q for q in [a*a,a*b,b*b]if q!=qs[0]]
  lifts=s.Matrix([s.Poly(s.expand(p.subs({c:c+u*a+v*b,d:d+w*a+x*b},simultaneous=True)-p),*Y).coeff_monomial(q)for p in p0 for q in sq]);H=lifts.jacobian([u,v,w,x]);cols=H.rref()[1];rows=H[:,cols].T.rref()[1];assert len(cols)==6-len(es)
  # The displayed normalized graph has zero coefficients at all pivot rows.
  graph=s.Matrix([s.Poly(s.expand(q-p),*Y).coeff_monomial(f)for q,p in zip(qs[1:],p0)for f in sq]);assert graph[list(rows),:]==s.zeros(len(rows),1);assert s.Matrix(list(graph)).jacobian(es).rank()==len(es)
  if name.endswith('full'):
   diag=[A,B,C,B*C/A];scales=[A*A if name.startswith('square')else A*B,A*C,B*B*C/A,B*C]
   ee=[B*B/(A*C)*e0,(B/C if name.startswith('square')else A**3/(B*B*C))*e1];W=s.Matrix([[-1,2,-1],[0,1,-1]if name.startswith('square')else[3,-2,-1]])
  elif name=='square_other':
   diag=[A,B,C,D];scales=[A*A,A*C,B*C,B*D];ee=[B*B/(A*C)*e0,B/C*e1];W=s.Matrix([[-1,2,-1,0],[0,1,-1,0]])
  elif name.endswith('align'):
   diag=[A,B,C,D];scales=[A*A if name.startswith('square')else A*B,A*C,A*D,B*C];ee=[B*B/(A*C)*e0,B*B/(A*D)*e1,(B/C if name.startswith('square')else A*A/(B*C))*e2];W=s.Matrix([[-1,2,-1,0],[-1,2,0,-1],[0,1,-1,0]if name.startswith('square')else[2,-1,-1,0]])
  else:
   diag=[A,A,C,D];scales=[A*A,A*C,A*C,A*D];ee=[A/C*e0,A/C*e1];W=s.Matrix([[1,-1,0],[1,-1,0]])
  images=dict(zip(Y,[coef*y for coef,y in zip(diag,Y)]));par=dict(zip(es,ee))
  assert all(s.cancel(q.subs(images,simultaneous=True)-scale*q.subs(par,simultaneous=True))==0 for q,scale in zip(qs,scales))
  assert W.rank()==(1 if name=='product_other'else len(es));chart_reports.append({'case':name,'quadrics':list(map(str,qs)),'shear_matrix':[[str(v)for v in row]for row in H.tolist()],'shear_pivot_rows':rows,'shear_pivot_columns':cols,'diagonal_weights':[[int(v)for v in row]for row in W.tolist()],'parameter_action':list(map(str,ee))})
  for point in product([0,1],repeat=len(es)):
   qq=[q.subs(dict(zip(es,point)))for q in qs];M,ns,tt,BB=kernel(qq);rec={'case':name,'support':point,'quadrics':list(map(str,qq)),'kernel_dimension':len(ns),'kernel':[list(map(str,n))for n in ns],'B':[[str(t)for t in row]for row in BB.tolist()]}
   key=(name,point)
   if key in SURVIVORS:rec['outcome']='remaining_'+SURVIVORS[key]
   elif key==('square_align',(0,0,0)):
    permuted=[s.expand(q.subs({b:c,c:b},simultaneous=True))for q in qq];assert set(permuted)=={a*a,a*b,b*c,a*d};rec['outcome']='excluded_by_previous_tangent_cross0'
   else:
    mm=[s.factor(BB.extract(range(4),I).det())for I in combinations(range(10),4)]
    if not any(mm):rec['outcome']='all_symmetric4minors_zero'
    else:
     pp8=[pf(BB.extract(I,I))for I in combinations(range(10),8)];gb=s.groebner([p for p in pp8 if p],*tt,extension=s.I)
     if key==('square_other',(0,1)):
      pp6=[pf(BB.extract(I,I))for I in combinations(range(1,10),6)];assert all(gb.reduce(s.expand(p*p))[1]==0 for p in pp6);rec['outcome']='square_relation'
     else:
      assert key in [('product_align',(0,1,1)),('product_other',(0,1)),('product_other',(1,0))]
      assert all(gb.reduce(s.expand(m*m))[1]==0 for m in mm);rec['outcome']='rank6_forces_symmetric_rank_at_most3'
     rec['pf8_groebner']=list(map(str,gb))
   records.append(rec)
 # The final chart's nonzero locus is covered uniformly; no ratio specialization is omitted.
 M,ns,tt,BB=kernel(CHARTS['product_other']);assert len(ns)==1;N=ns[0];assert any(v==1 for v in N)and all(s.denom(s.cancel(v))==1 for v in N)
 piv=M.rref()[1];rows=M[:,piv].T.rref()[1];minor=s.factor(M.extract(rows,piv).det());assert s.expand(minor-32*s.I*e0**2*e1**4)==0
 assert (BB[1,:]+BB[2,:]).applyfunc(s.expand)==s.zeros(1,10)
 assert len(records)==32 and sum(r['outcome'].startswith('remaining_')for r in records)==5
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Every scalar +/-i c2 projection with common-line intersection dimension1 reduces to exactly five remaining projection candidates; no coefficient classification claimed.',
 'six_graph_charts':chart_reports,'all32_normalized_support_kernels':records,'last_chart_nonzero_locus':{'rank44_minor':str(minor),'pivot_rows':rows,'pivot_columns':piv,'polynomial_kernel':list(map(str,N)),'symmetric_rows1plus2_zero':True},
 'remaining_projection_candidates':{tag:list(map(str,[q.subs(dict(zip([e0,e1,e2]if 'align'in name else[e0,e1],point)))for q in CHARTS[name]]))for(name,point),tag in SURVIVORS.items()},
 'limitations':['All five surviving coefficient kernels still need full rank6 regularity and algebra-orbit classification.','c<=1, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: six exhaustive graph charts, shear quotients and diagonal actions, all32 support kernels/obstructions, uniform final ratio locus; five remaining projections')
if __name__=='__main__':main()
