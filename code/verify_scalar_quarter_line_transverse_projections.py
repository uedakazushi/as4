"""Transverse line-containing c=2 projections: binary-cubic gcd and four survivors."""
from pathlib import Path
from itertools import combinations
import json,sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_line_transverse_projections'
a,b,c,d=Y
CASES={'segre':[a*c,a*d,b*c,b*d], 'cubic_triple':[a*c,a*d,b*c-a*a,b*d], 'cubic_double':[a*c,a*d,b*c-a*b,b*d], 'cubic_distinct':[a*c,a*d,b*c-a*b+b*b,b*d], 'quadratic_double':[a*c,a*d,b*c-a*a,b*d-a*b], 'quadratic_distinct':[a*c,a*d,b*c-a*b,b*d-b*b]}

def main():
 f1,f2,f3,g1,g2,g3,u,v,beta,X=s.symbols('f1 f2 f3 g1 g2 g3 u v beta X')
 F=X**3+f1*X*X+f2*X+f3;G=g1*X*X+g2*X+g3
 P=-s.rem((X*X+f1*X+f2)*G,F,X);Q=s.rem((X+f1)*G,F,X)
 qs=[a*c+f3*b*b,a*d+g3*b*b,b*c-a*a-f1*a*b-f2*b*b,b*d-g1*a*b-g2*b*b]
 ls=[-v*g1*b+u*d,v*a+v*f1*b+beta*b-u*c,(u*g3-v*g2)*b+v*d,(v*f2-u*f3)*b-beta*a-v*c]
 actual=s.expand(sum(q*l for q,l in zip(qs,ls)));expected=s.cancel(b**3*(u*P+v*Q+beta*G).subs(X,a/b));assert s.expand(actual-expected)==0
 # The three domain multipliers form a polynomial basis independently of F.
 multipliers=[-(X*X+f1*X+f2),X+f1,s.S.One];T=s.Matrix([[s.Poly(h,X).coeff_monomial(X**j) for h in multipliers] for j in range(3)]);assert T.det()!=0 and not T.det().free_symbols
 reports=[]
 for index,(name,qq) in enumerate(CASES.items()):
  ls0=s.symbols('l:16');poly=s.expand(sum(qq[j]*sum(ls0[4*j+k]*Y[k] for k in range(4)) for j in range(4)));E,_=s.linear_eq_to_matrix(s.Poly(poly,*Y).coeffs(),ls0);syzdim=16-E.rank();assert syzdim==([4,3,3,3,2,2][index])
  ZZ=list(map(tensor_quad,qq))+K;pairs=list(combinations(range(4),2))+[(j,4+k) for j in range(4) for k in range(6)]+[(4+i,4+j) for i,j in combinations(range(6),2)];basis=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i]) for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I) for j in range(45)]);ns=M.nullspace();N=s.Matrix.hstack(*ns);expected_dim=[7,5,5,5,2,2][index];assert len(ns)==expected_dim and (M*N).applyfunc(s.expand)==s.zeros(256,expected_dim)
  tt=s.symbols('t:'+str(expected_dim));co=(N*s.Matrix(tt)).applyfunc(s.expand);B=s.zeros(10)
  for t,(i,j) in zip(co,pairs):B[i,j]=t;B[j,i]=-t
  rec={'case':name,'quadrics':list(map(str,qq)),'linear_syzygy_dimension':syzdim,'cyclic_kernel_dimension':expected_dim,'kernel':[list(map(str,n)) for n in ns],'coefficient_matrix':[[str(t) for t in row] for row in B.tolist()]}
  if index>=4:
   pp=[s.factor(pf(B.extract(I,I))) for I in combinations(range(10),8)];gb=s.groebner([p for p in pp if p],*tt,extension=s.I);ss=s.factor(pf(B[:4,:4]));assert list(gb)==([tt[1]**4] if index==4 else [tt[0]**2*tt[1]**2]);assert gb.reduce(s.expand(ss*ss))[1]==0
   rec.update(excluded=True,pf8_groebner=list(map(str,gb)),SS_pfaffian=str(ss),SS_pfaffian_square_in_pf8_ideal=True)
  reports.append(rec)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
 'scope':'Necessary projection list for scalar +/-i c=2 with a common line L and U intersection Sym^2(L-defining-space)=0.',
 'universal_binary_cubic_reduction':{'F':str(F),'G':str(G),'syzygy_coefficient_remainders':[str(P),str(Q),str(G)],'domain_basis_determinant':str(T.det())},
 'all_six_projection_kernels':reports,
 'surviving_projection_candidates':list(CASES)[:4],
 'limitations':['The four remaining coefficient kernels still require full rank-six, regularity and algebra-orbit classification.','Line-containing projections with nonzero intersection with the symmetric square of the defining two-space, c<=1, global audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n');print('PASS: universal binary-cubic multiplication identity, all six syzygy dimensions and full cyclic kernels, two universal Pfaffian exclusions; four transverse-line projection candidates')
if __name__=='__main__':main()
