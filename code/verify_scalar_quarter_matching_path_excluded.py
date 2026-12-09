"""Exclude matching/path marked four-point projections, all coefficients and boundaries."""
from pathlib import Path
from itertools import combinations
import json,sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_matching_path_excluded'
t=s.symbols('t:7');t0,t1,t2,t3,t4,t5,t6=t

def main():
 source=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());assert source['status']=='PASS'
 records={r['case']:r for r in source['all10_support_charts']}
 BM=s.Matrix(records['matching']['B']);assert BM[4,:]==s.zeros(1,11)
 B=s.Matrix(records['path']['B']);pp=[s.factor(pf(B.extract(ix,ix)))for ix in combinations(range(11),8)];G=s.groebner([p for p in pp if p],*t,extension=s.I);assert len(G)==70
 # These identities justify the first exhaustive nonzero/zero split, over an algebraically closed field.
 for p in[t2*t2*t6*t6,t5*t5*t6*t6,(t2*(t3+t5))**2,t5*(t3+t5)*(t3*t3+2*t3*t5+2*t5*t5)]:assert G.reduce(s.expand(p))[1]==0
 raw={
 'A':{t6:1,t2:0,t5:0},'B':{t6:0,t2:1,t3:-t5},
 'C1':{t6:0,t2:0,t5:0},'C2':{t6:0,t2:0,t5:1,t3:-1},
 'C3p':{t6:0,t2:0,t5:1,t3:-1+s.I},'C3m':{t6:0,t2:0,t5:1,t3:-1-s.I}}
 expected={'A':[(t0-t1*t3)*(t0+t1*t3),t1*(t0+t1*t3),t3*(t0+t1*t3)],'B':[t1*(t1*t5+t4),t4*(t1*t5+t4),t5*(t1*t5+t4)],'C1':[t0*t1*t3*(t1+t3),t1**3*t3,t1**2*t3**2,t1*t3*t4*(t1+t3),t1*t3**3],'C2':[t1],'C3p':[t1+1+s.I],'C3m':[t1+1-s.I]}
 branches=[]
 for name,sub in raw.items():
  vv=[x for x in t if x not in sub];GG=s.groebner([s.expand(p.subs(sub))for p in G],*vv,extension=s.I);assert list(GG)==list(map(s.expand,expected[name]))
  if name=='A':assert GG.reduce(s.expand((t0+t1*t3)**2))[1]==0
  if name=='B':assert GG.reduce(s.expand((t1*t5+t4)**2))[1]==0
  if name=='C1':assert GG.reduce((t1*t3)**2)[1]==0
  branches.append({'case':name,'substitution':{str(k):str(v)for k,v in sub.items()},'groebner_basis':list(map(str,GG))})
 reduced={
 'A':{**raw['A'],t0:-t1*t3},'B':{**raw['B'],t4:-t1*t5},
 'C1a':{**raw['C1'],t1:0},'C1b':{**raw['C1'],t3:0},
 'C2':{**raw['C2'],t1:0},'C3p':{**raw['C3p'],t1:-1-s.I},'C3m':{**raw['C3m'],t1:-1+s.I}}
 a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c-a*b,b*d,c*d-a*b]),*K);out=[]
 for name,sub in reduced.items():
  BB=B.subs(sub,simultaneous=True).applyfunc(s.expand);assert all(s.expand(p.subs(sub,simultaneous=True))==0 for p in pp)
  vv=sorted(BB.free_symbols,key=str);field=s.QQ_I.frac_field(*vv);D=DomainMatrix.from_Matrix(BB[:5,:]).convert_to(field);rank=len(D.rref()[1]);rec={'case':name,'substitution':{str(k):str(v)for k,v in sub.items()},'polynomial_B':[[str(v)for v in row]for row in BB.tolist()],'generic_symmetric_row_rank':rank}
  if not name.startswith('C3'):
   assert rank==3
   rec['exclusion']='All fourth minors vanish as polynomial identities, so every specialization has symmetric projection dimension <=3.'
  else:
   assert rank==5
   ix=(0,1,2,3,4,7);unit=s.expand(pf(BB.extract(ix,ix)));assert unit and not unit.free_symbols
   R=Z*BB[:,ix];M=s.Matrix.hstack(s.kronecker_product(s.eye(4),R),s.kronecker_product(R,s.eye(4)))
   DM=DomainMatrix.from_Matrix(M).convert_to(field);assert len(DM.rref()[1])==42
   N=DM.nullspace().to_Matrix().T;assert N.shape==(48,6)
   for col in range(N.cols):
    denominator=s.lcm([s.denom(s.cancel(v))for v in N[:,col]])
    N[:,col]=N[:,col].applyfunc(lambda v:s.cancel(v*denominator))
   assert all(not s.denom(v).free_symbols for v in N)
   assert (M*N).applyfunc(s.expand)==s.zeros(64,6)
   assert len(DomainMatrix.from_Matrix(N).convert_to(field).rref()[1])==6
   rec.update(unit_principal_pfaffian={'indices':ix,'value':str(unit)},polynomial_relations=[[str(v)for v in row]for row in R.tolist()],cubic_matrix_rank_over_function_field=42,polynomial_generic_independent_cubic_syzygies=[[str(v)for v in row]for row in N.tolist()],all_specializations_cubic_dimension_at_least=22,exclusion='Global unit Pfaffian makes these six polynomial relations a basis at every parameter. Generic rank42 bounds all special ranks by42, hence dim A3>=22>20.')
  out.append(rec)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All scalar +/-i c1 targets whose marked four-independent-point projection has matching or path support are excluded.','source_full_kernel_certificate':'scalar_quarter_four_point_projection_kernels_certificate.json','matching_zero_symmetric_row':4,'path_pfaffian_groebner_basis':list(map(str,G)),'exhaustive_boundary_branches':branches,'seven_reduced_charts':out,'limitations':['Only these two marked projection supports are excluded; the other eight supports and bases without four independent reduced points remain.','Polynomial generic-rank bounds are used only as universal upper bounds; no low-degree Hilbert match is used to assert regularity.','Independent audit, novelty search and global classification remain incomplete.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: matching row defect; all165 path Pf8 equations and70-generator GB; exhaustive seven charts; five symmetric-rank defects and two universal dim A3>=22 obstructions.')
if __name__=='__main__':main()
