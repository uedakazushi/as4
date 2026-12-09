"""Complete regularity of the finite two-square chart, including t=+/-1."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_rankthree_two_drop_shared_regular import CombinationLinear
from verify_cy_one_commutator_two_squares_cross_open import R,F,surface,finite_chart,aa,v as vp
class BezoutLinear(CombinationLinear):
 def combine_rows(self,active):
  result=super().combine_rows(active)
  if result:return result
  K=self.K
  for col in sorted({j for row in active for j in row}):
   entries=[(i,row[col]) for i,row in enumerate(active) if row.get(col,K.zero)]
   for at,(i,value) in enumerate(entries):
    for j,other in entries[at+1:]:
     n1,d1=s.cancel(K.to_sympy(value)).as_numer_denom();n2,d2=s.cancel(K.to_sympy(other)).as_numer_denom();variables=n1.free_symbols|n2.free_symbols
     if len(variables)!=1:continue
     variable=next(iter(variables));u,w,gcd=s.gcdex(n1,n2,variable)
     gg=K.from_sympy(gcd)
     if not self.isunit(gg):continue
     ca=K.from_sympy(u*d1);cb=K.from_sympy(w*d2)
     assert self.isunit(K.from_sympy(s.denom(s.cancel(K.to_sympy(ca)))))
     assert self.isunit(K.from_sympy(s.denom(s.cancel(K.to_sympy(cb)))))
     row={key:ca*c for key,c in active[i].items()}
     for key,c in active[j].items():row[key]=row.get(key,K.zero)+cb*c
     row={key:c for key,c in row.items() if c}
     assert row[col]==gg
     self.combination_log.append({'method':'univariate Bezout identity','column':col,'entries':[str(K.to_sympy(value)),str(K.to_sympy(other))],'coefficients':[str(K.to_sympy(ca)),str(K.to_sympy(cb))],'unit':str(gcd)})
     return row
  return None

pp=s.symbols('pp');fminus=pp*(8*vp-1)**2+2;fplus=pp*(8*vp+1)**2+2
def verify_point_basis():
 K=s.QQ.frac_field(pp,vp);linear=BezoutLinear(K,[vp,fminus,fplus]);RR=R.subs(surface()).subs(finite_chart(),simultaneous=True).subs(aa,(pp+2)/vp).applyfunc(s.cancel)
 Q=s.Matrix([[1,0,0,0],[-1/vp,1,0,0],[0,0,1,0],[0,0,1/vp,1]])
 assert Q.det()==1
 RR=(s.kronecker_product(Q.T,Q.T)*RR).applyfunc(s.cancel)
 E,_,rep=linear.quotient(DomainMatrix.from_Matrix(RR.T).convert_to(K));relations=[];EE=E.to_dod()
 for ell in range(E.shape[1]):relations.append([(i//4,i%4,EE.get(i,{}).get(ell,K.zero)) for i in range(16) if EE.get(i,{}).get(ell,K.zero)])
 dims=[1,4];bases={0:[()],1:[(i,) for i in range(4)]};history={1:{i:{i:K.one} for i in range(4)}};reports=[]
 for n in range(2,6):
  mult=history[n-1];data={}
  for pre in range(dims[n-2]):
   for ell,rel in enumerate(relations):
    row={}
    for i,j,c in rel:
     for k,v in mult.get(4*pre+i,{}).items():
      key=4*k+j;row[key]=row.get(key,K.zero)+c*v
    row={j:v for j,v in row.items() if v}
    if row:data[len(relations)*pre+ell]=row
  mat=DomainMatrix(data,(len(relations)*dims[n-2],4*dims[n-1]),K);C,free,report=linear.quotient(mat);history[n]=C.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free];dims.append(len(free));reports.append(report)
 
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,v in history[n].get(4*j+i,{}).items():new[kk]=new.get(kk,K.zero)+c*v
   out={j:v for j,v in new.items() if v}
  return out
 pairings=[]
 for n in range(1,4):
  pair=s.Matrix([[K.to_sympy(evaluate(x+y).get(0,K.zero)) for y in bases[4-n]] for x in bases[n]]);det=s.factor(pair.det());assert linear.isunit(K.from_sympy(det));pairings.append(det)
 I=s.eye(4);lines=[I[:,0],I[:,1],I[:,2],I[:,3],s.Matrix([1,1/vp-8,1,8-1/vp]),s.Matrix([1,8+1/vp,-1,8+1/vp])]
 lines=[[K.from_sympy(v) for v in line] for line in lines]
 family=[(),(0,),(4,),(2,),(5,),(0,1),(2,3),(3,5),(0,1,2),(2,3,5),(3,4,5),(2,3,4),(0,1,2,3)]
 edges={1:(0,2,0),2:(0,3,4),3:(0,4,2),4:(0,1,5),5:(1,5,1),6:(3,6,3),7:(4,7,3),8:(5,9,2),9:(7,10,2),10:(7,11,4),11:(6,8,4),12:(8,12,3)}
 def left(line,w):
  out={}
  for i,c in enumerate(line):
   if not c:continue
   for j,v in evaluate((i,)+w).items():out[j]=out.get(j,K.zero)+c*v
  return {j:v for j,v in out.items() if v}
 ideals={};checks={};ireps={}
 for idx,inds in enumerate(family):
  ideals[idx]=[0];checks[idx]={};ireps[idx]=[]
  for n in range(1,5):
   rows=[left(lines[i],w) for i in inds for w in bases[n-1]]
   mat=DomainMatrix({j:r for j,r in enumerate(rows) if r},(len(rows),dims[n]),K)
   C,free,report=linear.quotient(mat);ideals[idx].append(report['rank']);checks[idx][n]=C;ireps[idx].append(report)
  ideals[idx].append(0)
 for ii,(jj,kk,xx) in edges.items():
  for y in family[kk]:
   row={}
   for j,c in enumerate(lines[y]):
    if not c:continue
    for z,v in left(lines[xx],(j,)).items():row[z]=row.get(z,K.zero)+c*v
   mat=DomainMatrix({0:{j:v for j,v in row.items() if v}},(1,dims[2]),K)
   assert (mat*checks[jj][2]).is_zero_matrix,(ii,jj,kk,xx,y)
  for n in range(5):assert ideals[kk][n]==dims[n]-ideals[ii][n+1]+ideals[jj][n+1],(ii,n)
 return {'localization_units':list(map(str,[vp,fminus,fplus])),'unit_row_combinations':linear.combination_log,'orthogonal_relations':rep,'dimensions':dims,'degree_quotients':reports,'bases':{n:[''.join('abcd'[i] for i in w) for w in bb] for n,bb in bases.items()},'Frobenius_pairing_determinants':list(map(str,pairings)),'linear_forms_in_original_dual_basis':['a-b/v','b','c+d/v','d','a-8b+c+8d','a+8b-c+8d'],'ideal_generators':family,'ideal_Hilbert_vectors':ideals,'ideal_component_pivots':ireps,'colon_edges':{ii:{'J':jj,'K':kk,'x_index':xx} for ii,(jj,kk,xx) in edges.items()},'all_colon_inclusions_and_dimensions':True}



def main():
 root=Path(__file__).resolve().parents[1];proof=verify_point_basis()
 from verify_x_full22 import exact_hilbert_from_coefficients
 RR=R.subs(surface()).subs(finite_chart(),simultaneous=True).subs(aa,(pp+2)/vp).subs(pp,-2/(8*vp-1)**2).applyfunc(s.cancel)
 K=s.QQ.frac_field(vp);relations=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]!=0] for j in range(6)]
 dims,steps=exact_hilbert_from_coefficients(relations,K,4);assert dims==[1,4,10,20,37]
 FF=F.subs(surface()).subs(finite_chart(),simultaneous=True).subs(aa,(pp+2)/vp).applyfunc(s.cancel)
 G0=s.Matrix([[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]]);GG=s.kronecker_product(G0,G0)
 assert (GG*FF*GG.T-FF.subs(vp,-vp)).applyfunc(s.cancel)==s.zeros(16)
 assert s.expand(fminus.subs(vp,-vp)-fplus)==0
 assert s.expand(fplus-fminus-32*pp*vp)==0
 report={'status':'PASS','scope':'The entire S4_11 finite chart, including t=+/-1; together with prior steps the full projection is classified.',
 'parameters':'p=aa*v-2, t=8*v; original aa=8*(p+2)/t.',
 'regularity_iff':'t*(p*(t-1)^2+2)*(p*(t+1)^2+2)!=0',
 'universal_Koszul_filtration':proof,
 'uniform_bad_curve_exclusion':{'branch':'p=-2/(8v-1)^2, v!=0 and 8v!=1','generic_Hilbert_dimensions':dims,'incremental_steps':steps,'full_degree4_relation_matrix_shape':[288,256],'generic_rank':219,'all_specializations_Hilbert_lower_bound':37,'other_branch':'Obtained by v->-v, preserving p.'},
 'all_isomorphisms_on_regular_domain':'(p,t)~(p,-t); scalar Gm is the full graded automorphism group.',
 'full_projection_consequence':'S4_11 consists exactly of the external families from verifier159, the present finite family and the infinity family from verifier163; all remaining crossed branches are excluded by verifiers161,162,164.',
 'limitations':['Independent audit, novelty search, twelve other marked rank-four projections, rank-five systems and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_two_squares_finite_regular_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: entire finite chart including t=+/-1; universal thirteen-ideal Koszul filtration with Bezout pivots; both F curves excluded; S4_11 full classification')
if __name__=='__main__':main()
