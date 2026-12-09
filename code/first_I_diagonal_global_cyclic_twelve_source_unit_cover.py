"""Full original cyclic twelve-phase source by an actual constant minor.

No n0/n1 exclusion is inferred from a generic frame. Reconstruct all
cyclic constraints directly and seek constant pivots in the nonfree
original C coefficients. Native100/40000bit/100k terms/1mproducts;
120s/600s/2GiB/2m cells.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(*sp.symbols('n t'));n,t=map(K,K.parameters);z,o=K.zero,K.one;ii=K('I');pairs=list(itertools.combinations(range(12),2));index={pair:j for j,pair in enumerate(pairs)};F=[[z]*12 for _ in range(16)];specs=[[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,n),(2,n/2),(8,n/2),(6,t/2),(9,t/2)]]
 for j,row in enumerate(specs):
  for a,c in row:F[a][j]=c
 for j,(a,b)in enumerate(itertools.combinations(range(4),2),6):F[4*a+b][j]=ii;F[4*b+a][j]=-ii
 G=[[z]*16 for _ in range(12)]
 for j,(a,b)in enumerate([(0,1),(0,3),(1,3),(2,3)]):G[j][4*a+b]=G[j][4*b+a]=o
 G[4][15]=o;G[5][5]=o
 for j,(a,b)in enumerate(itertools.combinations(range(4),2),6):G[j][4*a+b]=o/(2*ii);G[j][4*b+a]=-o/(2*ii)
 assert all(sum((G[i][a]*F[a][j]for a in range(16)if G[i][a]and F[a][j]),z)==int(i==j)for i in range(12)for j in range(12))
 sparse=[[(j,c)for j,c in enumerate(row)if c]for row in F]
 @functools.cache
 def word(a,b,c,d):
  row={}
  for i,v in sparse[4*a+b]:
   for j,w in sparse[4*c+d]:
    if i==j:continue
    at=index[min(i,j),max(i,j)];row[at]=row.get(at,z)+(1 if i<j else-1)*v*w
  return{j:c for j,c in row.items()if c}
 labels=[];M=[]
 for w in itertools.product(range(4),repeat=4):
  orbit={w[j:]+w[:j]for j in range(4)}
  if len(orbit)!=4 or w!=min(orbit):continue
  a,b,c,d=w;A=word(a,b,c,d);B=word(d,a,b,c);row={j:A.get(j,z)-ii*B.get(j,z)for j in A.keys()|B.keys()};row={j:c for j,c in row.items()if c}
  if row:labels.append(list(w));M.append(row)
 data=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'))
 def par(text):return sum((K(c)*n**int(m[0]+m[1])*t**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),z)
 B=[[par(c)for c in row]for row in data['global_kernel_numerator']];free=[0,1,2,3,4,5,6,7,9,10,12,13];assert all(B[j][h]==int(i==h)for i,j in enumerate(free)for h in range(12));assert all(not sum((c*B[j][h]for j,c in row.items()),z)for row in M for h in range(12));nonfree=[j for j in range(66)if j not in free];AA=[{j:c for j,c in row.items()if j in nonfree}for row in M];rowlabels=list(range(len(M)));pivs=[];chosen=[];pivots=[]
 def constant(c):return max(c.real.degrees()+c.imag.degrees()+c.den.degrees())<=0
 for k in range(54):
  options=[(len(AA[i]),i,j)for i in range(k,len(M))for j,c in AA[i].items()if j not in pivs and c and constant(c)];assert options,('NO_PARAMETER_INDEPENDENT_PIVOT',k)
  _,i,col=min(options);AA[k],AA[i]=AA[i],AA[k];rowlabels[k],rowlabels[i]=rowlabels[i],rowlabels[k];chosen.append(rowlabels[k]);pivs.append(col);a=AA[k][col];assert constant(a);pivots.append(a);AA[k]={j:c/a for j,c in AA[k].items()}
  for i in range(k+1,len(M)):
   c=AA[i].get(col,z)
   if c:
    row=dict(AA[i])
    for j,v in AA[k].items():row[j]=row.get(j,z)-c*v
    AA[i]={j:v for j,v in row.items()if v}
  if k%10==9:print('GLOBAL_CYCLIC_CONSTANT_MINOR',k+1,'seconds',time.monotonic()-st,'products',K.multiplications,flush=True)
 assert set(pivs)==set(nonfree);det=o
 for c in pivots:det*=c
 assert constant(det)and det
 full_checks=0
 for a,b,c,d in itertools.product(range(4),repeat=4):
  A=word(a,b,c,d);D=word(d,a,b,c);row={j:A.get(j,z)-ii*D.get(j,z)for j in A.keys()|D.keys()};assert all(not sum((v*B[j][h]for j,v in row.items()if v),z)for h in range(12));full_checks+=12
 out={'status':'EXACT_GLOBAL_ORIGINAL_DIAGONAL_CYCLIC_TWELVE_SOURCE_WITH_CONSTANT_RANK54_MINOR','parameters':['n','t'],'base':'Every n,t in characteristiczero,for the original diagonal firstI symmetricU6 plus i*antisymmetric6 frame;no n0/n1 exclusion in this LINEAR source theorem.','actual_original_F':[[encode(c)for c in row]for row in F],'actual_constant_F_left_inverse':[[encode(c)for c in row]for row in G],'all144_constant_F_left_inverse_entries_exact_identity':True,'actual_cyclic_constraint_word_labels':labels,'actual_sparse_cyclic_constraint_rows':[[[j,encode(c)]for j,c in sorted(row.items())]for row in M],'original_C_pair_labels':[list(p)for p in pairs],'actual_original_twelve_C_source':[[encode(c)for c in row]for row in B],'actual_constant_free_C_entries':free,'all144_constant_free_projection_entries_exact_identity':True,'all3072_full_original_cyclic_source_coefficients_exact_zero':full_checks==3072,'actual_rank54_minor_rows':chosen,'actual_rank54_minor_columns':pivs,'actual_constant_gaussian_pivots':list(map(encode,pivots)),'actual_rank54_minor_determinant':encode(det),'all54_pivots_parameter_independent':True,'all_closed_full_source_logic':'The originalsource has its constant12entry identity projection and solves every cyclicconstraint. The indexed54minor is a nonzero constant,proved by54constantpivot operations on exactly the actual original nonfree Ccolumns. Thus rank54/kernel12 at EVERY closed n,t,and the originalsource spans it. No generic scalar frame or nonzero parameter minor is inverted.','native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_global_cyclic_twelve_source_unit_cover.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'rows',len(M),'det',det,'seconds',time.monotonic()-st,'products',K.multiplications,flush=True);return out

if __name__=='__main__':run()
