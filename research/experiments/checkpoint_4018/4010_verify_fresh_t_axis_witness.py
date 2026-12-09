from pathlib import Path
import json,gzip,itertools,functools,time,math,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,fmpq
st=time.monotonic();kind=sys.argv[1]if len(sys.argv)>1 else'first';weight=int(sys.argv[2])if len(sys.argv)>2 else 1;wp='work/'+('4005'if kind=='first'else'4009')+'_weight'+str(weight)+'_witness_literal.json.gz';W=json.loads(gzip.decompress(Path(wp).read_bytes()));D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());Qd=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));px,py,pt=pc.gens();pz=pc.constant(0);C=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('t',));g=C.gens();v=g[:12];t=g[12];zero=C.constant(0);one=C.constant(1)
def par(ss):
 q=fmpq_mpoly(ss,pc).compose(pz,pz,pt);return C.from_dict({(0,)*12+(int(e[2]),):c for e,c in q.to_dict().items()})
CC=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((par(ss)*v[k]for k,ss in enumerate(row)if ss!='0'),zero);CC[i][j]=q;CC[j][i]=-q
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));Q=[]
for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]:Q.append(C.from_dict({tuple(int(a)for a in e[:12])+(int(e[14]),):c for e,c in fmpq_mpoly(ss,src).to_dict().items()if not e[12]and not e[13]}))
P=pf(tuple(range(6)));L=[sum((par(ss)*v[j]for j,ss in enumerate(row)if ss!='0'),zero)for row in D['linear_rows']];target=P*L[W['target_L_index']];pairs=list(itertools.combinations_with_replacement(range(12),2));pfsets=list(itertools.combinations(range(12),8))
def group(poly):
 dd={};scale=1
 for e,c in poly.to_dict().items():
  scale=math.lcm(scale,int(c.denominator));row=tuple(int(a)for a in e[:12]);ex=int(e[12]);cs=dd.setdefault(row,{})
  cs[ex]=cs.get(ex,fmpq(0))+c
 out={}
 for row,cs in dd.items():out[row]=fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs)+1)])
 return out,scale
polyscale=0;acc={}
for k,(key,ns)in enumerate(zip(W['source_basis_keys'],W['cleared_source_numerator_coefficients'])):
 if key<1170:
  qi,mi=divmod(key,78);i,j=pairs[mi];q=Q[qi]*v[i]*v[j]
 else:q=pf(pfsets[key-1170])
 dd,sc=group(q);mul=fmpq_poly([fmpq(c)for c in ns])*sc
 for row,p in dd.items():acc[row]=acc.get(row,fmpq_poly([]))+mul*p
Dq=fmpq_poly([fmpq(c)for c in W['common_denominator_coefficients']]);dd,sc=group(target)
for row,p in dd.items():acc[row]=acc.get(row,fmpq_poly([]))-Dq*sc*p
assert all(not p for p in acc.values());rep={'status':'PASS_FRESH_ORIGINAL_QQ_T_GLOBAL_MEMBERSHIP_IDENTITY','scope':'No3L assumptions. Rebuilt originalN,C,Q15,P,L and all selected sourcecolumns from permanent inputs. Exactidentity overQQ[t,V12], permits all closed t with specified denominator nonzero.','witness_kind':kind,'weight':weight,'target_L_index':W['target_L_index'],'D_degree':Dq.degree(),'selected_source_columns':len(W['source_basis_keys']),'all_V_monomial_rows':len(acc),'seconds':time.monotonic()-st};Path('work/4010_'+kind+'_weight'+str(weight)+'_fresh_verified.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep)
