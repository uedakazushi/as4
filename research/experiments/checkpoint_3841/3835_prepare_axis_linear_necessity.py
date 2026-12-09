from pathlib import Path
import json,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_v11_open_three_linear_necessities';fam='scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family';weight='research_inputs/'+slug+'_original_weights.json.gz';shutil.copy2('work/3834_axis_verified_original_weights.json.gz',weight)
inp={'scope':'ALL closed x on y=t=0: exact original495Pf degree5 identities x²PL0v11,xPL1v11,PL2v11 with QQ[x]sourcecoeffdegree<=5. Thus atx!=0,P!=0,v11!=0 allthreeLareUNCONDITIONALLYnecessary. No genericaxisexhaustion or v11zero exclusion.','family_input':'research_inputs/'+fam+'.json','original_identity_weights':weight,'target_x_powers':[2,1,0],'expected_nonzero_source_counts':[1220,1352,1370],'expected_max_source_parameter_degree':5}
for k in ['family_input','original_identity_weights']:inp[k+'_sha256']=hashlib.sha256(Path(inp[k]).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
code='''from pathlib import Path
import json,gzip,hashlib,functools,itertools,sys,time,sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
SLUG=SLUG_PLACEHOLDER
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','original_identity_weights']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
st=time.monotonic();D=json.loads((ROOT/inp['family_input']).read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x',));pc=fmpq_mpoly_ctx.get(('x','y','t'));gg=ctx.gens();v=gg[:12];x=gg[-1];zero=ctx.constant(0);one=ctx.constant(1)
def axis(co):return fmpq_mpoly(co,pc).compose(x,zero,zero)
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 value=sum((axis(c)*v[k]for k,c in enumerate(row)if c!='0'),zero);C[i][j]=value;C[j][i]=-value
@functools.lru_cache(None)
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));Ls=[sum((axis(c)*v[k]for k,c in enumerate(row)),zero)for row in D['linear_rows']];allix=list(itertools.combinations(range(12),8));W=json.loads(gzip.decompress((ROOT/inp['original_identity_weights']).read_bytes()));assert W['status']=='PASS_DIRECT_ORIGINAL_AXIS_QQ_THREE_WEIGHTED_P_L_V11_IDENTITIES'and W['target_x_powers']==inp['target_x_powers'];records=[]
for rec,power,count in zip(W['identities'],inp['target_x_powers'],inp['expected_nonzero_source_counts']):
 ans=zero;assert len(rec['source_weights'])==count
 for term in rec['source_weights']:
  key=term['source_key'];assert 0<=key<5940;ii,j=divmod(key,12);cs=term['coefficients'];assert len(cs)<=6;coef=ctx.from_dict({(0,)*12+(e,):fmpq(c)for e,c in enumerate(cs)if c!='0'});ans+=coef*pf(allix[ii])*v[j]
 target=x**power*P*Ls[rec['target_index']]*v[11];assert ans==target;records.append({'target_index':rec['target_index'],'target_multiplier_x_power':power,'nonzero_original_Pf_times_V_source_weights':count,'max_source_x_degree':rec['max_x_degree'],'all_original_QQ_polynomial_coefficients_equal':True});print('PASS_ALL_CLOSED_AXIS_ORIGINAL_QQ_PF_LINEAR_IDENTITY',rec['target_index'],time.monotonic()-st,flush=True)
# Independent uniform full-kernel replay uses only rational-constant pivots, so no closed x is discarded.
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y
a,b,c,d=Y;xs=S.Symbol('x',real=True);R=reconstruct_unit_kernel([a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+xs*a*a],(xs,),());N=S.Matrix([[S.sympify(q,locals={'x':xs,'y':S.Integer(0),'t':S.Integer(0)})for q in row]for row in D['global_kernel_numerator']]);assert R['uniform_constraint_rank']==54 and R['kernel'].cols==12 and(R['kernel']*N[R['free_rows'],:]-N).applyfunc(S.expand)==S.zeros(66,12)
free=D['compact_free_rows'];assert N[free,:]==S.eye(12)
report={'status':'PASS_ALL_CLOSED_NONZERO_X_V11_OPEN_THREE_ORIGINAL_LINEAR_NECESSITIES','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_polynomial_identities':records,'axis_full_cyclic_constraint_rank':54,'axis_full_cyclic_kernel_dimension':12,'inverted_parameters_in_kernel_replay':[],'necessary_conditions':'rankC<=6,x!=0,P!=0,v11!=0 imply L0=L1=L2=0','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['No assertion thatv11isnonzero onalloriginalaxis candidates.','No genericaxiscount/exhaustion follows from the linearnecessitiesalone.','OffaxisthreeLnecessity, independentaudit and fullAS4 classification remainopen.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(code.replace('SLUG_PLACEHOLDER',repr(slug)))
print(slug)
