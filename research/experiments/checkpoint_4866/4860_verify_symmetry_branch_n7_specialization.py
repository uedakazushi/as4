from pathlib import Path
import json,itertools,functools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();data=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));ctx=fmpq_mpoly_ctx.get(('r',));r=ctx.gens()[0];mod=r*r-2;Z=ctx.constant(0);O=ctx.constant(1);red=lambda p:p%mod
def inv(p):
 p=red(p);conjugate=p.compose(-r);norm=red(p*conjugate);assert norm and norm.is_constant();out=conjugate/norm.to_dict()[(0,)];assert red(p*out)==O;return out
hh=O;x=y=7*O;t=Z;s=inv(10+16*r);f=Z;ac=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'));subs=[hh,s,f,x,y,t];evaluate=lambda p:red(fmpq_mpoly(p,ac).compose(*subs));den=evaluate(data['auxiliary_denominator']);aux=[red(evaluate(q)*inv(den))for q in data['auxiliary_numerators']];uu,g,j=aux
V=[Z]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[11]=O;V[1]=red(2*((y-2*hh)*s+uu));V[3]=red((y-2*hh)*s-2*uu);V[6]=-uu;V[8]=uu;pc=fmpq_mpoly_ctx.get(('x','y','t'))
for index,row in zip(data['linear_solved_coordinates'],data['linear_rows']):
 coefficients=[red(fmpq_mpoly(q,pc).compose(x,y,t))for q in row];V[index]=red(-sum((red(c*V[k])for k,c in enumerate(coefficients)if k!=index),Z)*inv(coefficients[index]))
for row in data['linear_rows']:assert not red(sum((fmpq_mpoly(q,pc).compose(x,y,t)*v for q,v in zip(row,V)),Z))
qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'))
for q in data['quadrics']:assert not red(fmpq_mpoly(q,qc).compose(s,f,hh,y,t))
C=[[Z]*12 for j in range(12)]
for coefficients,(i,j)in zip(data['global_kernel_numerator'],itertools.combinations(range(12),2)):
 C[i][j]=red(sum((fmpq_mpoly(q,pc).compose(x,y,t)*v for q,v in zip(coefficients,V)),Z));C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return O
 return red(sum(((-1 if k%2==0 else 1)*C[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),Z))
P=pf(tuple(range(6)));assert P;norm=red(P*P.compose(-r));assert norm and norm.is_constant()
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
parent=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_all_closed_complete_certificate.json'));assert parent['status'].startswith('PASS_')
report={'status':'PASS_ORIGINAL_N7_PUNIT_RANK6_SYMMETRY_BRANCH_LIMIT_BOTH_SQRT2_CONJUGATES','coefficients':{'h':'1','x':'7','y':'7','t':'0','s':str(s),'f':'0'},'V':[str(v)for v in V],'auxiliary_denominator':str(den),'original_P':str(P),'original_P_full_QQ_norm':str(norm),'all15_border_Pfaffians_zero':True,'all3_L_zero':True,'both_original_constructed_quadrics_zero':True,'AS_status':'Koszul AS by completed allclosed diagonal theorem707, after verifying this is an original Punit/rank6 candidate.','generic_symmetry_curve_AS_sufficiency_not_yet_registered':True,'seconds':time.monotonic()-st};Path('work/4860_symmetry_branch_n7_original_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
