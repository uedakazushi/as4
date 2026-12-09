from pathlib import Path
import json,re,itertools,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx
slug='scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family';D=json.load(open('research_inputs/'+slug+'.json'));T=json.load(open('work/3519_global_reflection_matrix.json'))['compact_matrix'];base=Path('work/'+slug+'/replay.sing').read_text().split('matrix C[12][12];')[0];lines=[base]
for j,row in enumerate(T):lines.append('poly w'+str(j)+'='+'+'.join('('+c+')*v'+str(k)for k,c in enumerate(row)if c!='0')+';')
lines+=['number hp=1/hh;number xp=y;number yp=x;number tp=t;']
def target(s):return re.sub(r'\b(hh|x|y|t)\b',lambda m:{'hh':'hp','x':'xp','y':'yp','t':'tp'}[m.group()],s)
lc=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'),ordering='lex');pc=fmpq_mpoly_ctx.get(('hh','x','y','t'),ordering='lex')
lines.append('number denp='+target(D['auxiliary_denominator'])+';')
for name,num in zip(['up','gp','jp'],D['auxiliary_numerators']):
 co={m:{}for m in [(1,0),(0,1),(0,0)]}
 for m,c in fmpq_mpoly(num,lc).to_dict().items():assert m[1:3]in co;co[m[1:3]][(m[0],)+m[3:]]=c
 parts=[]
 for m,alias in [((1,0),'w4'),((0,1),'w5'),((0,0),'w11')]:parts.append('('+target(str(pc.from_dict(co[m])))+')*'+alias)
 lines.append('poly '+name+'=('+ '+'.join(parts)+')/denp;')
lines+=['poly z4=w4;poly z5=w5;poly z7=gp;poly z9=jp;poly z11=w11;','poly z1=2*hp*((yp-2*hp)*z4-tp*z5+up);','poly z3=(yp-2*hp)*z4-2*up;poly z6=tp*z5-up;poly z8=hp*up;']
for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):lines.append('poly z'+str(j)+'=-('+'+'.join('('+target(c)+')*z'+str(k)for k,c in enumerate(row)if k!=j and c!='0')+')/('+target(row[j])+');')
lines+=['int bad=0;poly remp;']
for j in range(12):lines.append('if(w'+str(j)+'!=z'+str(j)+'){bad++;print("ERROR_REFLECTION_PLANE_'+str(j)+'");}')
lines.append('if(bad==0){print("PASS_REFLECTION_ALL12_LINEAR_PLANE_IDENTITIES");}')
qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');tc=fmpq_mpoly_ctx.get(('hh','y','t'),ordering='lex')
for j,num in enumerate(D['quadrics']):
 co={}
 for m,c in fmpq_mpoly(num,qc).to_dict().items():co.setdefault(m[:2],{})[m[2:]]=c
 terms=[]
 for (a,b),dic in co.items():terms.append('('+target(str(tc.from_dict(dic)))+')*w4^'+str(a)+'*w5^'+str(b)+'*w11^'+str(2-a-b))
 lines+=['poly H'+str(j)+'='+'+'.join(terms)+';','remp=reduce(H'+str(j)+',G);','if(remp!=0){bad++;print("ERROR_REFLECTION_QUAD_'+str(j)+'");}else{print("PASS_REFLECTION_QUAD_'+str(j)+'");}']
lines+=['if(bad==0){print("PASS_REFLECTION_CONSTRUCTED_GENERIC_FAMILY_COMPLETE");}','quit;'];Path('work/3520_generic_reflection_family_QQ.sing').write_text('\n'.join(lines)+'\n');Path('work/3520_generic_reflection_family_GF.sing').write_text('\n'.join(lines).replace('(0,hh,y,t)','(1009,hh,y,t)')+'\n');print('REFLECTION_FAMILY_SCRIPTS_READY',len(lines),flush=True)
