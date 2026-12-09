from pathlib import Path
import json,functools,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y','t'),ordering='lex');A,H,C,D,f,j,p,w,x,y,t=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qc=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'))
@functools.cache
def param(text):return sum((co*x**int(a)*y**int(b)*t**int(c)for(a,b,c),co in fmpq_mpoly(text,pc).to_dict().items()),zero)
V=[zero]*12;V[1]=A;V[3]=y+2*C-2*H-2*t*f;V[4]=one;V[5]=f;V[6]=C;V[8]=D;V[9]=j;V[11]=w
rows=[[param(s)for s in row]for row in family['linear_rows']];rest=sum((co*V[k]for k,co in enumerate(rows[0])if k not in[0,7]),zero);assert rows[0][7]-2*rows[0][0]==4
V[7]=-(rows[0][0]*p+rest)/4;V[0]=p-2*V[7];V[2]=-fmpq(3,2)*sum((co*V[k]for k,co in enumerate(rows[1])if k!=2),zero);V[10]=-sum((co*V[k]for k,co in enumerate(rows[2])if k!=10),zero)
assert all(not sum((a*b for a,b in zip(row,V)),zero)for row in rows)
vc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'))
@functools.cache
def power(k,e):return(V+[x,y,t])[k]**e
def evaluate(text):
 out=zero
 for ex,co in fmpq_mpoly(text,vc).to_dict().items():
  term=ctx.constant(co)
  for k,e in enumerate(ex):
   if e:term*=power(k,int(e))
  out+=term
 return out
Q=[evaluate(text)for text in qc['known_six_quadrics']+[row['quadric']for row in qc['records']]+[qc['reflected_quadric']]]
combo=3*Q[3]-2*Q[12]+fmpq(3,2)*Q[13]
report={'status':'PASS_FRESH_GENERAL_T_SUNIT_THREE_LINEAR_KERNEL_AND_Q15_SOURCE','variables':list(ctx.names())if hasattr(ctx,'names')else['A','H','C','D','f','j','p','w','x','y','t'],'V':list(map(str,V)),'Q15':list(map(str,Q)),'Q10':str(Q[10]),'A_combo':str(combo),'Q10_w_coefficient':str(Q[10].derivative(7)),'A_combo_A_coefficient':str(combo.derivative(0)),'scope':'Conditional three-linear kernel only; no allclosed generic-t three-linear necessity or AS sufficiency claim.','seconds':time.monotonic()-st}
Path('work/5487_general_Sunit_source_probe.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({key:report[key]for key in ['status','Q10','A_combo','Q10_w_coefficient','A_combo_A_coefficient','seconds']},indent=2),flush=True)
