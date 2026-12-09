from pathlib import Path
import json
s=json.load(open('work/6077_resonant_double_low_frame_model.json'));A=json.load(open('work/5900_conditional_parameter_module.json'))['targets'][0]['linear_coefficients']
from flint import fmpq_mpoly_ctx,fmpq_mpoly
old=fmpq_mpoly_ctx.get(('k','tau'));new=fmpq_mpoly_ctx.get(('k',));k=new.gen(0);co=[]
for t in A:
 p=fmpq_mpoly(t,old)
 if not p:co.append('0');continue
 M=3;v=sum((c*k**(int(e[0])+M-int(e[1]))*(k+1)**(2*int(e[1]))for e,c in p.to_dict().items()),new.constant(0));co.append(str(v))
a0='+'.join('('+c+')*w'+str(i)for i,c in enumerate(co)if c!='0')
for prime in[1009,0]:
 text='ring R=('+str(prime)+',k),('+','.join('w'+str(i)for i in range(9))+'),dp;\noption(redSB);\noption(prot);\nint oldbound=degBound;degBound=4;\nideal I='+',\n'.join(s['quadrics']+s['original_Pf33'])+';\npoly P='+s['P']+';\npoly A0='+a0+';\nideal G=std(I);\nprint("TRUNCATED4_SIZE");size(G);\nprint("PA0_REMAINDER");reduce(P*A0,G);\nfor(int i=0;i<9;i++){print("PW_REMAINDER_"+string(i));reduce(P*var(i+1),G);}\nprint("TRUNCATED_G_ALL");G;\nquit;\n';Path('work/6078_resonant_double_truncated4_'+str(prime)+'.sing').write_text(text)
