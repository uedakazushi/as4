from pathlib import Path
import json
from flint import fmpq_mpoly_ctx,fmpq_mpoly
r=json.load(open('work/4777_generic_three_linear_Q_input.json'));pc=fmpq_mpoly_ctx.get(tuple('z'+str(i) for i in range(9))+('x','y','t'));qc=fmpq_mpoly_ctx.get(tuple('z'+str(i) for i in range(9)));polys=[]
for s in r['Q_polynomials']:
 d={}
 for ex,c in fmpq_mpoly(s,pc).to_dict().items():d[ex[:9]]=d.get(ex[:9],0)+c*2**ex[9]*3**ex[10]*7**ex[11]
 polys.append(str(qc.from_dict(d)))
lines=['ring r=0,('+','.join('z'+str(i) for i in range(9))+'),dp;','option(redSB);','ideal I='+','.join(polys)+';','int tm=timer;','ideal G=std(I);','print("QQ_CLOSED_SIZE="+string(size(G)));','print("QQ_CLOSED_DIM="+string(dim(G)));','print("QQ_CLOSED_DEG="+string(mult(G)));','print("QQ_CLOSED_TIME="+string(timer-tm));','print(hilb(G,1));','write("work/4780_QQ_closed_threeL_GB.txt",G);','LIB "primdec.lib";','list P=minAssGTZ(I);','print("QQ_CLOSED_COMPONENTS="+string(size(P)));','int i;ideal J;for(i=1;i<=size(P);i++){J=std(P[i]);print("QQ_CLOSED_COMPONENT="+string(i)+",DIM="+string(dim(J))+",DEG="+string(mult(J))+",SIZE="+string(size(J)));write("work/4780_QQ_closed_component_"+string(i)+".txt",J);}','print("QQ_CLOSED_TOTAL_TIME="+string(timer-tm));','quit;'];Path('work/4780_exact_QQ_threeL_closed_GB.sing').write_text('\n'.join(lines)+'\n')
