"""Remaining two-parameter branch: Newton inverse before Pf normalization.

600s/2GiB,120s stages;unchanged h/t degree100,40000bits,1m products.
"""
import functools,json,signal,time
from first_I_diagonal_quadratic_monogenic_tensor import construct
from first_I_quartic_Newton_inverse import inverse
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,E,h,t,S,U,n,ii,v,C,W,R,P,source=construct();signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));invP,norm=inverse(E,P);print('EXACT_QUARTIC_NEWTON_P_INVERSE','seconds',time.monotonic()-start,'degrees',B.max_degrees,'products',B.multiplications,flush=True);zero,one=E.zero,E.one
    @functools.cache
    def pf(ids):
        if not ids:return one
        return sum(((-1 if j%2==0 else 1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero)
    adj=[[zero]*6 for _ in range(6)]
    for i in range(6):
        for j in range(i+1,6):adj[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6)if k not in[i,j]));adj[j][i]=-adj[i][j]
    assert all(sum((C[i][k]*adj[k][j]for k in range(6)),zero)==(P if i==j else zero)for i in range(6)for j in range(6));RR=[]
    for i in range(6):
        row=[-sum((adj[i][j]*R[j][k]for j in range(6)),zero)*invP for k in range(16)];RR.append(row);print('EXACT_QUADRATIC_PF_NORMALIZED_RELATION',i,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True)
    assert all(RR[j][1]+RR[j][4]==E(int(j==0))and RR[j][3]+RR[j][12]==E(int(j==1))and RR[j][7]+RR[j][13]==E(int(j==2))and RR[j][11]+RR[j][14]==E(int(j==3))and RR[j][15]==E(int(j==4))and RR[j][5]==E(int(j==5))for j in range(6))
    report={'status':'EXACT_REMAINING_DIAGONAL_PF_NORMALIZED_RELATIONS_ONLY_NO_AS_CLAIM','P_inverse':[[encode(c)for c in invP.values]],'P_Newton_norm':encode(norm),'base_max_degrees':B.max_degrees,'base_products':B.multiplications};(ROOT/'work/first_I_diagonal_quadratic_Pf_normalized_relations_report.json').write_text(json.dumps(report,indent=2)+'\n');return B,E,h,t,S,U,n,ii,v,C,W,RR,P,source,report


if __name__=='__main__':
    start=time.monotonic()
    try:run()
    except Exception as e:(ROOT/'work/first_I_diagonal_quadratic_Pf_normalized_relations_STOP.json').write_text(json.dumps({'status':'QUARTIC_NEWTON_PF_NORMALIZATION_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
