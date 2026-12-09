"""Different discovery method: cancel the six-by-six Pfaffian adjugate first.

600s/2GiB whole,120s stage,unchanged degree100/40000bit/1mproducts.
"""
import functools,json,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h1_point_plane_probe import run as point_plane
from first_I_primitive_tower_rows import leaves,encode


def run():
    start=time.monotonic();B,F,E,Q,up,um,R,W,rho,sample,point,source,P=point_plane();signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));one,zero=Q.one,Q.zero
    C=[[R[j][1]+R[j][4]for j in range(6)],[R[j][3]+R[j][12]for j in range(6)],[R[j][7]+R[j][13]for j in range(6)],[R[j][11]+R[j][14]for j in range(6)],[R[j][15]for j in range(6)],[R[j][5]for j in range(6)]]
    assert all(C[i][j]==-C[j][i]for i in range(6)for j in range(6))
    @functools.cache
    def pf(ids):
        if not ids:return one
        return sum(((-1 if j%2==0 else 1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero)
    assert pf(tuple(range(6)))==P
    adj=[[zero]*6 for j in range(6)]
    for i in range(6):
        for j in range(i+1,6):adj[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6)if k not in[i,j]));adj[j][i]=-adj[i][j]
    assert all(sum((C[i][k]*adj[k][j]for k in range(6)),zero)==(P if i==j else zero)for i in range(6)for j in range(6))
    RR=[]
    for i in range(6):
        row=[-sum((adj[i][j]*R[j][k]for j in range(6)),zero)/P for k in range(16)];RR.append(row)
        actual=[max(int(p.degrees()[q])for c in row for a in leaves(c)for p in[a.real,a.imag,a.den])for q in range(2)]
        print('PF_NORMALIZED_RELATION',i,'actualdegrees',actual,'seconds',time.monotonic()-start,'products',B.multiplications,flush=True)
    assert all(RR[j][1]+RR[j][4]==Q(int(j==0))and RR[j][3]+RR[j][12]==Q(int(j==1))and RR[j][7]+RR[j][13]==Q(int(j==2))and RR[j][11]+RR[j][14]==Q(int(j==3))and RR[j][15]==Q(int(j==4))and RR[j][5]==Q(int(j==5))for j in range(6))
    report={'status':'EXACT_PFAFFIAN_NORMALIZED_ORIGINAL_RELATION_BASIS_NO_KOSZUL_CLAIM','seconds':time.monotonic()-start,'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'relations':[[encode(c)for c in row]for row in RR]};(ROOT/'work/first_I_diagonal_h1_Pf_normalized_relations_report.json').write_text(json.dumps(report,indent=2)+'\n');return B,F,E,Q,up,um,RR,W,rho,sample,point,source,P


if __name__=='__main__':
    start=time.monotonic()
    try:run()
    except Exception as e:(ROOT/'work/first_I_diagonal_h1_Pf_normalized_relations_STOP.json').write_text(json.dumps({'status':'PF_NORMALIZATION_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
