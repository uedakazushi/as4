"""Direct small pairing proof of the four-hyperplane cycle over two parameters.

No point-scheme elimination or high tower inverse;600s/2GiB,120s stages,
unchanged field degree100/40000bits/1m base products.
"""
import itertools,json,signal,time
from first_I_diagonal_h1_chart2_direct_nil_planes import run as planes
from first_I_primitive_tower_rows import primitive,encode,leaves
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,F,E,Q,up,um,R,W,rho,sample,point,source,P,data,previous=planes();signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));zero,one=Q.zero,Q.one;total=lambda v:sum(v,zero)
    def det(M):
        out=zero
        for pm in itertools.permutations(range(len(M))):
            v=one
            for i,j in enumerate(pm):v*=M[i][j]
            out+=(-1 if sum(pm[i]>pm[j]for i in range(len(M))for j in range(i+1,len(M)))%2 else 1)*v
        return out
    def colmatrix(ann,x):return[[total(z[k]*total(R[k][4*a+b]*x[b]for b in range(4))for k in range(6))for a in range(4)]for z in ann]
    qs=[];records=[];pairings=[]
    for name,(parent,eta,avec,ann),(opposite,oeta,oavec,oann)in zip(['up','um'],data,data[::-1]):
        N=colmatrix(ann,eta);chosen=None
        for a,b in itertools.combinations([2,3,0,1],2):
            lam=[N[1][a]*N[2][b]-N[2][a]*N[1][b],N[2][a]*N[0][b]-N[0][a]*N[2][b],N[0][a]*N[1][b]-N[1][a]*N[0][b]]
            if any(sample(c)for c in lam):chosen=a,b,lam;break
        assert chosen;a,b,lam=chosen;assert all(not total(lam[i]*N[i][j]for i in range(3))for j in range(4));q=[total(lam[i]*ann[i][j]for i in range(3))for j in range(6)];q,scalar=primitive(dict(enumerate(q)),B);q=[q[j]for j in range(6)];L=[[total(q[k]*R[k][4*a+b]for k in range(6))for b in range(4)]for a in range(4)]
        assert all(not total(L[a][b]*x[b]for b in range(4))for a in range(4)for x in[parent,eta]);assert all(not total(x[a]*L[a][b]for a in range(4))for b in range(4)for x in[opposite,oeta]);A=[[total(x[a]*L[a][b]*y[b]for a in range(4)for b in range(4))for y in[opposite,oeta]]for x in[parent,eta]];d=det(A);assert sample(d);qs.append(q);pairings.append(A);records.append({'name':name,'q_cross_columns':[a,b],'q':[encode(c)for c in q],'pairing':[[encode(c)for c in row]for row in A],'pairing_determinant':encode(d),'finite_pairing_determinant':sample(d)});print('EXACT_DIRECT_TWO_PARAMETER_PAIRING',name,'seconds',time.monotonic()-start,'degrees',B.max_degrees,'products',B.multiplications,flush=True)
    A,D=pairings;J=[[zero,-one],[one,zero]]
    def mm(A,D):return[[total(A[i][k]*D[k][j]for k in range(len(D)))for j in range(len(D[0]))]for i in range(len(A))]
    phi=mm(mm(mm(J,D),J),A);assert not phi[0][0]+phi[1][1];dd=det(phi);assert dd;phi2=mm(phi,phi);assert phi2==[[-dd,zero],[zero,-dd]]
    direct=det([[c for c in v]for v in[data[0][0],data[0][1],data[1][0],data[1][1]]]);assert sample(direct)
    report={'status':'EXACT_DIAGONAL_H1_TWO_PERFECT_PAIRINGS_TRACE_ZERO_FOUR_HYPERPLANE_CYCLE','seconds':time.monotonic()-start,'direct_nil_plane_cycle':previous,'pairing_records':records,'direct_sum_determinant':encode(direct),'phi':[[encode(c)for c in row]for row in phi],'trace_zero_and_Cayley_Hamilton_exact':True,'all_original_left_and_right_pairing_kernels_exact':True,'base_max_degrees':B.max_degrees,'base_products':B.multiplications};(ROOT/'work/first_I_diagonal_h1_chart2_two_pairings_report.json').write_text(json.dumps(report,indent=2)+'\n');return B,F,E,Q,up,um,R,W,rho,sample,point,source,P,data,qs,pairings,report


if __name__=='__main__':
    start=time.monotonic()
    try:run()
    except Exception as e:(ROOT/'work/first_I_diagonal_h1_chart2_two_pairings_STOP.json').write_text(json.dumps({'status':'DIRECT_TWO_PAIRINGS_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
