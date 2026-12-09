"""New direct method: descend canonical nil-plane equations before inversion.

Original Pf-normalized relations;600s/2GiB,120s stages,unchanged
both-variable degree100/40000bit/1m base products.
"""
import itertools,json,signal,time
from flint import nmod_mat
from first_I_diagonal_h1_Pf_normalized_relations import run as relations
from first_I_primitive_tower_rows import encode,leaves,primitive,lift_base
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,F,E,Q,up,um,R,W,rho,sample,point,source,P=relations();signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));one,zero=Q.one,Q.zero;N=NativeQuadraticFunctionField(B,Q.square.a.a);nlift=lambda c:NativeQuadraticFraction(N,c,B.zero)
    def total(v):return sum(v,zero)
    def det(M):
        out=zero
        for pm in itertools.permutations(range(len(M))):
            v=one
            for i,j in enumerate(pm):v*=M[i][j]
            out+=(-1 if sum(pm[i]>pm[j]for i in range(len(M))for j in range(i+1,len(M)))%2 else 1)*v
        return out
    def columns(x):return[[total(R[k][4*a+b]*x[b]for b in range(4))for a in range(4)]for k in range(6)]
    def colmatrix(ann,x):return[[total(z[k]*total(R[k][4*a+b]*x[b]for b in range(4))for k in range(6))for a in range(4)]for z in ann]
    def primitive_ann(v):
        mu=columns(v);mod=nmod_mat([[sample(c)for c in row]for row in mu],point['p']);rr,rank=mod.transpose().rref();assert rank==3;ix=[next(j for j in range(6)if rr[i,j])for i in range(3)];cols=[0,2,3];A=[[mu[i][j]for j in cols]for i in ix];dd=det(A);ann=[]
        for f in range(6):
            if f in ix:continue
            q=[zero]*6;q[f]=dd
            for j,index in enumerate(ix):M=[r[:]for r in A];M[j]=[mu[f][k]for k in cols];q[index]=-det(M)
            assert all(not total(q[i]*mu[i][j]for i in range(6))for j in range(4));ann.append(q)
        return ann,ix,dd
    def descend(c):
        return[NativeQuadraticFraction(N,u,v)for u,v in zip([c.a.a.a,c.a.a.b,c.a.b.a,c.a.b.b],[c.b.a.a,c.b.a.b,c.b.b.a,c.b.b.b])]
    def ascend(c):return NativeQuadraticFraction(Q,lift_base(E,B,c.a),lift_base(E,B,c.b))
    records=[];planes=[]
    for name,parent in[('up',up),('um',um)]:
        ann,ix,dd=primitive_ann(parent);mat=[[total(z[k]*total(R[k][4*i+a]*parent[i]for i in range(4))for k in range(6))for a in range(4)]for z in ann];equations=[]
        for row in mat:
            flat=[descend(row[j])for j in[0,2,3]]
            for k in range(4):equations.append([flat[j][k]for j in range(3)])
        chosen=None
        for i,j in itertools.combinations(range(len(equations)),2):
            a,b=equations[i],equations[j];d=a[1]*b[2]-a[2]*b[1]
            if d:chosen=i,j,a,b,d;break
        assert chosen;i,j,a,b,d=chosen;c=(-a[0]*b[2]+a[2]*b[0])/d;e=(-a[1]*b[0]+a[0]*b[1])/d;eta=[one,zero,ascend(c),ascend(e)];assert all(not total(x*y for x,y in zip(row,eta))for row in mat)
        print('EXACT_DESCENDED_CANONICAL_NIL_PLANE',name,'seconds',time.monotonic()-start,'degrees',B.max_degrees,'products',B.multiplications,flush=True)
        mat2=colmatrix(ann,eta);chosen=None
        for i,j in itertools.combinations(range(3),2):
            d=mat2[i][2]*mat2[j][3]-mat2[i][3]*mat2[j][2]
            if sample(d):chosen=i,j,d;break
        assert chosen;i,j,d=chosen;avec=[d,zero,-mat2[i][0]*mat2[j][3]+mat2[i][3]*mat2[j][0],-mat2[i][2]*mat2[j][0]+mat2[i][0]*mat2[j][2]];avec,scale=primitive(dict(enumerate(avec)),B);avec=[avec[k]for k in range(4)];assert all(not total(x*y for x,y in zip(row,avec))for row in mat2)
        print('EXACT_SECOND_NIL_PLANE_PRIMITIVE',name,'seconds',time.monotonic()-start,'degrees',B.max_degrees,'products',B.multiplications,flush=True)
        records.append({'name':name,'nil_minor_rows':ix,'nil_rank_minor':encode(dd),'eta':[encode(c)for c in eta],'second_plane_primitive':[encode(c)for c in avec],'second_colon_minor_rows':[i,j]});planes.append((parent,eta,avec,ann))
    for name,(parent,eta,avec,ann),(opposite,oeta,oavec,oann)in zip(['up','um'],planes,planes[::-1]):
        mat=colmatrix(ann,avec);assert all(not total(x*y for x,y in zip(row,v))for row in mat for v in[opposite,oeta]);print('EXACT_DIRECT_FOUR_NIL_PLANE_CYCLE',name,'seconds',time.monotonic()-start,flush=True)
    report={'status':'EXACT_DIAGONAL_H1_DIRECT_FOUR_NIL_PLANE_CYCLE_NO_ALL_DEGREE_AS_CLAIM_YET','seconds':time.monotonic()-start,'records':records,'base_max_degrees':B.max_degrees,'base_products':B.multiplications};(ROOT/'work/first_I_diagonal_h1_direct_nil_planes_report.json').write_text(json.dumps(report,indent=2)+'\n');return B,F,E,Q,up,um,R,W,rho,sample,point,source,P,planes,report


if __name__=='__main__':
    start=time.monotonic()
    try:run()
    except Exception as e:(ROOT/'work/first_I_diagonal_h1_direct_nil_planes_STOP.json').write_text(json.dumps({'status':'DIRECT_NIL_PLANES_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
