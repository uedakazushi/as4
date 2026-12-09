"""Finite feasibility of a direct nil-plane orbit;no characteristic-zero claim."""
import itertools,json,time
from flint import nmod_mat
from first_I_diagonal_h1_point_plane_probe import run
from first_I_reflected_regular_points import ROOT

B,F,E,Q,up,um,R,W,rho,sample,point,source,P=run();p=point['p'];R=[[sample(c)for c in row]for row in R];up,um=[[sample(c)for c in row]for row in[up,um]]
def null(A,n):
    A,rank=nmod_mat(A,p).rref();piv=[next(j for j in range(n)if A[i,j])for i in range(rank)];out=[]
    for j in range(n):
        if j in piv:continue
        v=[0]*n;v[j]=1
        for i,k in enumerate(piv):v[k]=-int(A[i,j])%p
        out.append(v)
    return out

def mu(x):return[[sum(R[k][4*a+b]*x[b]for b in range(4))%p for a in range(4)]for k in range(6)]
def col(ann,x):return[[sum(z[k]*sum(R[k][4*a+b]*x[b]for b in range(4))for k in range(6))%p for a in range(4)]for z in ann]
def canon(A):
    v=next(v for v in null(A,4)if v[0]);v=[c*pow(v[0],-1,p)%p for c in v];return v
out=[];data=[]
for name,v in[('up',up),('um',um)]:
    ann=null(list(map(list,zip(*mu(v)))),6);N=[[sum(z[k]*sum(R[k][4*i+a]*v[i]for i in range(4))for k in range(6))%p for a in range(4)]for z in ann];rank=nmod_mat(N,p).rank();record={'nil':name,'same_nil_rank':rank,'same_nil_kernel':null(N,4)}
    if rank==2:
        eta=canon(N);C=col(ann,eta);a=canon(C);record.update(eta=eta,first_colon=null(C,4),second_colon=null(col(ann,a),4));data.append((ann,eta,a))
    out.append(record)
report={'status':'FINITE_NIL_PLANE_ORBIT_GUIDE_ONLY','point':point,'nil_parents':out};print(json.dumps(report,indent=2));(ROOT/'work/first_I_diagonal_h1_finite_nil_plane_cycle.json').write_text(json.dumps(report,indent=2)+'\n')
