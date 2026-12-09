#!/usr/bin/env python3
"""Exact auxiliary-family obstruction to a constant GL9 quadric model.

The universal Euler kernel bounds the orbit-action rank by305. Nonzero
305/307 minors then show TWO generic directions survive modulo the orbit.
This concerns auxiliary commutative quadrics, not AS isomorphism classes.
"""
import json,time
from flint import nmod_mat
from first_I_degree4_rank_syzygies import ROOT,sources,MONS,MI,minor_record

def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_quadric_tangent_obstruction';spec,data=sources(scratch/'raw');k,t,p=8,9,1009;Q=[];derivatives=[[],[]]
    for i in range(15):
        q={};d=[{},{}]
        for row,terms in data[45*i].items():
            m=list(MONS[4][row]);m[0]-=2;assert sum(m)==2;at=MI[2][tuple(m)]
            q[at]=sum(c*pow(k,a,p)*pow(t,b,p)for a,b,c in terms)%p
            d[0][at]=sum(c*a*pow(k,a-1,p)*pow(t,b,p)for a,b,c in terms if a)%p
            d[1][at]=sum(c*b*pow(k,a,p)*pow(t,b-1,p)for a,b,c in terms if b)%p
        Q.append(q)
        for z in range(2):derivatives[z].append(d[z])
    M=nmod_mat(675,306,p)
    for i,q in enumerate(Q):
        for row,c in q.items():
            m=MONS[2][row]
            for a in range(9):
                if m[a]:
                    for b in range(9):
                        mm=list(m);mm[a]-=1;mm[b]+=1;at=45*i+MI[2][tuple(mm)];M[at,9*a+b]=(int(M[at,9*a+b])+m[a]*c)%p
        for j,other in enumerate(Q):
            for row,c in other.items():M[45*i+row,81+15*i+j]=c
    e=nmod_mat(306,1,p)
    for i in range(9):e[9*i+i,0]=1
    for i in range(15):e[81+15*i+i,0]=-2
    assert M*e==nmod_mat(675,1,p)
    A=nmod_mat([row+[derivatives[z][i//45].get(i%45,0)for z in range(2)]for i,row in enumerate(M.tolist())],p)
    orbit=minor_record(M,p);aug=minor_record(A,p);assert orbit['rank']==305 and aug['rank']==307
    result={'status':'TWO_AUXILIARY_PARAMETER_DIRECTIONS_SURVIVE_GENERIC_GL9_ORBIT',
        'source_binary_sha256':spec['fresh_source_sha256'],'point':[k,t,p],
        'universal_orbit_rank_upper305_reason':'Each quadric is homogeneous of degree2; variable Euler action plus generator scaling-2 is a nonzero constant kernel vector.',
        'orbit_minor':orbit,'augmented_two_derivative_minor':aug,
        'consequence':'Over QQ(k,tau), orbit-action rank is305 and rank after both derivatives is307. A parameter-dependent invertible linear variable/generator change cannot trivialize the auxiliary family to constant quadrics on a generic open set.',
        'limits':['Not a classification of AS algebras.','Not the missing14 quartic syzygies or the sharp433 upper bound.']}
    scratch.mkdir(parents=True,exist_ok=True);(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],time.monotonic()-start,flush=True)

if __name__=='__main__':compute()
