#!/usr/bin/env python3
"""Positive generic four-plane colon cycle without a six-point scheme.

600s/2GiB,old degree100/40000bit/one million product gates unchanged.
The only new division algorithm is bounded interpolation followed by exact
original products;the stopped native inverses and inventories are unchanged.
"""
import itertools,json,resource,signal,time
import sympy as sp
from first_I_reflected_regular_points import ROOT
from first_I_hi_S_chart_nil_parent_primitive import run as primitive
from bounded_modular_quartic_division import divide
from first_I_hi_native_quotient import encode_field


def run():
    start=time.monotonic();report,data=primitive();signal.alarm(max(1,int(600-(time.monotonic()-start))));B,F,Q,up,um,R,W,internal,pool,evalB,evalF,evalQ=data;one,zero=Q.one,Q.zero;ii=Q(F(B(sp.I)));T=B.parameters[0];ell=Q.generator;it=Q(F(B(1/T)));eta=[one,zero,-one+ii,-ii*(one+ell*it)/2];etamin=[one,zero,-one+ii,-ii*(one-ell*it)/2];planes=[];records=[]
    def total(values):return sum(values,zero)
    def colmatrix(ann,x):return[[total(z[k]*total(R[k][4*a+b]*x[b]for b in range(4))for k in range(6))for a in range(4)]for z in ann]
    def kernel_vector(N):
        chosen=None
        for i,j in itertools.combinations(range(3),2):
            d=N[i][2]*N[j][3]-N[i][3]*N[j][2]
            if d:chosen=i,j,d;break
        assert chosen;i,j,d=chosen;v=[d,zero,-N[i][0]*N[j][3]+N[i][3]*N[j][0],-N[i][2]*N[j][0]+N[i][0]*N[j][2]];assert all(not total(a*b for a,b in zip(row,v))for row in N)
        values,meta=divide(Q,v[0],[v[2],v[3]]);return[one,zero]+values,(i,j,d),meta
    enc=lambda c:[[encode_field(a)for a in v.values]for v in[c.a,c.b]]
    for name,parent,x,(ann,N,oldeta)in zip(['up','um'],[up,um],[eta,etamin],internal):
        assert all(oldeta[0]*a==b for a,b in zip(x,oldeta))
        M=colmatrix(ann,x);assert all(not total(a*b for a,b in zip(row,parent))for row in M)
        second,minor,meta=kernel_vector(M);planes.append((parent,x,second,ann));records.append({'nil':name,'canonical_plane_generator':[enc(c)for c in x],'second_plane_generator':[enc(c)for c in second],'colon_rank2_minor_rows':minor[:2],'colon_rank2_minor':enc(minor[2]),'division_positive_replay':meta});print('HI_CANONICAL_PLANE_FIRST_COLON',name,'products',F.multiplications,'seconds',time.monotonic()-start,flush=True)
    # Two canonical right-preimage planes and the two positive colon kernels.
    pu,eu,au,annu=planes[0];pm,em,am,annm=planes[1]
    for name,ann,x,target in[('up_second_to_um_canonical',annu,au,[pm,em]),('um_second_to_up_canonical',annm,am,[pu,eu])]:
        N=colmatrix(ann,x);assert all(not total(a*b for a,b in zip(row,v))for row in N for v in target),name
        minor=next((N[i][a]*N[j][b]-N[i][b]*N[j][a]for i,j in itertools.combinations(range(3),2)for a,b in itertools.combinations(range(4),2)if N[i][a]*N[j][b]-N[i][b]*N[j][a]),None);assert minor
        print('HI_CANONICAL_FOUR_PLANE_CYCLE_POSITIVE',name,'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);return {'status':'HI_S_CHART_FOUR_NIL_PARENT_PLANES_POSITIVE_DEGREE1_COLON_CYCLE','records':records,'all_four_full_original_degree1_kernel_products_zero':True,'limits':['Full graded ideal dimensions and all-degree colons still need verification.','No new AS open is asserted by this degree1 cycle alone.']},(B,F,Q,up,um,R,W,planes,pool,evalB,evalF,evalQ)


if __name__=='__main__':
    r,data=run();p=ROOT/'work/first_I_hi_S_chart_canonical_plane_orbit.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
