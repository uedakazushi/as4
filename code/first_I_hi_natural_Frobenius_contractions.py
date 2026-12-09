#!/usr/bin/env python3
"""Probe intrinsic Frobenius contractions for a smaller hi localization.

600s/2GiB;old degree100/40000bit/one million products unchanged.
This is a different bilinear-contraction construction,not a rerun of a
stopped matrix inverse or a larger inventory.
"""
import itertools,json,signal,time
import sympy as sp
from first_I_reflected_regular_points import ROOT
from first_I_hi_nil_parent_primitive_basis import run as primitive
from first_I_hi_native_quotient import encode_field


def run():
    start=time.monotonic();r,data=primitive();signal.alarm(max(1,int(600-(time.monotonic()-start))));B,F,Q,up,um,R,W,internal,pool,evalB,evalF,evalQ=data;one,zero=Q.one,Q.zero;ii=Q(F(B(sp.I)));invT=Q(F(B(1/B.parameters[0])));ell=Q.generator;eta=[one,zero,-one+ii,-ii*(one+ell*invT)/2];etamin=[one,zero,-one+ii,-ii*(one-ell*invT)/2];parents=[[up,eta],[um,etamin]];mats=[];reports=[]
    def total(values):return sum(values,zero)
    def enc(c):return[[encode_field(a)for a in v.values]for v in[c.a,c.b]]
    for side,(v,e)in enumerate([(up,eta),(um,etamin)]):
        ann=internal[side][0];square=[total(R[k][4*a+b]*e[a]*e[b]for a,b in itertools.product(range(4),repeat=2))for k in range(6)];square_in_nil=all(not total(z[k]*square[k]for k in range(6))for z in ann)
        L=[[total(Q(W[4*a+b][4*c+d])*e[c]*v[d]for c,d in itertools.product(range(4),repeat=2))for b in range(4)]for a in range(4)];right=all(not total(row[j]*x[j]for j in range(4))for row in L for x in parents[side]);left=all(not total(x[i]*L[i][j]for i in range(4))for x in parents[1-side]for j in range(4));reports.append({'side':side,'eta_square_in_E_nil':square_in_nil,'natural_contraction_right_kernel_parent':right,'natural_contraction_left_kernel_opposite_parent':left,'actual_bilinear_contraction':[[enc(c)for c in row]for row in L]});mats.append(L);print('HI_NATURAL_FROBENIUS_CONTRACTION',side,square_in_nil,right,left,'seconds',time.monotonic()-start,flush=True)
    if all(x['natural_contraction_right_kernel_parent']and x['natural_contraction_left_kernel_opposite_parent']for x in reports):
        A=[[total(parents[0][i][a]*mats[0][a][b]*parents[1][j][b]for a,b in itertools.product(range(4),repeat=2))for j in range(2)]for i in range(2)];BB=[[total(parents[1][i][a]*mats[1][a][b]*parents[0][j][b]for a,b in itertools.product(range(4),repeat=2))for j in range(2)]for i in range(2)];J=[[zero,-one],[one,zero]]
        def mul(A,B):return[[total(A[i][k]*B[k][j]for k in range(2))for j in range(2)]for i in range(2)]
        phi=mul(mul(mul(J,BB),J),A);tr=phi[0][0]+phi[1][1];norms=[]
        for name,M in[('plus',A),('minus',BB)]:
            d=M[0][0]*M[1][1]-M[0][1]*M[1][0];assert d;n=F.norm(d.norm());assert n;norms.append({'side':name,'determinant':[enc(d)],'scalar_norm':encode_field(n),'norm_expression':str(B.to_sympy(n))})
        r2={'actual_two_pairing_matrices':[[[enc(c)for c in row]for row in M]for M in[A,BB]],'projective_two_step_trace_zero':not tr,'actual_trace':enc(tr),'pairing_determinant_norms':norms};print('HI_NATURAL_TWO_PAIRING_TRACE',not tr,'seconds',time.monotonic()-start,flush=True)
    else:r2=None
    signal.alarm(0);return {'status':'HI_NATURAL_FROBENIUS_CONTRACTION_DISCOVERY','contractions':reports,'projective_pairing_data':r2,'limits':['No smaller closedAS open is adopted by this probe alone.']}


if __name__=='__main__':
    r=run();p=ROOT/'work/first_I_hi_natural_Frobenius_contractions.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
