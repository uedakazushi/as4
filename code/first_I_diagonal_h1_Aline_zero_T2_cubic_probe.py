"""Exact original cubic dimensions at the remaining infinity T=2 values.

QQ(i,sqrt2) restriction of scalars,192x256 exact rational matrix;
120s/2GiB,coordinate degree100/40000bits,no AS conclusion from equality.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq_mat
from first_I_diagonal_h1_Aline_zero_quadratic_tensors import construct
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from first_I_reflected_regular_points import ROOT


def compute():
    start=time.monotonic();B,F,E,t,tt,n,xi,rho,v,C,W,R,P,old=construct('infinity');signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));KB=Field(sp.Symbol('dummy'));K=NativeQuadraticFunctionField(KB,KB(2));s=K.generator;im=K(KB(sp.I));basis=[K.one,im,s,im*s];reports=[]
    def leaf(c):
        def pol(p):return sum((K(KB(str(a)))*s**int(m[0])for m,a in p.to_dict().items()),K.zero)
        return(pol(c.real)+im*pol(c.imag))/pol(c.den)
    for sign in[1,-1]:
        xr=sign*im*s;cr=im*s
        def evF(c):return leaf(c.a)+xr*leaf(c.b)
        def ev(c):return evF(c.a)+cr*evF(c.b)
        RR=[[ev(c)for c in row]for row in R];PP=ev(P);assert PP
        rows=[]
        for row in RR:
            for a in range(4):
                left=[K.zero]*64;right=[K.zero]*64
                for i,c in enumerate(row):left[16*a+i]=c;right[4*i+a]=c
                rows.extend([left,right])
        def flatten(c):
            out=[]
            for a in[c.a,c.b]:
                assert all(not any(m)for q in[a.real,a.imag,a.den]for m in q.to_dict());den=next(iter(a.den.to_dict().values()));out.extend([sum(a.real.to_dict().values())/den,sum(a.imag.to_dict().values())/den])
            return out
        data=[[z for c in row for z in flatten(b*c)]for row in rows for b in basis];M=fmpq_mat(data);red,rank=M.rref();assert rank%4==0;dim=64-rank//4;report={'kappa':-2*sign,'W':6+12*sign,'QQ_matrix_shape':[M.nrows(),M.ncols()],'QQ_rank':rank,'field_degree':4,'original_cubic_dimension':dim,'Punit':True};reports.append(report);print('EXACT_ALINE_T2_CUBIC',report,'seconds',time.monotonic()-start,flush=True)
    out={'status':'EXACT_ALINE_INFINITY_T2_ORIGINAL_CUBIC_DIMENSIONS','points':reports};(ROOT/'work/first_I_diagonal_h1_Aline_zero_T2_cubic_probe_report.json').write_text(json.dumps(out,indent=2)+'\n');return out


if __name__=='__main__':compute()
