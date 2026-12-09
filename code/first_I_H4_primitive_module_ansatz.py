#!/usr/bin/env python3
"""Finite scalar-polynomial ansatz after exact H4 module preconditioning.

Bounds remain4000 unknowns,15000 original rows,five million cells,600 seconds.
Projection and modular ranks are discovery. Acceptance multiplies every
original integer polynomial row in QQ,independently of the projected matrix.
"""
import hashlib,json,math,random,signal,time
from flint import fmpq,fmpz,fmpq_mat,nmod_mat,fmpz_poly
from first_I_reflected_regular_points import ROOT

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_H4_primitive_module_ansatz';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'stage_report.json').exists(),'do not rerun unchanged finite ansatz'
    def expired(a,b):raise TimeoutError('600-second primitive H4 coefficient ansatz')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);path=ROOT/'work/first_I_H4_polynomial_module/primitive_input.json';inp=json.loads(path.read_text());base=[{}for j in range(316)]
    for i,j,dd in inp['entries']:base[j][int(i)]={int(a):int(c)for a,c in dd}
    attempts=[];prime=1000000007
    try:
        for KW,KD in[(4,2),(8,4),(11,7)]:
            assert time.monotonic()-start<450;columns=[];layout=[];rows={};nnz=0
            for j,col in enumerate(base):
                for a in range((KD if j==315 else KW)+1):
                    dd={}
                    for i,poly in col.items():
                        for e,c in poly.items():key=i,e+a;rows.setdefault(key,len(rows));dd[rows[key]]=(-c if j==315 else c)
                    columns.append(dd);layout.append((j,a));nnz+=len(dd)
            nQ=315*(KW+1);nc=len(columns);nr=len(rows);assert nc<=4000 and nr<=15000 and nnz<=5000000
            np=min(nr,nc+256);rng=random.Random(315000+KW);mapping=[[(i,1)]if np==nr else[(h,rng.choice([-1,1]))for h in rng.sample(range(np),2)]for i in range(nr)];projected=[];M=nmod_mat(np,nc,prime)
            for j,col in enumerate(columns):
                dd={}
                for i,c in col.items():
                    for h,sgn in mapping[i]:dd[h]=dd.get(h,0)+sgn*c
                dd={i:c for i,c in dd.items()if c};projected.append(dd)
                for i,c in dd.items():M[i,j]=c%prime
            print('H4_PRIMITIVE_ANSATZ_READY',KW,KD,nr,nc,nnz,'seconds',time.monotonic()-start,flush=True);R,rank=M.rref();piv=[next(j for j in range(nc)if R[i,j])for i in range(rank)];free=[j for j in range(nQ,nc)if j not in piv];summary={'weight_degree':KW,'D_degree':KD,'rows':nr,'columns':nc,'nnz':nnz,'modular_rank':int(rank),'dependent_D_columns':len(free)};attempts.append(summary);print('H4_PRIMITIVE_ANSATZ_RANK',summary,'seconds',time.monotonic()-start,flush=True)
            if not free:continue
            chosen=free[0];BT=nmod_mat([[M[i,j]for i in range(np)]for j in piv],prime);RR,rk=BT.rref();rr=[next(j for j in range(np)if RR[i,j])for i in range(rk)];assert rk==rank;A=fmpq_mat([[projected[j].get(i,0)for j in piv]for i in rr]);B=fmpq_mat([[-projected[chosen].get(i,0)]for i in rr]);print('H4_PRIMITIVE_EXACT_QQ_SOLVE',rank,'seconds',time.monotonic()-start,flush=True);sol=A.solve(B,algorithm='dixon');assert A*sol==B
            xx=[fmpq(0)]*nc
            for h,j in enumerate(piv):xx[j]=sol[h,0]
            xx[chosen]=fmpq(1);den=fmpz(1)
            for c in xx:den=den.lcm(c.denominator)
            assert den.bit_length()<=200000;ix=[fmpz(c.numerator)*(den//c.denominator)for c in xx];res=[fmpz(0)]*nr
            for col,w in zip(columns,ix):
                if w:
                    for i,c in col.items():res[i]+=c*w
            errors=sum(bool(v)for v in res);summary['full_original_QQ_coefficient_errors']=errors;print('H4_PRIMITIVE_ALL_ORIGINAL_COEFFICIENTS',errors,'of',nr,'seconds',time.monotonic()-start,flush=True)
            if errors:continue
            coeff=[{}for j in range(316)]
            for(j,a),w in zip(layout,ix):
                if w:coeff[j][a]=w
            polys=[]
            for dd in coeff:polys.append(fmpz_poly([dd.get(a,0)for a in range(max(dd,default=-1)+1)]))
            D=polys[-1];W=polys[:-1];assert D and D.degree()<=KD
            # Independent multiplication of the original315 sparse polynomial
            # columns,not multiplication of projected/coefficient matrices.
            residual=[fmpz_poly([])for i in range(210)]
            for j,col in enumerate(base):
                for i,dd in col.items():p=fmpz_poly([dd.get(a,0)for a in range(max(dd)+1)]);residual[i]+=(W[j]if j<315 else-D)*p
            assert all(not p for p in residual);assert D,'changed nonselected target row must fail by D';assert time.monotonic()-start<600;signal.alarm(0)
            candidate={'status':'EXACT_PRIMITIVE_H4_GENERIC_POSITIVE_IDENTITY_REQUIRES_SOURCE_ADOPTION','D':list(map(str,D.coeffs())),'weights':[list(map(str,w.coeffs()))for w in W],'input_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'all_original_coefficient_rows_zero':True,'independent_all210_integer_polynomial_rows_zero':True,'actual_changed_target_row_rejected':True,'attempts':attempts};(scratch/'candidate.json').write_text(json.dumps(candidate,indent=2)+'\n');(scratch/'stage_report.json').write_text(json.dumps({'status':candidate['status'],'seconds':time.monotonic()-start,'attempts':attempts},indent=2)+'\n');print(candidate['status'],'seconds',time.monotonic()-start,flush=True);return candidate
        raise RuntimeError('three primitive univariate bounds exhausted without proof')
    except BaseException as e:
        (scratch/'stage_report.json').write_text(json.dumps({'status':'NO_GENERIC_POSITIVE_IDENTITY','error':str(e),'seconds':time.monotonic()-start,'attempts':attempts},indent=2)+'\n');raise

if __name__=='__main__':run()
