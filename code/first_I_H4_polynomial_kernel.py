#!/usr/bin/env python3
"""Polynomial kernel/content preconditioning before any closed-NF expansion."""
import argparse,hashlib,itertools,json,math,signal,time
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly_ctx,fmpz_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_cyclotomic_closed_point_lift import pivots
from first_I_pencil_boundary_field import SOURCE

def run(kernel_input=None):
    start=time.monotonic();scratch=ROOT/('work/first_I_H4_polynomial_kernel_lowdegree'if kernel_input else'work/first_I_H4_polynomial_kernel');scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'profile.json').exists(),'do not repeat unchanged completed polynomial stage'
    def expired(signum,frame):raise TimeoutError('600-second polynomial-kernel/content stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);geom=archive(SOURCE);qc=fmpq_mpoly_ctx.get(('k','tau','u'));pc=fmpq_mpoly_ctx.get(('k','tau'));k,t=pc.gens();H=fmpq_mpoly(next(r['H']for r in archive('research_inputs/first_I_pencil_gate_points_discovery.json')['records']if r['label']=='H4'),pc);uN=2-8*k;uD=k*((k+1)*t-8*k-4);original=[];normalized=[];contents=[]
    for row in geom['matrix_E6x8']:
        rr=[]
        for text in row:
            f=fmpq_mpoly(text,qc);dd=f.to_dict();f0=pc.from_dict({e[:2]:c for e,c in dd.items()if e[2]==0});f1=pc.from_dict({e[:2]:c for e,c in dd.items()if e[2]==1});rr.append(f0*uD+f1*uN)
        original.append(rr);content=pc.constant(0)
        for f in rr:content=content.gcd(f)
        contents.append(str(content));normalized.append([pc.constant(0)]*8 if not content or not(content%H)else[f//content for f in rr])
    p=Point(548,410);em=nmod_mat([[p.scalar(str(v))for v in row]for row in normalized],p.p);assert em.rank()==3;rows=pivots(em.transpose());cols=pivots(nmod_mat([[em[i,j]for j in range(8)]for i in rows],p.p));free=[j for j in range(8)if j not in cols]
    def det(M):
        if len(M)==1:return M[0][0]
        return sum(((-1)**j*M[0][j]*det([row[:j]+row[j+1:]for row in M[1:]])for j in range(len(M))),pc.constant(0))
    T=[[normalized[i][j]for j in cols]for i in rows];Delta=det(T);N=[[pc.constant(0)for j in range(5)]for i in range(8)]
    for h,variable in enumerate(free):
        N[variable][h]=Delta
        for j,pivot in enumerate(cols):N[pivot][h]=-det([[normalized[row][variable]if c==j else T[i][c]for c in range(3)]for i,row in enumerate(rows)])
    column_contents=[]
    for h in range(5):
        c=pc.constant(0)
        for i in range(8):c=c.gcd(N[i][h])
        assert c;column_contents.append(str(c))
        for i in range(8):N[i][h]//=c
    if kernel_input:
        source_frame=json.loads(Path(kernel_input).read_text());assert source_frame['source_sha256']==hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest();N=[[fmpq_mpoly(c,pc)for c in row]for row in source_frame['kernel_coefficients']]
    for row in original:
        for h in range(5):value=sum((row[i]*N[i][h]for i in range(8)),pc.constant(0));q,r=divmod(value,H);assert not r and q*H==value
    points=[Point(548,410),Point(37,973,1013)]
    for pt in points:
        assert nmod_mat([[pt.scalar(str(v))for v in row]for row in original],pt.p).rank()==3
        assert nmod_mat([[pt.scalar(str(v))for v in row]for row in N],pt.p).rank()==5
    names=('m0','m1')+tuple('s'+str(i)for i in range(6));ad=fmpq_mpoly_ctx.get(names+('k','tau'));wc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(5))+('k','tau'));v=wc.gens()[:5];wk,wt=wc.gens()[-2:]
    def embed(c):return wc.from_dict({(0,)*5+e:a for e,a in c.to_dict().items()})
    images=[sum((embed(c)*x for c,x in zip(row,v)),wc.constant(0))for row in N]
    def normalize(poly,label):
        groups={}
        for e,c in poly.to_dict().items():groups.setdefault(e[:5],{})[e[5:]]=c
        coeff={m:pc.from_dict(dd)for m,dd in groups.items()};content=pc.constant(0)
        for c in coeff.values():content=content.gcd(c)
        assert content;prim={m:c//content for m,c in coeff.items()};assert all(c*content==coeff[m]for m,c in prim.items());r={'label':label,'parameter_content':str(content),'content_values_at_two_witnesses':[pt.scalar(str(content))for pt in points],'monomials':len(prim),'max_parameter_degrees':[max(int(c.degrees()[j])for c in prim.values())for j in range(2)],'coefficients':[[list(map(int,m)),str(c)]for m,c in sorted(prim.items())]};print('POLYNOMIAL_H4_CONTENT',label,r['monomials'],r['max_parameter_degrees'],'unitpoints',r['content_values_at_two_witnesses'],'seconds',time.monotonic()-start,flush=True);return r
    out=[]
    for j in[10,1,3,8,9,13,0]:out.append(normalize(fmpq_mpoly(geom['adapted_quadrics'][j],ad).compose(*(images+[wk,wt])),'Q'+str(j)))
    target=normalize(fmpq_mpoly(geom['adapted_P'],ad).compose(*(images+[wk,wt]))*images[1],'P*m1');assert time.monotonic()-start<600;signal.alarm(0);report={'status':'EXACT_POLYNOMIAL_H4_KERNEL_AND_CONTENTS_NOT_MEMBERSHIP','kernel_coefficients':[[str(c)for c in row]for row in N],'kernel_selected_rows':rows,'kernel_selected_columns':cols,'row_contents':contents,'kernel_column_contents':column_contents,'all30_original_E_times_N_divisible_by_H4':True,'kernel_ranks_at_both_witnesses':5,'H4':str(H),'quadrics':out,'target':target,'source_sha256':hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest()};(scratch/'profile.json').write_text(json.dumps(report,indent=2)+'\n');print('POLYNOMIAL_H4_KERNEL_PROFILE_COMPLETE','seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--kernel-input',type=Path);a=ap.parse_args();run(a.kernel_input)
