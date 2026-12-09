#!/usr/bin/env python3
"""Exact first-jet rank along the remaining (9,5) shared pole;300s bound."""
import json,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_three_root_marker_powers import groups,PC

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_second_root_jet_probe';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped jet probe'
    def expired(a,b):raise TimeoutError('300-second exact jet rank stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(300);k,t=PC.gens();Z=PC.constant(0);X=[Z,Z,-4*k,k,-2*k*k,-k*k,-k*k,k+1];ad=fmpq_mpoly_ctx.get(('m0','m1')+tuple('s'+str(i)for i in range(6))+('k','tau'));G=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');atlas=archive('research_inputs/first_I_two_marker_identity_atlas_discovery.json.gz');H=fmpq_mpoly(next(p['old_factor']for p in atlas['records'][1]['pairs']if p.get('common_curve_factor')and fmpq_mpoly(p['old_factor'],PC).degrees()==(9,5)),PC);wc=fmpq_mpoly_ctx.get(('v0','v1','v2','k','tau'));F=[]
    for text in archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')['records'][1]['kernel_images']:
        dd=groups(fmpq_mpoly(text,wc),3);F.append([dd.get(tuple(int(i==j)for i in range(3)),Z)for j in range(3)])
    matrix=[];rawrows=[];contents=[]
    for text in G['adapted_quadrics']+[G['adapted_P']]:
        q=groups(fmpq_mpoly(text,ad),8);grad=[]
        for j in range(8):
            value=Z
            for m,c in q.items():
                if not m[j]:continue
                term=m[j]*c
                for i,e in enumerate(m):term*=X[i]**(e-int(i==j))
                value+=term
            grad.append(value)
        row=[sum((c*F[j][h]for j,c in enumerate(grad)),Z)for h in range(3)];rawrows.append(row);g=Z
        for c in row:g=g.gcd(c)
        if not g or not g%H:matrix.append([Z]*3);contents.append(str(g));continue
        matrix.append([c//g for c in row]);contents.append(str(g))
    pivot=min((len(p),i,j)for i,row in enumerate(matrix[:15])for j,p in enumerate(row)if p%H);_,pi,pj=pivot;a=matrix[pi][pj];checks=[]
    for i,row in enumerate(matrix):
        for j,p in enumerate(row):
            value=p*a-row[pj]*matrix[pi][j];q,r=divmod(value,H);assert not r,('first jet rank exceeds one on H',i,j)
            checks.append({'row':i,'column':j,'all_coefficients_H_divisible':True})
    assert not a%H==0
    report={'status':'EXACT_SECOND_ROOT_JACOBIAN_WITH_P_RANK_AT_MOST_ONE_MOD_C95','H':str(H),'X':list(map(str,X)),'pivot':[pi,pj],'normalized_pivot':str(a),'row_contents':contents,'normalized_jacobian_times_old_kernel':[[str(p)for p in row]for row in matrix],'all48_H_divisibilities':checks,'P_restricted_gradient_identically_zero':not any(rawrows[-1]),'seconds':time.monotonic()-start};signal.alarm(0);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'P_grad_zero',report['P_restricted_gradient_identically_zero'],'seconds',time.monotonic()-start,flush=True);return report
if __name__=='__main__':run()
