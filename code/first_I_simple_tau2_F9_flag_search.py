#!/usr/bin/env python3
"""128 declared F9 bases adapted to the two symmetric base points.

Six orders per base,120s/2GiB. Failure is only a finite search result.
"""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_simple_tau2_F9_seed import F9,pbw


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_F9_flags';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();seed=json.loads((ROOT/'work/first_I_simple_tau2_F9_seed/report.json').read_text());R=seed['actual_relations'];F=F9();state=0xA54;records=[];found=None
    def random():
        nonlocal state
        state=(1664525*state+1013904223)%2**32;return state%9
    for trial in range(128):
        sign=1 if trial%2==0 else -1;ii=3 if sign==1 else F.neg(3);E=[0,1,F.add(2,ii),0];other=[0,1,F.sub(2,ii),0];base=[[1,0,0,0],[0,0,0,1],other]
        L=[[random()for j in range(3)]for i in range(3)];shear=[random()for j in range(3)];M=[[0]*4 for i in range(4)]
        for i in range(4):
            M[i][3]=E[i]
            for j in range(3):
                value=F.mul(E[i],shear[j])
                for k in range(3):value=F.add(value,F.mul(base[k][i],L[k][j]))
                M[i][j]=value
        if F.rref(M)[1]<4:records.append({'trial':trial,'singular':True});continue
        for order in itertools.permutations(range(3)):
            q=pbw(F,R,M,order+(3,))
            if q is not None:found={'trial':trial,**q};break
        records.append({'trial':trial,'singular':False,'positive_PBW':found is not None})
        if found is not None:break
    report={'status':'FINITE_F9_ADAPTED_FLAG_SEARCH_DISCOVERY','trials':records,'PBW':found,'seconds':time.monotonic()-begin,'limits':['No NON-AS conclusion from a finite negative search.','A positive seed still requires a flat quadratic-dual lifting proof.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'trials',len(records),'PBW',found is not None,'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
