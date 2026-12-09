"""Bounded actual-source F17 Koszul-filtration search for the two new tensors.

120s/point,600s whole,2GiB;5220 projective lines and finite plane/hyperplane
layers in the retained algorithm.No AS/NONAS inference from search failure.
"""
import json,resource,signal,time
from first_I_diagonal_n_zero_T2_new_tensor import construct
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from finite_left_Koszul_filtration_search import search
from finite_quadratic_field_tower import PrimeField
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));F=PrimeField(17);folder=ROOT/'work/first_I_diagonal_n_zero_T2_arithmetic_filtration';folder.mkdir(exist_ok=True);reports=[]
    for epsilon in[1,-1]:
        signal.alarm(120);g,th,s,im,v,C,R,W,P=construct(epsilon);sub=folder/('epsilon'+str(epsilon));sub.mkdir(exist_ok=True)
        def ev(q):
            out=0
            for c in reversed(q.coeffs()):out=(out*10+F.scalar(c))%17
            return out
        WW=[[ev(c)for c in row]for row in W]
        try:basis,NF,mu,checks=apolar(F,WW);filtration=search(F,basis,mu,sub);report={'epsilon':epsilon,'status':filtration['status'],'proper_place':{'p':17,'theta':10,'s':ev(s),'i':ev(im)},'actual_P':ev(P),'actual_original_tensor':WW,'quadraticity_checks':checks,'filtration':filtration}
        except AssertionError as e:report={'epsilon':epsilon,'status':'FINITE_APOLAR_OR_SEARCH_CHECK_FAILED_NO_CHARZERO_CONCLUSION','error':repr(e)}
        reports.append(report);(sub/'report.json').write_text(json.dumps(report,indent=2)+'\n');print('T2_ARITHMETIC_FILTRATION',epsilon,report['status'],'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);out={'status':'BOUNDED_NEW_T2_ARITHMETIC_KOSZUL_FILTRATION_PROPOSALS','records':reports,'seconds':time.monotonic()-start};(folder/'report.json').write_text(json.dumps(out,indent=2)+'\n');return out

if __name__=='__main__':run()
