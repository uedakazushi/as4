"""Finite feasibility only: saturated affine point scheme in the new nil plane."""
import itertools,json,time,signal
import sympy as sp
from flint import nmod_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h1_point_plane_probe import run as plane


def run():
    start=time.monotonic();data=plane();B,F,E,Q,up,um,R,W,rho,sample,point,source,P=data;p=point['p'];C=nmod_mpoly_ctx.get(('X','Y'),p);X,Y=C.gens();zero=C.constant(0);v=[C.constant(1),X,Y,C.constant(sample(rho))];M=[[sum((sample(R[j][4*i+k])*v[k]for k in range(4)),zero)for j in range(6)]for i in range(4)];polys=[]
    for cols in itertools.combinations(range(6),4):
        value=zero
        for pm in itertools.permutations(range(4)):
            term=C.constant(p-1 if sum(pm[i]>pm[j]for i in range(4)for j in range(i+1,4))%2 else 1)
            for i,j in enumerate(pm):term*=M[i][cols[j]]
            value+=term
        polys.append(value)
    x,y=sp.symbols('X Y');inputs=[sum(int(c)*x**m[0]*y**m[1]for m,c in q.to_dict().items())for q in polys];signal.alarm(120);G=sp.groebner(inputs,x,y,modulus=p);r={'status':'FINITE_POINT_PLANE_GROEBNER_FEASIBILITY_ONLY_NO_CHAR0_INFERENCE','proper_point':point,'rho_residue':sample(rho),'basis':[str(q.as_expr())for q in G.polys]};(ROOT/'work/first_I_diagonal_h1_finite_point_plane_GB.json').write_text(json.dumps(r,indent=2)+'\n');print('FINITE_DIAGONAL_POINT_PLANE_GB',r['basis'],'seconds',time.monotonic()-start,flush=True)


if __name__=='__main__':run()
