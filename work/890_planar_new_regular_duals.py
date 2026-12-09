import sys,json
from pathlib import Path
from itertools import product
import sympy as s
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code');sys.path.insert(0,'work')
from importlib import import_module
model=import_module('830_planar_model').model;t=s.Symbol('t');K=s.QQ_I.frac_field(t);D=model('planar_simple4');C=D['matrix'].subs({v:{0:1,4:1,5:t,17:1}.get(j,0)for j,v in enumerate(D['symbols'])});R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);mu=2*(1-t*t);nu=2*(1+t*t);manual=s.zeros(16,6)
for j,rr in enumerate([{(1,0):1,(0,1):1,(2,2):-mu},{(1,1):1,(0,0):1,(2,2):-nu},{(2,0):1,(0,2):-1,(3,3):-s.I},{(0,3):1,(3,0):s.I},{(1,3):1,(3,1):s.I},{(2,3):1,(3,2):-s.I}]):
 for(a,b),co in rr.items():manual[4*a+b,j]=co
P=s.Matrix([[s.Rational(1,2),1/(2*t),0,0],[s.Rational(1,2),-1/(2*t),0,0],[0,0,1,0],[0,0,0,1]]);actual=(s.kronecker_product(P,P)*R).applyfunc(s.cancel);rows=[4*a+b for a,b in[(1,0),(1,1),(2,0),(0,3),(1,3),(2,3)]];trans=actual[rows,:];assert(actual-manual*trans).applyfunc(s.cancel)==s.zeros(16,6);print('RELATION_CHANGE_DETERMINANT',s.factor(trans.det()),flush=True)
theta=s.diag(1,1,-1,s.I);twist=s.kronecker_product(s.eye(4),theta.inv())*manual;dual=s.zeros(16,10)
rels=[{(0,1):1,(1,0):-1},{(0,2):1,(2,0):-1},{(1,2):1},{(2,1):1},{(0,0):1,(1,1):-1},{(3,3):1,(0,2):1},{(3,0):1,(0,3):1},{(3,1):1,(1,3):1},{(3,2):1,(2,3):1},{(2,2):1,(0,1):-mu,(0,0):-nu}]
for j,rr in enumerate(rels):
 for(a,b),co in rr.items():dual[4*a+b,j]=co
assert(twist.T*dual).applyfunc(s.expand)==s.zeros(6,10);assert DomainMatrix.from_Matrix(dual[:,:9]).convert_to(s.QQ).rank()==9 and all(dual[10,j]==0 for j in range(9))and dual[10,9]==1;assert s.expand(nu+mu)==4 and s.expand(nu-mu)==4*t*t;print('SKEW_CLIFFORD_DUAL_AND_COMPLETE_INTERSECTION_UNITS_PASS',flush=True)
reports=[]
for BB in(0,1):
 D=model('planar_double211');values={1:-s.Rational(1,2),2:s.Rational(1,2),4:1,5:-BB,6:BB,15:1,17:1};CC=D['matrix'].subs({v:values.get(j,0)for j,v in enumerate(D['symbols'])});W=(D['frame']*CC*D['frame'].T).applyfunc(s.expand);words=list(product(range(4),repeat=3));L=s.Matrix([[W[4*a+w[0],4*w[1]+w[2]]for w in words]for a in range(4)]);piv=DomainMatrix.from_Matrix(L).convert_to(s.QQ_I).rref()[1];assert len(piv)==4;det=s.simplify(L[:,list(piv)].det());assert det!=0;reports.append({'B':BB,'left_top_minor_columns':[list(words[j])for j in piv],'left_top_minor_determinant':str(det),'SS_determinant':str(CC[:6,:6].det())})
Path('work/890_planar_new_regular_duals_report.json').write_text(json.dumps({'status':'PASS','simple4_relation_change_det':str(s.factor(trans.det())),'simple4_dual':'Commutative S=QQ[X,Y,C]/(X²-Y²,YC,C²-muXY-nuX²),then skewD withDX=-XD,DY=-YD,DC=-CD,D²=-XC.','CI_units':['nu+mu=4','nu-mu=4t²'],'planar211_top_pairings':reports},indent=2)+'\n');print('PLANAR211_TOP_PAIRINGS_PASS',reports,flush=True)
