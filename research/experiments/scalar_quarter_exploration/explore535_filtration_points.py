exec(open('work/explore533_apolar.py').read().split("if __name__")[0])
x,y=s.symbols('x y');plane_candidates=[]
for ax in range(4):
 J=mat([axis[ax]]);V=null(getideal(J)[2]);others=[j for j in range(4)if j!=ax];vars=[x,y,1];M=s.Matrix([[sum(vars[ell]*sum(int(coordinates[2][4*a+j,b])*int(V[b,c])for b in range(6))for ell,j in enumerate(others))for c in range(V.ncols())]for a in range(4)]);minors=[s.Poly(M[list(rs),:].det(),x,y,modulus=p).as_expr()for rs in combinations(range(4),3)];GB=s.groebner(minors,x,y,modulus=p);print('AX',ax,'GB',list(GB),flush=True);uni=next(q for q in GB if x not in q.free_symbols);print('UNIV_DEGREE',s.degree(uni,y),flush=True)
 polys=[[(ex,int(co)%p)for ex,co in s.Poly(q,x,y,modulus=p).terms()]for q in GB]
 def ev(poly,xx,yy):return sum(co*pow(xx,ex[0],p)*pow(yy,ex[1],p)for ex,co in poly)%p
 unipoly=[(int(ex[0]),int(co)%p)for ex,co in s.Poly(uni,y,modulus=p).terms()]
 for yy in range(p):
  if sum(co*pow(yy,ex,p)for ex,co in unipoly)%p:continue
  for xx in range(p):
   if all(ev(q,xx,yy)==0 for q in polys):
    lin=[0]*4
    for k,co in zip(others,[xx,yy,1]):lin[k]=co
    U=rb(mat([axis[ax],lin]));C,good=colon(J,lin);print('POINT',ax,lin,'COLON',key(C),'LINEAR',good,flush=True);plane_candidates.append(key(U))
Path('work/535_plane_candidates.json').write_text(json.dumps(plane_candidates,indent=2)+'\n')
