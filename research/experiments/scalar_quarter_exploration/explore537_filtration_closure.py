exec(open('work/explore533_apolar.py').read().split("if __name__")[0])
spaces=[mat(rows)for rows in json.loads(Path('work/535_plane_candidates.json').read_text())];points={tuple(axis[k]):k for k in range(4)};plane_keys={key(U):j for j,U in enumerate(spaces)};rowsrec=[]
def linekey(v):
 c=next(k for k in v if k);inv=pow(c,-1,p);return tuple(x*inv%p for x in v)
def addplane(U):
 k=key(U)
 if k not in plane_keys:plane_keys[k]=len(spaces);spaces.append(U)
 return plane_keys[k]
def linmul(l):return mat([[sum(l[j]*int(coordinates[2][4*a+j,k])for j in range(4))%p for k in range(6)]for a in range(4)])
for index in range(256):
 if index>=len(spaces):break
 U=spaces[index];u0,u1=key(U);PL=[]
 for t in list(range(p))+[None]:
  l=u1 if t is None else tuple((a+t*b)%p for a,b in zip(u0,u1));_,pivs=rref(linmul(l))
  if len(pivs)!=3:continue
  L=mat([linekey(l)]);AN,good=colon(mat([],4),linekey(l))
  if AN.nrows()!=1 or not good:continue
  l=linekey(l);an=linekey(key(AN)[0]);points.setdefault(l,len(points));points.setdefault(an,len(points));PL.append(l)
 II=getideal(U);Q0=coordinates[2]*null(II[2]);dual=None
 if Q0.ncols()==1:
  Q=mat([[int(Q0[4*a+b,0])for b in range(4)]for a in range(4)]);V=rb(null(Q.transpose()).transpose())
  if V.nrows()==2:dual=addplane(V)
 edges=[]
 for l in PL:
  x=next(row for row in key(U)if rb(mat([l,row])).nrows()==2);C,good=colon(mat([l]),x)
  if good and C.nrows()==2:edges.append((l,addplane(C)))
 rowsrec.append({'dual':dual,'edges':edges,'points':PL});print('STEP',index,'PLANES',len(spaces),'POINTS',len(points),'IN_THIS',len(PL),'EDGES',[(points[l],j)for l,j in edges],'DUAL',dual,flush=True)
closed=set(range(len(rowsrec)))
while True:
 new={j for j in closed if rowsrec[j]['dual']in closed and any(target in closed for _,target in rowsrec[j]['edges'])}
 if new==closed:break
 closed=new
print('CLOSED',sorted(closed),'POINTS',len(points),flush=True)
Path('work/537_closure.json').write_text(json.dumps({'spaces':[key(U)for U in spaces],'points':points and list(points),'records':rowsrec,'closed':sorted(closed)},indent=2)+'\n')
