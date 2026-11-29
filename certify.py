import importlib.util,json,itertools,math,time
from pathlib import Path
from fractions import Fraction as F
import sympy as sp
import bernstein as old
u,v=sp.symbols('u v');start=time.time();r=F(1115,1000)
sets=[]
for name in ['P1','P2']:
 data=json.loads(Path(__file__).with_name(name+'.json').read_text())
 deg=tuple(max(p[j] for p,c in data['terms']) for j in range(3));degree=(deg[1],deg[2],deg[0])
 table={}
 for j in range(deg[0]+1):
  expr=sum(sp.Rational(c)*u**p[1]*v**p[2] for p,c in data['terms'] if p[0]==j)
  subt,_=old.bernstein(expr,(u,v),((-r,r),(-r,r)),degree[:2])
  for (a,b),val in subt.items():table[(a,b,j)]=val/F(math.comb(deg[0],j))
 sets.append((table,degree))
 print(name,degree,min(map(float,table.values())),time.time()-start,flush=True)
leaves=[];nodes=0;worstdepth=0

def visit(box,sets,depth):
 global nodes,worstdepth
 nodes+=1;worstdepth=max(worstdepth,depth)
 if all(min(table.values())>0 for table,degree in sets):
  leaves.append(box);return
 if depth>50:raise RuntimeError(('uncertified',box))
 axis=depth%3
 midpoint=sum(box[axis])/2
 boxes=[]
 for side in [0,1]:
  child=list(box);child[axis]=(box[axis][0],midpoint) if side==0 else(midpoint,box[axis][1]);boxes.append(tuple(child))
 halves=[old.split_table(table,degree,axis) for table,degree in sets]
 for side in [0,1]:visit(boxes[side],[(halves[i][side],sets[i][1]) for i in range(len(sets))],depth+1)
 if nodes%1000==0:print('nodes',nodes,'leaves',len(leaves),'seconds',time.time()-start,flush=True)
visit(((-r,r),(-r,r),(F(0),F(1))),sets,0)
print('PASS',len(leaves),worstdepth,time.time()-start,flush=True)
Path(__file__).with_name('performance_certificate.json').write_text(json.dumps({'gain':['6063/10000','12687/1000'],'radius':str(r),'gamma':'4','eta':'2/5','leaves':[[list(map(str,pair)) for pair in box] for box in leaves],'degrees':[list(degree) for table,degree in sets],'seconds':time.time()-start},indent=2))
