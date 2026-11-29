import importlib.util,json,time
from pathlib import Path
from fractions import Fraction as F
import sympy as sp
import bernstein as old
s,u,v=sp.symbols('s u v');k=sp.Rational(6063,10000);p=sp.Rational(12687,1000)
C=sp.Matrix([[sp.Rational(7,25)+u*u/5,-sp.Rational(21,50)+sp.Rational(8,25)*u],[sp.Rational(1,4)+sp.Rational(2,5)*v,sp.Rational(27,20)+u*u/10+v/5]])
K=sp.Matrix([[1+u/4,sp.Rational(9,20)+3*v/10],[-sp.Rational(7,20)+u/5,sp.Rational(9,4)-v/4]])
D=sp.diag(sp.Rational(6,5),-sp.Rational(13,10))
N=(s+p)*(s*s*sp.eye(2)+s*C+K)+k*p*s*D
coeff=sp.Poly(sp.expand(N.det()),s).all_coeffs()
H=sp.Matrix(5,5,lambda i,j:coeff[2*j-i+1] if 0<=2*j-i+1<=6 else 0)
start=time.time();tests=[coeff[-1]]
for m in range(1,6):
 q=H[:m,:m].det(method='domain-ge');q=sp.Poly(q,u,v);tests.append(q.as_expr());print(m,q.degree_list(),len(q.terms()),time.time()-start,flush=True)
r=F(1115,1000);sets=[]
for expr in tests:
 q=sp.Poly(expr,u,v);deg=tuple(map(int,q.degree_list()));table,_=old.bernstein(expr,(u,v),((-r,r),(-r,r)),deg);sets.append((table,deg))
leaves=[];nodes=0;depthmax=0
def visit(box,sets,depth):
 global nodes,depthmax
 nodes+=1;depthmax=max(depthmax,depth)
 if all(min(table.values())>0 for table,degree in sets):leaves.append(box);return
 if depth>50:raise RuntimeError(('uncertified',box))
 axis=depth%2;m=sum(box[axis])/2
 halves=[old.split_table(table,degree,axis) for table,degree in sets]
 for side in [0,1]:
  child=list(box);child[axis]=(box[axis][0],m) if side==0 else(m,box[axis][1]);visit(tuple(child),[(halves[i][side],sets[i][1]) for i in range(len(sets))],depth+1)
visit(((-r,r),(-r,r)),sets,0)
print('PASS',len(leaves),depthmax,time.time()-start,flush=True)
Path(__file__).with_name('stability_certificate.json').write_text(json.dumps({'gain':['6063/10000','12687/1000'],'radius':str(r),'leaves':[[list(map(str,pair)) for pair in box] for box in leaves],'degrees':[list(degree) for table,degree in sets],'seconds':time.time()-start},indent=2))
