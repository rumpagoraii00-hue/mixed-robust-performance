import importlib.util,json,math,time
from pathlib import Path
from fractions import Fraction as F
import sympy as sp
import bernstein as old
k,p=sp.symbols('k p');start=time.time();tests=[]
D=sp.diag(sp.Rational(6,5),-sp.Rational(13,10));H=k*p*D
for u,v,t in [(sp.Rational(-4507,10000),sp.Rational(11159,10000),sp.Rational(715,1000)),(sp.Rational(-35,1000),sp.Rational(-11159,10000),sp.Rational(21814,10000))]:
 C=sp.Matrix([[sp.Rational(7,25)+u*u/5,-sp.Rational(21,50)+sp.Rational(8,25)*u],[sp.Rational(1,4)+sp.Rational(2,5)*v,sp.Rational(27,20)+u*u/10+v/5]])
 K=sp.Matrix([[1+u/4,sp.Rational(9,20)+3*v/10],[-sp.Rational(7,20)+u/5,sp.Rational(9,4)-v/4]])
 R=p*(K-t*sp.eye(2))-t*C;S=K-t*sp.eye(2)+p*C+k*p*D
 Ar=16*(R.T*R+t*S.T*S)-(p*p+t)*sp.eye(2)-t*H*H;Ai=16*(R.T*S-S.T*R)
 Br=16*t*S.T*H-t*H*H;Bi=16*R.T*H
 E=100*(p*p+t)*sp.eye(2)+15*t*H*H;Ee=sp.expand(E[0,0]*E[1,1]);Ei=sp.diag(E[1,1],E[0,0])
 Qr=(Ee*Ar-Br*Ei*Br.T-t*Bi*Ei*Bi.T).applyfunc(sp.expand);Qi=(Ee*Ai-Bi*Ei*Br.T+Br*Ei*Bi.T).applyfunc(sp.expand)
 P2,rem=sp.div(sp.Poly(sp.expand(Qr[0,0]*Qr[1,1]-Qr[0,1]**2-t*Qi[0,1]**2),k,p),sp.Poly(Ee,k,p));assert rem.is_zero
 tests.append(P2.as_expr());print(P2.degree_list(),len(P2.terms()),time.time()-start,flush=True)
tests.append(16-sp.Rational(169,625)*k*k*p*p)
sets=[]
for expr in tests:
 q=sp.Poly(expr,k,p);deg=tuple(map(int,q.degree_list()));table,_=old.bernstein(expr,(k,p),((F(0),F(1)),(F(1,2),F(20))),deg);sets.append((table,deg));print('table',deg,time.time()-start,flush=True)
leaves=[];nodes=0;depthmax=0

def visit(box,sets,depth):
 global nodes,depthmax
 nodes+=1;depthmax=max(depthmax,depth)
 for index,(table,degree) in enumerate(sets):
  if max(table.values())<0:leaves.append((box,index));return
 if depth>50:raise RuntimeError(('uncertified',box))
 axis=depth%2;m=sum(box[axis])/2;halves=[old.split_table(table,degree,axis) for table,degree in sets]
 for side in [0,1]:
  child=list(box);child[axis]=(box[axis][0],m) if side==0 else(m,box[axis][1]);visit(tuple(child),[(halves[i][side],sets[i][1]) for i in range(len(sets))],depth+1)
visit(((F(0),F(1)),(F(1,2),F(20))),sets,0)
print('PASS',len(leaves),depthmax,time.time()-start,flush=True)
Path(__file__).with_name('upper_certificate.json').write_text(json.dumps({'radius':'11159/10000','leaves':[{'box':[list(map(str,pair)) for pair in box],'test':index} for box,index in leaves],'degrees':[list(degree) for table,degree in sets],'seconds':time.time()-start},indent=2))
