import json
import sympy as sp
from pathlib import Path
k,p=sp.Rational(6063,10000),sp.Rational(12687,1000)
u,v,t=sp.symbols('u v t')
C=sp.Matrix([[sp.Rational(7,25)+u*u/5,-sp.Rational(21,50)+sp.Rational(8,25)*u],[sp.Rational(1,4)+sp.Rational(2,5)*v,sp.Rational(27,20)+u*u/10+v/5]])
K=sp.Matrix([[1+u/4,sp.Rational(9,20)+3*v/10],[-sp.Rational(7,20)+u/5,sp.Rational(9,4)-v/4]])
D=sp.diag(sp.Rational(6,5),-sp.Rational(13,10));H=k*p*D
R=p*(K-t*sp.eye(2))-t*C
S=K-t*sp.eye(2)+p*C+k*p*D
Ar=16*(R.T*R+t*S.T*S)-(p*p+t)*sp.eye(2)-t*H*H
Ai=16*(R.T*S-S.T*R)
Br=16*t*S.T*H-t*H*H
Bi=16*R.T*H
E=100*(p*p+t)*sp.eye(2)+15*t*H*H
Ee=sp.expand(E[0,0]*E[1,1]);Ei=sp.diag(E[1,1],E[0,0])
Qr=(Ee*Ar-Br*Ei*Br.T-t*Bi*Ei*Bi.T).applyfunc(sp.expand)
Qi=(Ee*Ai-Bi*Ei*Br.T+Br*Ei*Bi.T).applyfunc(sp.expand)
P1=sp.Poly(Qr[0,0],t,u,v)
P2=sp.div(sp.Poly(sp.expand(Qr[0,0]*Qr[1,1]-Qr[0,1]**2-t*Qi[0,1]**2),t,u,v),sp.Poly(Ee,t,u,v))
assert P2[1].is_zero
P2=P2[0]
for name,pol in [('P1',P1),('P2',P2)]:
 print(name,pol.degree_list(),len(pol.terms()),flush=True)
 Path(__file__).with_name(name+'.json').write_text(json.dumps({'vars':['t','u','v'],'terms':[[list(p),str(c)] for p,c in pol.terms()]}))
