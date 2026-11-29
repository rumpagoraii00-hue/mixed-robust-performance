# Mixed robust performance: derivation and certificates

## Concrete model

Use C0(u,v), K(u,v), and D as explicitly specified in PROBLEM.md. Let the plant satisfy

q'' + C0 q' + Kq = w + f.

The controller measures q + eta*n and applies

f(s) = -F(s)(q(s) + eta*n(s)), F(s) = k*p*s/(s+p) D.

Here k in [0,1], p in [1/2,20], eta=2/5, and u,v are constant uncertainties in [-r,r]. Minimize the robust performance norm from (w,n) to (q,f), with required strict norm less than Gamma=4 and internal stability. Maximize r.

The controller contributes two states, so the closed-loop characteristic polynomial is degree six. A state realization uses z'=p(q'-z), f=-kDz when n=0.

The rational transfer matrix is

T = [[M^-1, -eta*M^-1*F],[-F*M^-1, -eta*F*(I-M^-1*F)]],
M = s^2 I+s*C0+K+F.

The high-frequency norm tends to eta*(13/10)*k*p. This limit is a real performance condition, not an arbitrary parameter constraint.

## Computed result and exact proof

Numerical exchange optimization located

k = 0.6063035922303275,
p = 12.687221040553338,
r = 1.1156463327053507.

Three branches bind: two resonance peaks and the high-frequency noise/control-force limit. The two normalized uncertainty/frequency witnesses are approximately

(-0.4039678297, +1, 0.8455160997),
(-0.0313980274, -1, 1.4769628059),

where the first two entries are u/r and v/r and the third is angular frequency.

Exact rational certificates prove the global enclosure

1115/1000 <= R* <= 11159/10000.

The lower controller is k=6063/10000, p=12687/1000. Exact Routh-Hurwitz determinants of the degree-six characteristic polynomial are positive on the full uncertainty square. A single rectangle sufficed. Runtime was 0.58 seconds including derivation and exact coefficients. `stability_certificate.json` records the certificate.

The performance lower proof covers the full uncertainty square and all frequencies, including the infinite-frequency limit, using 191 boxes. Runtime was 1.47 seconds. `performance_certificate.json` records the certificate.

The global upper proof uses only three fixed witnesses and 72 rectangles over [0,1] x [1/2,20]. Runtime was 0.48 seconds including derivation. The finite witnesses are (u,v,t)=(-4507/10000,11159/10000,715/1000) and (-35/1000,-11159/10000,21814/10000), where t=omega^2. The third is the high-frequency limit. `upper_certificate.json` records the certificate.

The formulas and certificate construction share an implementation; they are not independently implemented checks.

## Why finite-frequency witnesses do not suffice

At U=1.1159 and controller (k,p)=(0.6043708919,20), the two finite-frequency candidate witnesses have norms about 3.94602272 and 3.94602255. Both therefore satisfy the bound 4. The high-frequency limit is 6.28545728 and violates it. A full frequency argument is necessary.

Adding the high-frequency witness completes the upper certificate.

Corner checking also misses the binding uncertainty values. At the exact lower controller and r=1.115, the largest finite-frequency corner norm found numerically is about 3.54893, while the interior edge peak is about 3.99789. Corner and grid results here are diagnostic only; the lower bound is supported by exact Bernstein positivity.

## Exact frequency reduction

Put t=omega^2, H=kpD, R=p(K-tI)-t*C0, S=K-tI+p*C0+kpD. Then N=(p+i*omega)M=R+i*omega*S and (p+i*omega)F=i*omega*H.

The dissipation inequality for arbitrary q and physical sensor noise m=eta*n is

Gamma^2(||Mq+Fm||^2+eta^-2||m||^2)-||q||^2-||F(q+m)||^2 > 0.

After multiplying by p^2+t, its Hermitian block matrix has

A=16*N^*N-(p^2+t)I-t*H^2,
B=16*N^*(i*omega*H)-t*H^2,
E=100*(p^2+t)I+15*t*H^2.

E is diagonal and positive. Define Q=det(E)*A-B*adj(E)*B^*. The two polynomial tests are P1=Q11 and P2=det(Q)/det(E). Their positivity is equivalent to positivity of the dissipation matrix. The quotient is an exact polynomial.

At fixed rational controller, the degrees in (t,u,v) are (5,4,2) and (8,8,4), with only 28 and 157 monomials. Use x=t/(1+t) and homogenize each polynomial by its own t degree. For a t^j term of degree-d homogenization, its x-Bernstein coefficient is its coefficient divided by binom(d,j). This includes x=1, the infinite-frequency limit, exactly.

At each fixed finite upper witness, P2 has degree (4,8) in (k,p), with only 29 monomials. The high-frequency test is 16-(169/625)*k^2*p^2. The upper cover has a strictly negative Bernstein test on every leaf, so every possible controller fails the performance requirement at U.
