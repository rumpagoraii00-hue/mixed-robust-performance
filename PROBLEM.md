# Robust performance with a filtered controller

Consider $q''+C_0(u,v)q'+K(u,v)q=w+f$, where

$$C_0=\begin{pmatrix}7/25+u^2/5&-21/50+8u/25\\1/4+2v/5&27/20+u^2/10+v/5\end{pmatrix},$$

$$K=\begin{pmatrix}1+u/4&9/20+3v/10\\-7/20+u/5&9/4-v/4\end{pmatrix},\qquad D=\operatorname{diag}(6/5,-13/10).$$

The controller measures $q+\eta n$ and applies $f(s)=-F(s)(q(s)+\eta n(s))$, with $F(s)=kpsD/(s+p)$ and $\eta=2/5$. Choose $k\in[0,1]$ and $p\in[1/2,20]$. The uncertainties $u,v$ are constant and independently range over $[-r,r]$.

Maximize the radius $r$ for which the closed loop is internally stable and its transfer matrix from $(w,n)$ to $(q,f)$ has strict $H_\infty$ norm below $4$ for every allowed uncertainty. Denote the supremal radius by $R^*$. Provide a globally valid enclosure and a feasible lower controller.

The high-frequency limit is part of the performance requirement. The uncertainty is fixed in time; arbitrary switching is not part of this model.
