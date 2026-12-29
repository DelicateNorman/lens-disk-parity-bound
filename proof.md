# Maximal source disks and both lens parities

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

For [PC-91004](https://github.com/OpenRSI-Foundation/physics-commons/issues/8983), take a single thin lens with $n\ge2$ distinct poles $a_j$ and positive masses $b_j$ of sum one. Its source map in Einstein units is
$$
 f(z)=z-\overline{r(z)},\qquad r(z)=\sum_{j=1}^n\frac{b_j}{z-a_j}.
$$
An image of $w$ is a solution of $f(z)=w$ off the poles. Its parity is the sign of the real Jacobian determinant. An image is regular if this determinant is nonzero. Let $R_n$ be the supremum of radii for which one such lens gives $5n-5$ images, all regular, for every source in the closed disk centered at zero. The empty supremum is set to zero.

**Theorem.** Independently of how the masses and their locations vary with $n$,
$$
 C_*=\limsup_{n\to\infty}\sqrt n\,R_n < 0.29924 .
$$

This improves the upper bound $0.432$ of [Yohtaro Soga, #9791](https://github.com/OpenRSI-Foundation/physics-commons/issues/9791). The lower bound $6/(25\sqrt{11})$ in [Yue Ma, #12438](https://github.com/OpenRSI-Foundation/physics-commons/issues/12438) concerns a construction. We leave the lower bound and the sharp constant open to further improvement.

We use the coincidence set from [our proposal, Sections 1–4](https://github.com/DelicateNorman/maximal-lens-disks/blob/96e0546ff0f12e88aed922b3e943d77d20804354/proof.tex) and the combination of two area formulas with a divergence estimate from [Soga, Sections 2–6](https://github.com/gawakkyu0603-bit/physics/blob/6d3b4502d8d24b3c5d2e46a3ef152ec5e01e7de5/OpenRSI-Physics/physics-commons-pc91004/solution.md).

The change is to allow a substantial field on the critical curves. This requires paying for the derivative in the negative-parity region. A reciprocal function of the shear there keeps the cost integrable. On the positive side, only the part above the critical value needs to decrease with source radius outside the disk. This separates the two terms of the exterior estimate. We also obtain a bound for disks with variable image counts and for prescribed limiting mass measures.

\newpage

# 1. Source and derivative weights

Use planar area $dA$ and put
$$
 g=|r'|,\qquad x=g^2,\qquad J_+=(1-x)_+ .
$$
The real derivative of $f$ is the symmetric map $v\mapsto v-\overline{r'v}$ with eigenvalues $1\pm g$. Write $P(w)$ for the number of positive images. For a regular source the signed count is $1-n$. Indeed the map $f-w$ has winding one on a sufficiently large circle and also one on a small counterclockwise circle around each pole. Subtract the inner windings to get the degree. The maximal regular count thus gives $P(w)=2n-2$.

Fix a disk radius $R>0$ and write $s=|f|/R$. We construct a bounded nonnegative source weight $\Lambda$ supported on $[0,1]$, a nonnegative integrable function $m$ on $[0,\infty)$, and a locally Lipschitz vector field $V$ with $|V|\le c_0R$ for an absolute $c_0$. The main estimate will be
$$
 J_+\Lambda(s^2)\ \le\ 1+\operatorname{div}V+R^2m(x)|r''|^2
 \qquad\text{almost everywhere}.                                    \tag{1}
$$
The corresponding means are $L=\int_0^1\Lambda(t)\,dt$ and $M=\int_0^\infty m(x)\,dx$. With
$$
 \delta_n=\frac{\int_{|w|\le R}\Lambda(|w|^2/R^2)\,P(w)\,dA(w)}
                      {n\pi R^2 L},
$$
the two area formulas give
$$
 \int J_+\Lambda(s^2)\,dA=n\pi R^2 L\delta_n,\qquad
 \int m(x)|r''|^2\,dA=2n\pi M .                                    \tag{2}
$$
The first counts positive sheets of $f$. The second counts all sheets of $r'$, a rational function of degree $2n$ by its double poles and regular point at infinity. In its target plane the area of a radial interval in squared radius is $\pi$ times its length. Both formulas follow by exhaustion away from the poles, with critical values irrelevant. In the maximal case $\delta_n=2-2/n$.

\newpage

# 2. A field across the critical curves

Fix the rational numbers
$$
 \rho=\frac{42}{25},\quad C=\frac12,\quad D=\frac{16}{5},\quad E=\frac{103}{200},
 \quad T=\frac35,\quad S=\rho-T,\quad b=\frac54,\quad k=\frac{47}{100}.
$$
For $0\le u\le1$ let $H(u)=u(C+Du-Eu^2)$. Set
$$
 h(x)=\begin{cases}
 \rho+H(1-x),&x\le1,\\
 y(T+Sy),\quad y=1/\sqrt x,&x\ge1.
 \end{cases}
$$
Both pieces give $\rho$ at $x=1$. Use $\Lambda(t)=1+2h(0)-bt-kt^2$ on $[0,1]$ and zero above it. This is nonnegative and $L=5969/600$.

In the direction $e=f/|f|$ take $V=R F(x,s)e$, with $V=0$ at zeros and poles, where
$$
 F(x,s)=\begin{cases}
 s h(x),&s\le1,\\
 \rho+H(1-x)s^{-1/4},&s>1,\ x\le1,\\
 h(x),&s>1,\ x\ge1.
 \end{cases}
$$
Thus $c_0=h(0)$ suffices. Away from the poles these formulas give a locally Lipschitz field by continuity at the interfaces and $V=h(x)f$ near zeros. At a pole a distance $d$ away, $s$ has order $d^{-1}$, $y=O(d^2)$, $|\nabla y|=O(d)$ and $|\nabla e|=O(d^{-1})$. The extension by zero is locally Lipschitz there as well. Each interface $x=1$ or $s=1$ and the zero set of $f$ have area zero, by clearing denominators in nontrivial real polynomial equations.

With $x$ fixed the derivative of the field in source coordinates has radial and tangential eigenvalues $F_s$ and $F/s$. Write $D_0$ for its trace after multiplication by $Df$. The other part of the divergence is $R F_x e\cdot\nabla x$, bounded below by $-2R g|F_x||r''|$. Completing the square shows that (1) follows from
$$
 1+D_0-J_+\Lambda(s^2)\ \ge\ x F_x^2/m(x).                       \tag{3}
$$
We can ignore the finitely many points where $r'=0$.

\newpage

# 3. Cost on the positive side

Suppose $g<1$ and put $u=1-x$. Inside the source disk $D_0=2h(x)$, since $\operatorname{tr}Df=2$. For $t=s^2>0$ the left side of (3) divided by $t$ is
$$
 A/t+bu+ku t,\qquad A=x[1+2\rho-2u(D-E(1+u))].
$$
In particular $A\ge0$ since $u(D-E(1+u))$ is increasing and $1+2\rho>2(D-2E)$. The infimum over $0<t\le1$ equals
$$
 D_1=bu+\begin{cases}
 A+ku,& A\ge ku,\\
 2\sqrt{Aku},& A<ku .
 \end{cases}
$$
Here $F_x^2=t H'(u)^2$.

Outside the disk the radial derivative is nonpositive, and the tangential derivative is positive. For the radial entry use the upper bound $1+g$ on directional derivatives of $f$ along the same direction. For the tangential entry use the lower bound $1-g$. This gives
$$
 D_0\ge -\tfrac14 (1+g)H(u)s^{-5/4}+(1-g)(\rho+H(u)s^{-1/4})/s .
$$
Now $F_x^2=s^{-1/2}H'(u)^2$. Divide $1+D_0$ by $s^{-1/2}$, put $v=s^{1/4}$, and take the infimum of the resulting lower bound to get
$$
 D_2=\inf_{v\ge1}\left(v^2+\frac{\rho(1-g)}{v^2}
                    +\frac{(3-5g)H(u)}{4v^3}\right).
$$
Section 5 certifies both denominators are positive, including the endpoints of the closed $g$ interval. Thus for $0\le x<1$ we may take
$$
 m(x)=\frac{x H'(1-x)^2}{\min(D_1,D_2)} .                       \tag{4}
$$
This uses one multiplier for both source ranges. In particular the cost in (2) only requires counting the preimages under $r'$ once.

\newpage

# 4. Cost on the negative side

Suppose $g>1$. Here $J_+=0$. Inside the source disk $1+D_0=1+2h(x)\ge1$ and $F_x^2\le h'(x)^2$. Outside the source disk the radial derivative vanishes and
$$
 1+D_0\ge1-(g-1)h(x)/s\ge1-(g-1)h(x),\qquad F_x=h'(x).
$$
This last lower bound is
$$
 d(y)=1-(1-y)(T+Sy),\qquad y=1/g .
$$
Its minimum on $[0,1]$ is $1-T-(S-T)^2/(4S)>0$. Thus we take
$$
 m(x)=\frac{x h'(x)^2}{1-(g-1)h(x)},\qquad x\ge1 .              \tag{5}
$$
The value chosen at $x=1$ does not affect the argument. In particular (4) and (5) need not agree at that point. Continuity of the field itself ensures that no line distribution occurs in (1).

The negative side has infinite area in the target of $r'$. Nevertheless the substitution $x=y^{-2}$, giving $h'(x)=-y^3(T+2Sy)/2$, yields the finite integral
$$
 M_-=\int_1^\infty m(x)\,dx
    =\int_0^1\frac{y(T+2Sy)^2}{2d(y)}\,dy .                    \tag{6}
$$
This change of variable also removes the unbounded interval from the numerical certificate. Write $M_+=\int_0^1 m(x)\,dx$, so $M=M_++M_-$.

The reciprocal decay at poles and the vanishing radial derivative outside the source disk both matter here. A constant field amplitude throughout the negative side would let the lower bound $1-(g-1)h$ turn negative for $g$ large.

\newpage

# 5. Finite certificate

The accompanying [verify.py](verify.py) uses rational arithmetic. Divide each of the $g$ and $y$ intervals into $N=4096$ equal parts. Write $\ell=i/N$, $p=(i+1)/N$, $U=1-\ell^2$, $u_0=1-p^2$. Use $Q=2^{30}$.

On the $g$ interval, set $a=\ell^2[1+2\rho-2U(D-E(1+U))]$. Bound $D_1$ below by replacing $A,u$ by $a,u_0$ in the infimum, by monotonicity in both. In the radical branch replace $2\sqrt{aku_0}$ by $\lfloor Q\sqrt{4aku_0}\rfloor/Q$. The integer square root of the floor of the radicand scaled by $Q^2$ gives the required integer.

For $D_2$ take $B=\rho(1-p)$ and $z=(3-5p)/4$. Use $Z=zH(u_0)$ if $z\ge0$, and $Z=zH(U)$ otherwise. These coefficients bound the two variable terms from below since $H$ is increasing and nonnegative. Minimize
$$
 v^2+B/v^2+Z/v^3,\qquad v\ge1.
$$
The derivative has sign $2v^5-2Bv-3Z$, strictly increasing as a polynomial on $[1,\infty)$ since $B<5$. The certificate checks positivity at 2. If nonnegative at 1, take the value at 1. Otherwise bisect $[1,2]$ fifteen times to enclose the root in $[l,h]$. A lower bound is $l^2+B/h^2+Z/h^3$ for $Z\ge0$, replacing the last denominator by $l^3$ for $Z<0$.

Let $D_*$ be the smaller certified denominator. Check $D_*>0$. Round $p^2 H'(U)^2/D_*$ upwards to a multiple of $1/Q$, using that $H'$ is positive and increasing. Multiply by $p^2-\ell^2$ for the integral in $x$. For (6) check $1-(1-\ell)(T+Sp)>0$, use it below $d$, and evaluate the numerator at $p$. Round this upper bound on the integrand up with the same grid, and multiply by $1/N$. Summing gives
$$
 M_+\le\frac{47948220807605883}{18014398509481984},\qquad
 M_-\le\frac{3744183712347}{2199023255552}.
$$
Denote by $\widehat M$ the sum of the two right sides. Rational comparison gives
$$
 L-\widehat M>\frac{1}{2(0.29924)^2}>\frac{50}{9}.                \tag{7}
$$


\newpage

# 6. Localization for varying lenses

We include the argument from Sections 3–4 of our proposal and Section 3 of Soga in a form that retains the limiting mass in the bound. Let the lens and $R>0$ vary with $n\to\infty$. Assume $\liminf\delta_n>0$. Set $\Omega_n=\{|f|\le R\}$, $\mu_n=\sum b_j\delta_{a_j}$ and $T\nu(z)=\int (z-a)^{-1}\,d\nu(a)$, with $T$ here denoting an operator. For a set $D'$ of finite area and a finite positive measure,
$$
 \int_{D'}|T\nu|\,dA\le 2\sqrt{\pi |D'|}\,\nu(\mathbb C).
$$
Indeed the integral of each absolute kernel is largest on a disk of that area about its pole. Thus $|\Omega_n\cap\{|z|>K\}|\le4\pi/(K-R)^2$ when $K>R$ since $r=T\mu_n$ and $\Omega_n$ is compact by properness. Using $K=2R$ and (2),
$$
 n\pi R^2 L\delta_n\le\|\Lambda\|_\infty(4\pi R^2+4\pi/R^2).
$$
It follows that $R\to0$. Then $K=2$ gives a uniform area bound, so $nR^2$ is bounded as well.

Pass to a subsequence converging vaguely in the mass measures, with limit $\mu$ of total mass at most one, using compactness on the one-point compactification. On bounded disks $T\mu_n\to T\mu$ in $L^1$. Indeed cut off the kernel continuously inside distance $2\epsilon$ from its singularity, giving error at most $4\pi\epsilon$ in $L^1$. The remaining kernel is bounded, continuous in the pole and vanishes at infinity, so dominated convergence applies.

Put $\mathcal E=\{z:T\mu(z)=\bar z\}$ up to null sets. On each fixed disk the area of $\Omega_n$ where $|T\mu-\bar z|>\epsilon$ tends to zero. First let $\epsilon$ decrease to zero, then increase the disk using the uniform tail bound. This gives
$$
 |\Omega_n\setminus\mathcal E|\to0 .                                \tag{8}
$$
We now recall why $|\mathcal E|=\pi\mu_{\rm ac}(\mathcal E)$, where the subscript denotes the absolutely continuous part with respect to area.

\newpage

## Density on the coincidence set

At almost every $z_0\in\mathcal E$, this set has density one and $\mu(B(z_0,t))/(\pi t^2)$ tends to a finite density $d$. Work on $|\xi|<t$ in the coordinate $\xi=z-z_0$. The mass within $2t$ is $O(t^2)$, so its transform has $L^1$ norm $O(t^3)$ on this disk and $o(t^3)$ on the exceptional part off $\mathcal E$, by the area estimate above.

The remaining transform has the form $A_t+B_t\xi+O(t)$ uniformly. The remainder is bounded by
$$
 2t^2\int_{|a-z_0|>2t}|a-z_0|^{-3}\,d\mu(a)=O(t)
$$
using dyadic annuli and quadratic growth at $z_0$. On the part in $\mathcal E$, the affine difference $A_t+B_t\xi-\overline{z_0+\xi}$ has $L^1$ norm $O(t^3)$ by the near-mass bound. Its supremum over the whole disk is $O(t)$ by equivalence of norms on real affine functions after rescaling to the unit disk. The omitted area there is $o(1)$ and costs at most $o(1)$ times that supremum, which can be absorbed. Thus the $L^1$ error of the entire transform from $\overline{z_0+\xi}$ is $o(t^3)$, since all the error lies in the exceptional part.

It follows that
$$
 \int_{|\xi|<t}\xi\,T\mu(z_0+\xi)\,dA(\xi)=\pi t^4/2+o(t^4).
$$
On a circle of radius $v$, the average of $\xi/(\xi+z_0-a)$ equals one for $v>|a-z_0|$ and zero for $v<|a-z_0|$ by geometric expansion. Hence the same integral equals
$$
 2\pi\int_0^t v\,\mu(B(z_0,v))\,dv=\pi^2d\,t^4/2+o(t^4).
$$
Fubini is valid by the kernel estimate in Section 6. This proves $d=1/\pi$ almost everywhere in $\mathcal E$, giving the asserted equality and $|\mathcal E|\le\pi$.

\newpage

# 7. Taking the limit

Fix $\epsilon>0$ and take a compact subset of $\mathcal E$ missing area less than $\epsilon$. Choose a smooth compactly supported cutoff $\eta$ equal to one on that compact set, valued in $[0,1]$, with support in a bounded open set of area at most $\pi\mu_{\rm ac}(\mathcal E)+\epsilon$. This cutoff is fixed along the subsequence. Multiply (1) by $\eta$ and integrate by parts. By (8) and $J_+\le1$, the loss on the left is at most $\|\Lambda\|_\infty(\epsilon+o(1))$. With (2) we obtain
$$
 \begin{aligned}
 n\pi R^2(L\delta_n-2\widehat M)
 &\le\pi\mu_{\rm ac}(\mathcal E)+\epsilon
      +\|\Lambda\|_\infty(\epsilon+o(1))\\
 &\qquad +c_0R\int|\nabla\eta|\,dA .
 \end{aligned}
$$
Take a limsup along that subsequence and then let $\epsilon$ decrease to zero. In particular, if $\delta=\liminf\delta_n>2\widehat M/L$, we have the bound
$$
 \limsup nR^2\le\frac{\mu_{\rm ac}(\mathcal E)}{L\delta-2\widehat M}.   \tag{9}
$$
One may use the full-sequence lower limit for $\delta$ here. Replacing the numerator by one gives a bound along the original sequence by taking a vague limit within any subsequence attaining the limsup. This extension only uses the weighted average of positive image counts. For instance, a limit mass measure singular with respect to area forces $\sqrt n\,R\to0$ along that subsequence under this count hypothesis.

For maximal disks $\delta=2$. The radius estimate in Section 6 ensures a finite supremum for all sufficiently large $n$ in this case. Along sizes with positive supremum use feasible radii within $1/n$ of $R_n$. The remaining sizes give zero. By (9) and (7),
$$
 C_*\le\frac{1}{\sqrt{2(L-\widehat M)}}<0.29924 .
$$
No uniform bound on the positions or on ratios of the masses was required. The theorem is asymptotic. Neither finite-size sharpness nor attainability of the upper constant has been established.
