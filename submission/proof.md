# Counting oscillatory modes of the scalar feedback problem

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Physics Commons PC-90341, December 2026.

## 1. Result

Use $H=\log R$, and set
$$
       C_*=\log\frac{2\sqrt\pi}{\pi-1},\qquad L_*=\log(2H/\pi).
$$
**Theorem.** On every sequence in [PC-90341][problem], the number of distinct growth exponents with $\Re\tau\ge3/2$ and $\Im\tau>0$ is
$$
 \begin{aligned}
 N_\epsilon={}&\frac{H^2}{\pi^2}
  +\frac{1/2+2C_*}{\pi^2}H-\frac{\sqrt 2}{\pi^2}\sqrt H\\
 &+\frac{-L_*^2+(1-4C_*)L_*}{4\pi^2}+O(1).
 \end{aligned}                                                  \tag{1}
$$
In particular the proposed two-term formula is true. The count is for the model and operator domain in the question. No claim for the spectrum of the untruncated field theory is intended.

**What needs proving.** With $z=\tau-1$ the proposal note [1, §§28–33] gives a characteristic function and a model kernel
$$
 K(z)=\frac{2}{\pi-1}\left[
 -(1+z)2^{(z-1)/2}\Gamma((z+1)/2)
 +\frac{z\,2^{z/2-1}}{J}\Gamma(z/2)\right],\qquad J=\sqrt{\pi/2}.
$$
There the kernel approximation is locally uniform on $\Re z>0$. The relevant heights grow like $2H/\pi$, where the kernel divided by $1+z$ is exponentially small in $H$. An unquantified absolute error cannot be inserted in the count.

We prove three estimates:

- A short-interval energy argument excludes all $|z|\ge A H^2$ for sufficiently large fixed $A$, with no assumption bounding the imaginary part or the real part beforehand.
- Inside that circle the normalized feedback is $R^{1-z}K(z)/(1+z)$ with **relative** error $O_A(H^2/\sqrt R)$ on $\Re z\ge1/4$. We compare logarithmic derivatives on both sides of the peak, including the long interval from the symmetry point. This also eliminates roots far to the right.
- The remaining roots lie on a single modulus curve. Its phase is strictly increasing. The smaller of the two gamma terms in $K$ affects the endpoint of this curve and gives the square-root correction in (1).

The background identities and the determinant in [1] are rederived, so neither its sharp shooting asymptotics nor a rate in its compact-window estimate is required.

\newpage

## 2. Coordinate and background equations

Write $p=(1+u'')^{-1}=u-\epsilon x u'$. As in [Q], take smooth even $u$ with $u''>-1$, $u''(0)<0$, tending to infinity, with just one positive critical point, a nondegenerate minimum at $R$. Take $\epsilon\downarrow0$, $R\to\infty$ with the dimension equations in §3. We use the Legendre coordinate of [1] on $x\ge0$:
$$
 y=x+u'(x),\quad x=X(y),\quad P=X'=p(X),\quad U=X-y .
$$
It covers $[0,\infty)$ because $1+u''>0$ and $u'>0$ after the unique positive minimum. Thus $X(0)=0$, $X(R)=R$, $U>0$ on $(0,R)$, $U<0$ past $R$, and $P(0)>1>P(R)>0$. Set
$$
 b=\epsilon R,\quad p_*=P(R),\quad
 a=1-2\epsilon,\quad
 m=aU-\epsilon y,\qquad \rho(y)=\exp\left(\int_R^y m(s)\,ds\right).
$$

Differentiating $p$ in $x$ and using $u'(X)=-U$ gives
$$
 P'=-mP-\epsilon X
    =-aUP-\epsilon U+\epsilon y(P-1),\quad
 U''+mU'+(1-\epsilon)U=0.                                      \tag{2}
$$
With $\chi(x)=\exp(-\epsilon\int_0^x v/p(v)^2\,dv)$ we have $(\log(\chi(X)/P))'=(-\epsilon X-P')/P=m$. Consequently both the squared norm with weight $\chi/p^2$ and the derivative form with weight $\chi$ pull back, up to the same factor, to those with density $\rho$ and operator
$$
                 \mathcal D=-\partial_y^2-m\partial_y .
$$
We have the Neumann condition at zero by evenness. The change of coordinate preserves the smooth compact even cores. On the right $X\le y$, $m\le-\epsilon y$.

**The first turn.** There is exactly one $s\in(0,R)$ with $U'(s)=0$: all such zeros are strict downward crossings by (2). In fact $s\le3$ for small $\epsilon$. While $w=U'/U\ge0$ and $y\le3$,
$$
 w'=-w^2-mw-(1-\epsilon)\le-\tfrac{7}{10}(1+w^2)
$$
since $m\ge-3\epsilon$. Integrate the arctangent starting from $\pi/2$ at zero. After $s$ and before $R$, $P<1$ and $P'\le-aUP<0$. In particular $U$ is concave there.

Put $M_0=U(s)$. We have $M_0\asymp R$. For the lower estimate, while $P\ge1/2$ after $s$, $U''\le-2U/5$, so this phase has length at most $\pi/(2\sqrt{2/5})$ by the logarithmic derivative comparison starting with $U'=0$. Thereafter $U'\le-1/2$, giving remaining length at most $2M_0$. The upper bound follows from $X\le R$ on $[0,R]$.

\newpage

## 3. Concentration and the exterior tail

The chord of $U$ from $s$ to $R$ gives $U(y)\ge c(R-y)$ on $[s,R]$. Integrating $P'/P\le-aU$ from $s$ (where $P=1$) gives
$$
     P(y)\le e^{-cR(y-s)},\qquad
     R-X(y)\le (C/R)e^{-cR(y-s)},\qquad s\le y\le R.              \tag{3}
$$
Here and below $c,C>0$ can change. In particular $p_*\le e^{-cR^2}$. The dimension conditions
$$
 \eta=2-D+2D\epsilon,\quad B=D+2-\eta,\qquad
 \eta=\frac{D(D+2)}{B}\left[b(1-p_*)/p_*\right]^2
$$
and $1<D<1.1$ imply $b\asymp p_*$. On $[0,s]$, $U'e^{-\epsilon y^2/2}$ is decreasing by (2). Comparing the integral up to $y$ to the integral up to $s$ gives $U(y)\ge c M_0 y/s$ there (the exponential factor stays between fixed constants). Thus
$$
 m(y)\ge cRy\quad(0\le y\le s),\qquad
 m(y)\ge c(R-y)-b\quad(s\le y\le R).                            \tag{4}
$$

**Right tail.** On $y>R$, $P<1$: at or above one, $P'>0$ and $P'\ge\epsilon y(P-1)$ by (2), contradicting $X<y$ if it ever reached one. Write $t=y-R$, $W=y-X>0$. In fact $P<1/2$ there for large $R$. On $0\le t\le1$, $P'\le(t+\epsilon y)P$ proves it. If there is a first hit at $t_0>1$, then $W\ge t_0/2$ there and subsequently. For $t_0\le t\le t_0+10$ while $P\ge1/2$,
$$
 P'\ge a t_0/4-(b+\epsilon(t_0+10))/2\ge t_0/8
$$
for sufficiently large $R$. This forces a hit of one, impossible.

Hence $m(R+t)\le-ct$ and, on the full half-line, integrating $(\rho P)'=-\epsilon\rho X$ yields
$$
             \rho(y)P(y)=\epsilon\int_y^\infty X(v)\rho(v)\,dv. \tag{5}
$$
The boundary term vanishes as $P<1$ on the right. For $t\ge0$, using $X(v)\le v$ and the density ratio bounded by $\exp[-c((v-R)^2-t^2)]$ in this integral gives
$$
 P(R+t)\le Cb,\quad X(R+t)-R\le Cbt,\quad
 |m(R+t)+t|\le Cb(1+t).                                        \tag{6}
$$
For example the two relevant tail integrals in $v-R$ with factors $1$ and $v-R$ are bounded by $C/(1+t)$ and $C$ after taking the ratio.

\newpage

## 4. Two normalizations

By (4), (6), $\rho(y)\le C e^{-c(y-R)^2}$ on $[0,\infty)$. The first interval $[0,s]$ is covered by monotonicity there and the exponential smallness at $s$, decreasing $c$ if necessary. We have
$$
 \frac{p_*}{b}=J+O(b),\qquad
 \int_0^\infty\frac{X}{R}\rho\,dy=\sqrt{2\pi}+O(e^{-cR^2}).       \tag{7}
$$
For the first equation use (5) at $R$. In both, the right side of the peak uses (6): the logarithms of $\rho(R+t)$ and $e^{-t^2/2}$ differ by $O(b(t+t^2))$. Bound the difference of the densities by the log difference times their larger value. On $[R/2,R]$ use
$$
           m-(R-y)=X-R+\epsilon(y-2X)
$$
and (3); the error in $m$ is exponentially small. The rest is a Gaussian tail.

Inserting (7) into the dimension conditions gives $2-D=(D+2)/\pi+O(b)$, whence
$$
             D=\frac{2(\pi-1)}{\pi+1}+O(b),\qquad
        \frac{2\eta}{B(1-p_*)}=\frac{2}{\pi-1}+O(b).             \tag{8}
$$
We also need the size and location of the source for the resolvent:
$$
        \frac{\rho P^2}{b}=P(y)M(y),\qquad
        M(y)=\int_y^\infty (X/R)\rho\,dv.                        \tag{9}
$$
This is exact by (5). Thus $M$ is bounded and $M(y)=\sqrt{2\pi}+O(e^{-cR^2})$ for $y\le R/2$. Since $\int_0^R P=R$, (3) implies
$$
        \int_0^R \frac{\rho P^2}{b}\,dy
             =R\left(\sqrt{2\pi}+O(e^{-cR^2})\right).
$$
Moreover the mass in $[s+1,R]$ is $O(e^{-cR})$. This argument uses $dX$ directly; no resolved shape of the initial thin layer is required.

These estimates used only the hypotheses of the question. For a fixed background all $y$ derivatives of $X$ are polynomially bounded by (2) and $P<1$ on the tail. The same holds for $p(X)$ and $u(X)=P+\epsilon X(y-X)$. In particular polynomially bounded smooth functions with first two derivatives polynomially bounded and Neumann data at zero belong to the pulled back operator domain, by cutoff in the norm and form and integration by parts.

\newpage

## 5. Exact characteristic equation

In what follows a subscript $x$ denotes differentiation in the original variable. Set
$$
 z=\tau-1,\quad G=xu_x-u,\quad V_z=(\mathcal A+z)^{-1}p^2,
        \qquad Y_z=V_z\circ X.
$$
The original operator is $\mathcal A=-p^2\partial_x^2+\epsilon x\partial_x$ with the even self-adjoint realization of §2. For $\Re z>0$ it has a regular resolvent. The functions $G,p^2$ have the required domain properties by §4. The mode equations are
$$
  (\mathcal A+z)v=-jG/B,\qquad j=\mathcal M v ,
$$
where
$$
 \mathcal M v=\frac{2\eta}{p_x(R)}
    \left[(-p^2v_{xx})_x(R)-p_{xx}(R)v_x(R)/u_{xx}(R)\right].
$$

As in [1, §28], $G_x=xu_{xx}$ and $-p^2G_{xx}=p^2-p+xp_x$ imply
$$
                 (\mathcal A-1)G=p^2,\qquad \mathcal M G=4\eta p_* .
$$
One must have $j\ne0$ for a mode, and $v=j(V_z-G)/(B(1+z))$. Hence the exact test is $\mathcal F(z)=0$ with
$$
 \begin{aligned}
 \mathcal F(z)&=1+z-(\mathcal M V_z-4\eta p_*)/B\\
 &=1+z-\frac{2\eta}{B(1-p_*)}
  \left[(1+z-\epsilon)\frac{Y_z'(R)}{b}
                  +z\frac{Y_z(R)}{p_*}-p_*\right].
 \end{aligned}                                                   \tag{10}
$$
For clarity, differentiate $-p^2(V_z)_{xx}=p^2-zV_z-\epsilon x(V_z)_x$ and use
$$
  p_{xx}(R)/u_{xx}(R)=1-2\epsilon-b^2/p_*^2,\qquad
  p_x(R)=-b(1-p_*)/p_* .
$$
The two terms in $b^2(V_z)_x/p_*^2$ cancel with the displacement included, and $Y_z'(R)=p_*(V_z)_x(R)$. Resolvent analyticity and local ODE regularity give holomorphy of (10); conversely each zero gives a mode by the formula for $v$, smooth by the equation and evenness.

We write $\mathcal B(z)=1-\mathcal F(z)/(1+z)$, so the root condition is $\mathcal B=1$. In particular it is the full **complex** value, not just the size of the response, that must be matched.

\newpage

## 6. Flux estimates and the Green formula

Use $\Re z\ge1/4$ throughout the estimates. For $(\rho w')'=z\rho w$ let $l(0)=1$, $l'(0)=0$ and let $r$ be the right finite-energy solution with $r(R)=1$. The latter exists by subtracting from a compactly supported smooth boundary lift the Dirichlet resolvent on $[R,\infty)$ applied to its residual. Write
$$
  L(y)=l(y)/l(R),\quad d_l=l'(R)/l(R),\quad d_r=-r'(R).
$$
There is no singular normalization. Indeed
$$
 \rho(y)l'(y)\overline{l(y)}
          =\int_0^y\rho(|l'|^2+z|l|^2)\,dv ,                   \tag{11}
$$
and for $r$ use a minus sign on the left and integrate from $y$ to infinity. Finite weighted energy and norm allow the upper boundary term to be dropped along a sequence, by integrability of $\rho|r r'|$. Real parts give nonvanishing and monotonicity of the moduli, increasing for $l$ and decreasing for $r$. In particular $|L|,|r|\le1$ on their respective intervals. The two logarithmic slopes lie in the same closed quadrant, so
$$
 |d_l+d_r|\ge (|d_l|+|d_r|)/\sqrt 2,\qquad \Re d_r\ge c>0.
$$
The latter follows from the trace at $R$ on $[R,R+1]$, where $\rho$ is bounded below by (6), using $\Re z\ge1/4$.

Define
$$
 I_l=b^{-1}\int_0^R L\rho P^2\,dy,\qquad
 I_r=b^{-1}\int_R^\infty r\rho P^2\,dy .
$$
In particular $I_r=O(b)$ by (6). Green's identity at $R$ gives
$$
 \frac{Y_z(R)}b=\frac{I_l+I_r}{d_l+d_r},\qquad
 \frac{Y_z'(R)}b=\frac{-d_r I_l+d_l I_r}{d_l+d_r}.               \tag{12}
$$

Indeed the left integral before division by $b$ equals $d_lY_z(R)-Y_z'(R)$ and the right equals $d_rY_z(R)+Y_z'(R)$, with $\rho(R)=1$. These are bilinear identities, without conjugation. Equations (7), (8), (10) and the quadrant estimate give the uniform absolute bound
$$
                      |\mathcal B(z)|\le C(|I_l|+b).             \tag{13}
$$
This estimate has no growing power of $|z|$.

\newpage

## 7. Uniform exclusion at high frequency

For large $|z|$ put $h=|z|^{-1/2}$. We show
$$
 \Re\frac{l'(y)}{l(y)}\ \ge c/h \qquad(R-1\le y\le R).
$$
The real part of $z$ need not be comparable to its modulus. Rather than estimate a complex square root, we force a definite derivative cost in (11).

For $-1\le t\le0$ set $w(t)=l(y+ht)/l(y)$, $a_0(t)=\rho(y+ht)/\rho(y)$. The coefficient $a_0$ is bounded above and below by fixed positive constants by (3) and the formula for $m$. Then
$$
 (a_0 w')'=\zeta a_0w,\qquad \zeta=z/|z|,\qquad w(0)=1 .
$$
If $\|w'\|_2\ge1/2$ we already have a derivative cost. Otherwise $\Re w\ge1/2$ on the interval by Cauchy-Schwarz. Against a fixed nonzero nonnegative smooth test $\varphi$ supported in its interior,
$$
    C\|w'\|_2\ge\left|\int a_0w'\varphi'\right|
             =\left|\int a_0w\varphi\right|\ge c_\varphi>0 .
$$

Restricting the nonnegative real part on the right of (11) to this interval gives the claimed bound with the factor $1/h$ from rescaling. Integrating it over the last unit interval, then using monotonicity, gives
$$
              |L(y)|\le e^{-c\sqrt{|z|}}\qquad(0\le y\le R-1).
$$
The mass in $[R-1,R]$ in (9) is exponentially small by (3). Thus
$$
 |\mathcal B(z)|\le C\left(R e^{-c\sqrt{|z|}}+e^{-cR^2}\right).    \tag{14}
$$
Fix $A$ sufficiently large. For all sufficiently large $R$ there are no roots with $\Re z\ge1/4$, $|z|\ge A H^2$. This conclusion covers arbitrarily large positive real parts as well as heights.

\newpage

## 8. A Gaussian logarithmic slope

We now work uniformly on $\Re z\ge1/4$, $|z|\le A H^2$ with fixed $A$. Define
$$
 g(t)=\Gamma(z)^{-1}\int_0^\infty e^{-tv-v^2/2}v^{z-1}\,dv,
                 \qquad n(t)=-g'(t)/g(t)\quad(t\ge0).
$$
Integration by parts gives $g''-t g'=z g$. For each fixed $z$, $g(t)t^z\to1$ by the substitution $tv=u$ and dominated convergence. The integral and its derivative give finite Gaussian energy and norm, so the right-hand version of (11) applies. In particular $g$ has no zeros and $|g|$ decreases. Integrating its differential equation once from infinity gives
$$
          |n(t)|\le |z|\int_t^\infty e^{(t^2-s^2)/2}\,ds
                   \le C|z|/(1+t).                              \tag{15}
$$
The integrated flux has zero boundary term by the defining integral.

We need the remote value of $g$ with relative accuracy even when $\Gamma(z)$ is small. For $t\ge1$ the Riccati equation $n'=tn+n^2-z$ implies
$$
       (n-z/t)'-t(n-z/t)=n^2+z/t^2 .
$$
Integrate with factor $e^{-t^2/2}$ to infinity and use (15). Thus $|n(t)-z/t|\le C(|z|+|z|^2)t^{-3}$. Integrating once more with the fixed-$z$ normalization at infinity yields the uniform estimate
$$
                g(R)=R^{-z}\exp\big(O_A(H^4/R^2)\big).           \tag{16}
$$
All exponentials of error terms allow complex errors of the indicated magnitude.

Write $n_0=n(0)$. Direct Gaussian integration and duplication give
$$
 \begin{aligned}
  \Gamma(z)g(0)&=2^{z/2-1}\Gamma(z/2),\\
  -\Gamma(z)g'(0)&=2^{(z-1)/2}\Gamma((z+1)/2),\\
          2n_0 g(0)^2&=\sqrt{2\pi}/\Gamma(z).
 \end{aligned}                                                   \tag{17}
$$
By (11) with Gaussian weight and the trace argument in §6, $\Re n_0\ge c$. Also $|n_0|\le C|z|$ by (15).

\newpage

## 9. Comparison across the long interval

Set $u_l=l'/l$, $u_0(y)=n(R-y)$, the logarithmic slope of $g(R-y)$. With $m_0=R-y$, $e=u_l-u_0$ satisfies
$$
       e'+(m+u_l+u_0)e=(m_0-m)u_0,\qquad e(0)=-n(R).             \tag{18}
$$
Both slopes have nonnegative real part by the two flux identities. Thus the forward kernel has modulus bounded by
$$
               \exp\left(-\int_v^y m\right),\qquad 0\le v\le y\le R.
$$
In particular no exponential loss depending on $|z|$ is involved.

For $v\le s$ the integral of this bound in $y$ from $v$ to $s$ is $O(R^{-1/2})$, using $m(y)\ge cRy$ in (4). For $y\ge v\ge s$ it is bounded pointwise by $C e^{-c(y-v)(R-v)}$ by (4), since $\int_v^y(R-t)dt\ge(y-v)(R-v)/2$ and $bR=o(1)$. Its integral from $v$ to $R$ is bounded by $C/(1+R-v)$, using also the interval length near $R$. Thus the full integral for $v\le s$ is $O(R^{-1/2})$ as the part after $s$ costs only $O(1/R)$.

On $[0,s]$ we have $|(m_0-m)u_0|\le C|z|$ by (15) and $X\le R$. On $[s,R]$ its bound is
$$
          C|z|\frac{R^{-1}e^{-cR(y-s)}+b}{1+R-y}
$$
by (3). The integral there is $O(|z|(R^{-2}+b\log R))$ even if the denominator is dropped on the first term. Using (18) and $|n(R)|\le C|z|/R$ gives
$$
      \int_0^R |e|\,dy\le C |z|/\sqrt R,\qquad
                  e(R)=O(|z|e^{-cR^2}).                          \tag{19}
$$

For the pointwise conclusion the kernel to $R$ is exponentially small from the first half, and the forcing exponentially small on the second half. From (16) and integration of the logarithmic slopes,
$$
       l(R)=R^z g(0)\big(1+O_A(H^2/\sqrt R)\big),
       \qquad d_l=n_0+O(|z|e^{-cR^2}).                          \tag{20}
$$
The same estimates give $l(y)=1+O_A(H^2/\sqrt R)$ up to $s+1$, and $|l|\le \exp(C_A H^3)$ on the entire interval by integrating (15).

\newpage

## 10. The exterior slope and the source

On the right use $w(t)=g(t)/g(0)$, which has modulus at most one. Set $m_e(t)=m(R+t)$. We have
$$
  w''+m_e w'-zw=(m_e+t)w'.
$$
Subtract the equation for $r(R+t)$ by the weighted Wronskian identity, using both boundary values one. This gives
$$
      n_0-d_r=\int_0^\infty \rho(R+t)r(R+t)(m_e(t)+t)w'(t)\,dt .
$$
Indeed the Wronskian at zero is $w'(0)-r'(R)=d_r-n_0$, and the term at infinity drops along a sequence by finite norm and energy. From (6), (15) and the modulus bounds it follows that
$$
                      d_r=n_0+O(b|z|).                          \tag{21}
$$

By (9), (19)–(20), separating off $y\ge s+1$ where $O(e^{-cR})$ source mass absorbs $\exp(C_A H^3)$, we get
$$
       I_l=\frac{R^{1-z}\sqrt{2\pi}}{g(0)}
                          \left(1+O_A(H^2/\sqrt R)\right).       \tag{22}
$$
In this step the mass is first estimated with the unnormalized solution $l$, and only afterwards divided by $l(R)$. An absolute estimate directly on the normalized integral would not suffice.

**No cancellation in the leading coefficient.** Define
$$
       T_0(z)=-n_0+\frac{z}{(1+z)J}.
$$
The modulus of the first term divided by that of the second is
$$
       \sqrt\pi\left|\frac{\Gamma((z+3)/2)}{\Gamma((z+2)/2)}\right|
                               \ge \frac{\pi}{2}.
$$
For positive real arguments this follows from log convexity and the value at $z=0$. At fixed real part the quotient modulus is minimized at imaginary part zero: the product for $|\Gamma(x+it)|/\Gamma(x)$ has factors $(1+t^2/(x+j)^2)^{-1/2}$ increasing in $x$ [2]. Therefore $|T_0|\ge (1-2/\pi)|n_0|$. This uniform margin will also allow an analytic choice of logarithm.

\newpage

## 11. A growing-region determinant estimate

Divide (10) by $1+z$ and apply (12). With $\alpha=1-\epsilon/(1+z)$ and $\beta=bz/(p_*(1+z))$,
$$
 \mathcal B(z)=\frac{2\eta}{B(1-p_*)}
 \left[
  \frac{(-\alpha d_r+\beta)I_l+(\alpha d_l+\beta)I_r}{d_l+d_r}
                   -\frac{p_*}{1+z}\right].
$$
The contribution of $I_r$ and the last term are $O(b)$ by §6. Using (7)–(8), (20)–(22) and the noncancellation estimate, the remaining term is
$$
 \frac{2}{\pi-1}\frac{T_0(z)}{2n_0}
       \frac{\sqrt{2\pi}}{g(0)}R^{1-z}
                        \left(1+O_A(H^2/\sqrt R)\right).
$$
By (17) this leading expression without its error is $R^{1-z}Q(z)$ with $Q=K/(1+z)$ as in §1.

The absolute $O(b)$ is harmless **uniformly**: Stirling's formula in the right half-plane and §10 give
$$
             |R^{1-z}Q(z)|\ge\exp(-C_A H^3)
$$
on the region considered. Indeed $Q$ has modulus comparable to $|2^{(z-1)/2}\Gamma((z+1)/2)|$; the log gamma is $O_A(1+H^2\log H)$ there and the power of $R$ costs at most $O_A(H^3)$ in the logarithm. Thus
$$
 \boxed{\quad\mathcal B(z)=R^{1-z}Q(z)(1+E(z)),\qquad
                 |E(z)|\le C_A H^2/\sqrt R .\quad}             \tag{23}
$$
This holds on $\Re z\ge1/4$, $|z|\le A H^2$.

If $x=\Re z\ge2$ within the circle, taking absolute values in Euler's integral gives $|\Gamma((z+1)/2)|\le\Gamma((x+1)/2)$. Thus
$$
       \log|\mathcal B(z)|\le (1-x)H+O_A(x\log(2+H))<0
$$
for large $H$. In combination with §7, no root in the requested half-plane is missed by restricting to $1/2\le x<2$ and $|z|\le A H^2$. Take $A$ large enough for (14) already at $(A/2)H^2$ so there is a margin for differentiation.

\newpage

## 12. Modulus and phase on the strip

Put $t=\Im z$ and work on $1/2\le x\le2$, $0\le t\le (A/2)H^2$. An analytic logarithm $J_\epsilon$ of $Q(1+E)$ is given by
$$
 \begin{aligned}
 J_\epsilon(z)={}&\log\frac{2}{\pi-1}+i\pi+
       \tfrac{z-1}{2}\log 2+\log\Gamma((z+1)/2)\\
 &+\log(1-q(z))+\log(1+E(z)),\\
 q(z)={}&\frac{z}{(1+z)J n_0}
      =\frac{z}{(1+z)\sqrt\pi}
                     \frac{\Gamma(z/2)}{\Gamma((z+1)/2)} .
 \end{aligned}                                                   \tag{24}
$$
Use log gamma real on the positive axis and the small logarithms given by the series at one: $|q|\le2/\pi$ by §10. All terms extend to a fixed enlargement of the strip segment by (23), and $E'=O_A(H^2/\sqrt R)$ on it after slightly reducing the margin (Cauchy's estimate).

For large $t$, uniformly on this strip portion, Stirling's formula [2] gives
$$
 \begin{aligned}
 \Re J_\epsilon(x+it)&=-\frac{\pi t}{4}
         +\frac{x}{2}\log t+C_*-\frac{1}{\sqrt{\pi t}}+O(1/t),\\
 \Im J_\epsilon(x+it)&=\frac{t}{2}\log t-\frac{t}{2}+O(1).
 \end{aligned}                                                   \tag{25}
$$
Indeed the gamma ratio gives $q(z)=\sqrt{2/\pi}\,z^{-1/2}(1+O(1/t))$ with the principal square root. Thus $-\Re q=-1/\sqrt{\pi t}+O(t^{-3/2})$, and the next log term is $O(1/t)$. The first-line gamma factor in (24) has modulus $e^{-\pi t/4}t^{x/2}\sqrt\pi(1+O(1/t))$ before the prefactor $2/(\pi-1)$. In (25) we used $H^2/\sqrt R=o(H^{-2})$.

The digamma expansion and the same enlarged-strip estimates for $q$ give
$$
 |J_\epsilon'|\le C\log(2+t),\qquad
 \partial_t\Re J_\epsilon=-\pi/4+O(t^{-1/2})\quad(t\text{ large}). \tag{26}
$$
For the derivative of $q$, even Cauchy's bound on a fixed small circle suffices. On bounded heights $J_\epsilon$ and its first derivative stay bounded by (23)–(24).

\newpage

## 13. Counting the actual roots

For a root the modulus equation is
$$
      F(x,t)=(x-1)H-\Re J_\epsilon(x+it)=0 .
$$
By (26) this is strictly increasing in $x$ for large $H$ throughout the strip portion, with $F(2,t)>0$ by §11. At $x=1/2$ it is negative for all heights below any fixed large constant, strictly increasing thereafter and positive at the top by (25). Therefore the modulus curve is a unique smooth $x=x(t)$ for $0\le t\le T$, with $x(T)=1/2$. No root can occur above it in the counted region.

Along the curve $|x'|=O_A(\log H/H)$, so $tH-\Im J_\epsilon(x(t)+it)$ increases strictly with derivative $H+O_A(\log H)$. The exact equality $\mathcal B=1$ holds precisely at multiples of $2\pi$ of this phase. These are simple zeros: at a root $\mathcal B'=J_\epsilon'-H\ne0$. Thus the count is for distinct roots. The initial phase is bounded. The interval is open at zero, closed at $T$, so even exact coincidence with the threshold changes the length estimate by at most a bounded amount. From (25),
$$
       2\pi N_\epsilon= HT-\tfrac12 T\log T+\tfrac12 T+O(1).    \tag{27}
$$

Let $T_0^*=2H/\pi$. The threshold tends to infinity and (25) at $x=1/2$ gives
$$
 T=T_0^*+\frac{\log T+4C_*}{\pi}
                        -\frac4{\pi^{3/2}\sqrt T}+O(1/T).         \tag{28}
$$
First $T=T_0^*+O(\log H)$ using the available polynomial height bound. In (27), substituting (28) into $HT$ **before** expanding the phase cancels the term $(T_0^*/2)\log T$. What remains is
$$
 \begin{aligned}
 2\pi N_\epsilon={}& H T_0^*+\frac{4C_*}{\pi}H+\frac{T_0^*}{2}
       -\frac{4H}{\pi^{3/2}\sqrt T}\\
      &+\frac12(T-T_0^*)(1-\log T)+O(1).
 \end{aligned}
$$
Here $H/\sqrt T=H/\sqrt{T_0^*}+o(1)$, $\log T=L_*+O(\log H/H)$, and $T-T_0^*=(L_*+4C_*)/\pi+O(H^{-1/2})$. Inserting these and dividing by $2\pi$ yields (1), absorbing the constant in the bounded remainder. $\square$

\newpage

## 14. Scope and references

The result holds along the sequences specified in the question. No uniqueness of background selection or of the shooting branch is required. The moving-minimum functional fixes the normalization in (10). Counting with a different functional, a different kinetic truncation, or a different domain need not give this law.

The finite calculations supplied with this paper test signs and the endpoint algebra. In particular a count for the gamma model does not test the exclusion of distant roots of the actual operator. That exclusion is provided by (11)–(14) and §11, and the passage from the model to the actual count uses the holomorphic relative estimate (23).

[Q] X. Zhang and Z. Cui, [PC-90341, issue #3136](https://github.com/OpenRSI-Foundation/physics-commons/issues/3136), statement and prior results.

[1] X. Zhang and Z. Cui, [Thermal scaling at a vanishing field dimension](https://github.com/DelicateNorman/scalar-feedback-spectrum/blob/de4736223b6e89b3a5903f1886b4627e7e163058/proof.md), especially §§3, 5–8 and 22–33 for coordinates, the compact-window calculation and model count.

[2] NIST Digital Library of Mathematical Functions, [§5.5](https://dlmf.nist.gov/5.5), [§5.8](https://dlmf.nist.gov/5.8), [§5.11](https://dlmf.nist.gov/5.11): duplication, gamma products, Stirling and digamma expansions.

For physical context, [3] L. N. Farkaš, G. Tarjus and I. Balog, [Approach to the lower critical dimension of the $\varphi^4$ theory in the derivative expansion of the Functional Renormalization Group](https://arxiv.org/pdf/2307.03578v1), especially (54) and the discussion near Fig. 7; [4] I. Balog, L. N. Farkaš, M. Marohnić and G. Tarjus, [The effect of droplet configurations within the Functional Renormalization Group of the Ising model approaching the lower critical dimension](https://arxiv.org/pdf/2506.23415v3), §VI. We take the equations and conventions directly from [Q], without inferring this complex count from numerical studies.

[problem]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3136
