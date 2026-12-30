# Where should a Brownian particle slow down?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

## An optimization problem for diffusion

On the real line consider
$$
             dX_t=b(X_t)\,dt+\sqrt 2\,dW_t,\qquad X_0=0 ,
$$
where $W$ is standard Brownian motion. We can choose any measurable drift of period one with $0\le b\le M$. Its spatial mean is free. Such a drift models a tilted periodic potential with no uphill segment. Units set the bare diffusion coefficient, mobility and period to one. Write
$$
 D(b)=\lim_{t\to\infty}\frac{\operatorname{Var}X_t}{2t},
 \qquad A(M)=\sup_{0\le b\le M}D(b).
$$
The simplest way to induce extra dispersion might be to turn the drift off on a single interval each period, using its full strength everywhere else. Let
$$
 b_{M,L}(x)=M{\bf1}_{[L,1)}(x\bmod 1),\qquad
 B(M)=\max_{0\le L\le1}D(b_{M,L}).
$$

**Is there a finite $M_c>4$ such that for every $M\ge4$**
$$
                 A(M)=B(M)\quad\Longleftrightarrow\quad M\ge M_c\ ?
$$

This asks whether the simplest shape, once optimal, always stays optimal as the force cap increases. The lower endpoint 4 is a certified case with strict inequality. The question concerns global optimality, including competitors with any number of slow regions and intermediate drift values.

\newpage

# Results for review

**Theorem 1.** For all sufficiently large $M$, $A(M)=B(M)$. In this range any optimizer agrees almost everywhere, up to translation, with a single $b_{M,L}$, and the optimizing width is unique. As $M\to\infty$,
$$
   L=2M^{-1/2}+O(M^{-1}),\qquad
   A(M)=\frac4{81}M+\frac8{81}\sqrt M+O(1).
$$

**Theorem 2.** At $M=4$, $B(4)=1$ and a smooth admissible drift gives $D>1.00002$. Thus the ratio between the best single interval and the unrestricted optimum is strictly below one there.

We also give an upper bound at fixed integrated drift $F=\int_0^1 b(x)dx>0$ and fixed velocity $V=\lim_{t\to\infty}\mathbb E X_t/t$,
$$
            D(b)\le V\,\frac{\cosh F+2}{3\sinh F}. \tag{1}
$$
It is useful in the proof even when the only design constraint is the cap. The bound follows from a quartic inequality for periodic functions. We use the extrema method of Wang and Tian [3] for the Novikov equation.

## How to disprove the proposed transition

It would suffice to prove optimality of the single interval at some $M_1\ge4$, then beat it at some $M_2>M_1$. Indeed both optima are continuous for positive cap, as shown below. The theorems ensure that the set of equality above four is closed, nonempty, bounded away from four, and contains a whole upper ray. They leave its connectedness open.

\newpage

# 1. An accumulated drift coordinate

For $F>0$ let $p,q$ be the positive periodic solutions of
$$
              p_x=1-bp,\qquad q_x=bq-1,\qquad
              T=\int_0^1 p\,dx=\int_0^1 q\,dx .
$$
The equality follows from $(pq)_x=q-p$. For example $p$ is the integral over $0\le u\le1$ of $\exp(-\int_{x-u}^x b)$ divided by $1-e^{-F}$, and $q$ uses $[x,x+u]$. The exact diffusion formula [1] reads
$$
                V=1/T,\qquad D=\frac{\int_0^1 p^2q\,dx}{T^3}. \tag{2}
$$
For completeness take a primitive of $p/T$, which differs from $x$ by a bounded periodic function. Itô's formula gives it constant drift $1/T$ and martingale variance rate $2(p/T)^2$. The stationary density on the circle is $q/T$, by the constant flux equation. This proves (2), since the bounded correction changes the variance by $O(1+\sqrt t)$. For bounded measurable drift one can use Itô's formula for a locally absolutely continuous first derivative with locally bounded weak second derivative. Equivalently mollify and pass using the occupation density formula. The time average in expectation of the bounded continuous variance rate equals the stationary average. Indeed for any continuous periodic $f$ with $\int f q=0$, solve $u_x+bu=f$ periodically. Integration against $q$ gives $\int u=0$ and a periodic primitive of $u$ gives the assertion by Itô's formula.

If $F=0$ the drift vanishes almost everywhere and $D=1$. As $F$ decreases to zero the two normalized functions $p/T,q/T$ tend uniformly to one by their integral formulas. Away from zero (2) is continuous under uniform convergence of the drift primitives. This proves continuity of $B$ by compactness. For $A$, the admissible primitives starting at zero form a compact set in the uniform topology, by the bounds on all secant slopes. They scale linearly with $M$. Hence the maximum is attained and varies continuously as well.

## Representing the constraint

Introduce a circle of circumference $F$ by
$$
 s(x)=\int_0^x b,\qquad \mu=s_\#(dx),\qquad a=1/M .
$$
Here $\mu$ is the distribution of $s(x)$ for uniform $x$ on one period. It dominates $a\,ds$ since $b\,dx$ pushes forward to $ds$. Let
$$
 h-h''=\mu,\qquad h=G*\mu,\qquad
 G(s)=\frac{\cosh(F/2-|s|)}{2\sinh(F/2)}
 \quad (|s|\le F/2),
$$
with periodic extension. All integrals below without limits are over the circle in $s$. Define
$$
 \begin{aligned}
 E(v)&=\int (v^2+v'^2),\\
 C(v)&=\int (v^3+v v'^2),\\
 Q(v)&=\int (v^4+2v^2 v'^2-v'^4/3).
 \end{aligned}
$$
Then
$$
                        T=E(h),\qquad D=Q(h)/T^3 . \tag{3}
$$

In fact for a drift bounded below by a positive constant the density of $\mu$ is $1/b(x(s))$. In this coordinate $p=h-h'$, $q=h+h'$ by the two linear equations. The integrals of $p^2q$ and $pq^2$ against $dx$ coincide by integrating the derivative of $(pq)^2$. Their average gives $\int h(h^2-h'^2)(h-h'')$. Integration by parts proves (3).

For general $b$, use $(1-\delta)b+\delta F$ and send $\delta$ to zero. The primitives converge uniformly at fixed $F$. The resulting convolutions converge uniformly and their derivatives converge in $L^4$, by continuity of translations of $G'$ in $L^4$ and averaging the translated kernels over $x$. This justifies (3) including atoms, without assigning any single derivative value at a jump.

\newpage

# 2. Comparison with one concentrated source

Take $v=G*\nu$ for a nonzero finite positive measure $\nu$ of total mass $L$. Write $E=E(v)$, $H=\max v$, $m=\min v>0$. The reference function $v_*=L_*G$ has the same energy, so
$$
       L_*=\sqrt{E/G(0)},\qquad E=\int v\,d\nu\le G(0)L^2 .
$$
Equality in this last inequality requires a point mass, since $G$ has a unique maximum. The identity with the measure follows from the weak equation, also obtainable by smooth approximation.

**Comparison lemma.** We have
$$
 \begin{aligned}
 Q(v)&\le Q(v_*)=E^2\frac{\cosh F+2}{3\sinh F},\\
 C(v)&\le C(v_*)+\frac E F(L-L_*),\qquad
 C(v_*)=\frac{L_*^3}{6}+\frac{EL_*}{\sinh F}.
 \end{aligned} \tag{4}
$$
In particular (1) follows by applying the first inequality to $h$. The formulas on the reference function follow by integrating powers of $\cosh$ and $\sinh$.

## Extremum estimates

Put
$$
 \ell=\operatorname{arcosh}(H/m),\qquad Z=\sqrt{H^2-m^2},\qquad
 E_0=2HZ+m^2(F-2\ell),\quad
 \kappa=(4H^2+2m^2)/3 .
$$
We have $\ell\le F/2$ by the ratio of the maximum to minimum of $G$. The following estimates include the extrema comparison in [3, Lemma 4.3] in the quartic case. We give details for arbitrary period and Lipschitz profiles.

$$
 \begin{aligned}
 E&\ge E_0,\\
 C(v)&\le H(E-E_0)+4Z^3/3+m^2L,\\
 Q(v)&\le\kappa(E-E_0)+4HZ^3/3+m^2 E_0.
 \end{aligned} \tag{5}
$$
For $w=|v'|$ and $z=\sqrt{v^2-m^2}$, every nonnegative continuous weight $f$ obeys $\int f(v)w\ge2\int_m^H f(u)\,du$ by following the two arcs between the extrema. Use $w^2+z^2\ge2wz$ for the energy after subtracting $m^2F$. For the cubic, subtract $m^2L+H(E-m^2F)$, leaving $(v-H)(z^2+w^2)$ in the integrand, bounded above by $2(v-H)zw$.

For the quartic, subtract $m^2E+(\kappa-m^2)(E-m^2 F)$. The remaining integrand is
$$
 \frac83(v^2-H^2)zw+
 \frac{(w-z)^2}{3}\big[4(v^2-H^2)-(w+z)^2\big].
$$
The second term is nonpositive. Integrating the first by the two-arc bound gives at most $\frac{16}3\int_m^H (u^2-H^2)\sqrt{u^2-m^2}\,du$. Together these estimates give (5) using $\int_m^H\sqrt{u^2-m^2}\,du=(HZ-m^2\ell)/2$.

## Optimizing the extrema

The minimum $m_*$ of $v_*$ satisfies $E=m_*^2\sinh F$. Since $m\ge L\min G\ge L_*\min G$, we have $m\ge m_*$. Also $m\le\sqrt{E/F}$. In the cubic estimate reserve $m^2(L-L_*)\le(E/F)(L-L_*)$ and work with $L_*$ in place of $L$.

At fixed $m$, increase $H$ until $E_0=E$. This occurs at or before $m\cosh(F/2)$ since there $E_0=m^2\sinh F$. The right sides for the cubic and quartic are nondecreasing during this change. Indeed $\partial_H E_0=4Z$ and the derivatives are respectively $E-E_0$ and $(\partial_H\kappa)(E-E_0)$.

Along $E_0=E$ let $m$ range from $m_*$ to $\sqrt{E/F}$. Since $\partial_m E_0=2m(F-2\ell)$, the derivatives along this curve are
$$
 \begin{aligned}
     &2m[L_*-2Z-H(F-2\ell)],\\
     &2m(2m^2-\kappa)(F-2\ell)
 \end{aligned}
$$
respectively. Both are nonpositive. For the first, $2Z+H(F-2\ell)\ge E/H\ge L_*$, since
$$
 \frac{E_0}{H^2}=2\tanh\ell+(F-2\ell)\operatorname{sech}^2\ell
               \ge 2\tanh(F/2)=1/G(0)
$$
by differentiation. Constant functions are covered by continuity at the endpoint. At $m=m_*$ all bounds in (5) are attained by $v_*$, proving (4).

# 3. Proof of Theorem 1

Write $\mu=a\,ds+\nu$, so $L=\nu(\mathbb S_F)=1-aF$ and $h=a+v$ with $v=G*\nu$. Let $E=E(v)$ and
$$
                K(v)=2\int v^2-E.
$$
The identities in (3) give $D=N/T^3$ with
$$
 \begin{aligned}
 T&=a(1+L)+E,\\
 N&=a^3(1+3L)+4a^2 E+2a^2 K(v)+4a C(v)+Q(v).
 \end{aligned} \tag{6}
$$
When $\nu$ is a point mass, this is exactly the single interval drift $b_{M,L}$ up to translation. Indeed the increasing primitive has a flat stretch of length $L$ and the rest of its inverse has constant slope $a$. To see the converse reconstruction, start the period at a level different from the atom. The lengths of all sublevel sets of the primitive are the cumulative masses of $\mu$ and determine the monotone function. If $L=0$ we get constant drift.

## The quadratic term

At fixed $F,E$ use the same reference as in (4). Then
$$
 K(v_*)=E F/\sinh F,\qquad
 K(v)\le K(v_*)+2G(0)(L^2-L_*^2). \tag{7}
$$
Indeed $K$ integrates the kernel $2G*G-G$ against two copies of $\nu$. Write $u=F/2-|s|$ and $d=F/2$. The kernel equals
$$
             G(s)\,[d\coth d-u\tanh u].
$$
To verify, differentiate the Green kernel $\cosh(ku)/(2k\sinh(kd))$ of $k^2-\partial_s^2$ at $k=1$. The derivative is $-2G*G$ by differentiating its equation. At $s=0$ the bracket equals $F/\sinh F$. The excess over that value multiplied by $G(s)$ is bounded by
$$
  G(s)(d\tanh d-u\tanh u)
     \le 2G(s)\log\frac{\cosh d}{\cosh u}
     \le 2(G(0)-G(s)),
$$
since $(u\tanh u)'\le2\tanh u$ for $u\ge0$. Integration gives (7).

## Where a competitive drift must lie

Consider $a\downarrow0$ and any sequence of drifts doing at least as well as a trial interval of width $2\sqrt a$. For the trial, $F=(1-2\sqrt a)/a$ and $E=G(0)4a\sim2a$. Substitution of the reference values (4), (7) into (6) gives $aD\to4/81$. Thus zero and constant drifts can be excluded eventually.

By (1) and $T=E(h)\ge1/F$, we have $D\le F(\cosh F+2)/(3\sinh F)=O(1+F)$. Hence $F\gtrsim1/a$. Using (1) again gives $T=O(a)$ and $E=O(a)$. For large $F$,
$$
 |K(v)|\le E,\qquad 0\le C(v)\le H E\le\sqrt{G(0)} E^{3/2}.
$$
The height bound follows by Cauchy–Schwarz in the energy inner product against a translate of $G$. By (4) and (6), with $z=E/a$ bounded,
$$
          aD\le\frac{z^2}{3(1+L+z)^3}+o(1).
$$
For $L,z\ge0$ the unique maximum is $4/81$ at $L=0,z=2$ by differentiation. Therefore every competitive sequence has
$$
                 L=o(1),\quad E/a\to2,\quad aF\to1. \tag{8}
$$

## Matching energy with a feasible interval

At fixed $F$ the comparison function has mass $L_*(F)=\sqrt{2E\tanh(F/2)}$, possibly smaller than $L$. This comparison alone need not correspond to a period of length one. Vary the circumference instead. There is a unique $F'\in[F,1/a]$ satisfying
$$
                  L'=1-aF'=L_*(F')
$$
by the opposite monotonicities. This gives an actual single interval at the same cap and energy $E$ of the excess part. Set $\Delta=L-L'=a(F'-F)\ge0$. We show that for competitive sequences with $\Delta>0$ the new interval strictly improves diffusion.

For $F\le f\le F'$ denote the three reference values in (4), (7) at this fixed $E$ and circumference $f$ by $Q_*(f),C_*(f),K_*(f)$. Their derivatives, and that of $L_*(f)$, are $O((1+f)e^{-f})$ uniformly by the formulas and $E=O(a)$. By (8) their changes are $o(a^k)\Delta$ for every fixed $k>0$. In particular $L-L_*(F)=(1+o(1))\Delta$.

Let $N',T'$ denote (6) for the new interval. The quartic has no positive excess over its reference value. The cubic correction in (4) costs at most $4a(E/F)(L-L_*(F))=O(a^3)\Delta$. By (7) the extra quadratic cost is bounded by $4a^2 G(0)(L+L_*(F))(L-L_*(F))=o(a^2)\Delta$. The linear change in the first term of $N$ costs $3a^3\Delta$. We conclude that
$$
        N\le N'+o(a^2)\Delta,\qquad T=T'+a\Delta .
$$
But $N'\sim4a^2/3$ and $T'\sim3a$ by (8), so
$$
       N'\left[(T/T')^3-1\right]\ge 3N'a\Delta/T'
                 =(4/3+o(1))a^2\Delta .
$$
This proves $D<D(b_{M,L'})$ whenever $\Delta>0$ along such a sequence, even for arbitrarily small positive $\Delta$. If $\Delta=0$, the equality of mass and energy forces $\nu$ to be a point mass.

Applying the argument to any hypothetical sequence of non-interval optimizers at unbounded caps proves eventual optimality and the asserted form of every optimizer.

## Width and value

For a maximizing interval put $y=L/\sqrt a$. By (8) and $E=G(0)L^2$ we have $y\to2$. For $y$ near two the reference formulas give
$$
 aD(b_{M,L})=
  \frac{y^4/12+(2/3)\sqrt a\,y^3+O(a)}
       {(1+y^2/2+\sqrt a\,y)^3}+O(a),
$$
also after one or two $y$ derivatives. Indeed all corrections from the hyperbolic functions to their large-$F$ limits are exponentially small times at most powers of $1/a$. The leading function has strictly negative second derivative at its unique maximum two. The optimizer is therefore unique for small $a$, with $y=2+O(\sqrt a)$ by the derivative estimate. Evaluating the two leading terms at two proves Theorem 1.

# 4. A smooth drift beats every single interval at cap four

## A smooth design

Take $F=15/4$, $\delta=1/64$, $k=2\pi/F$ and
$$
 h(s)=\frac{1+\delta\cos(ks)}F,\qquad
 x(s)=\int_0^s(h-h'')\,du,\qquad b(x(s))=\frac1{x'(s)} .
$$
This is admissible since $(1-(1+k^2)\delta)/F>1/4$ and $x(F)=1$. Integrating (3) gives
$$
 D=\frac{1+(3+k^2)\delta^2+(3+2k^2-k^4)\delta^4/8}
          {(1+(1+k^2)\delta^2/2)^3}
      \ \in\ (1.00002284,1.00002285).
$$
The strict inequalities can also be checked by $3.14159<\pi<3.14160$.

## A bound uniform in the width

For the single interval put $F=4(1-L)$, $t=F^2$, $A=1-L$ and
$$
 S=\frac{\sinh F}{F},\quad J=\frac{1+\cosh F}{2S},\quad R=1/S,
 \quad j=(J-1)/t,\quad r=(R-1)/t .
$$
Use continuous extensions at zero. By (4), (6) and (7) at the reference function,
$$
 \begin{aligned}
 FT&=1+(J-1)L^2,\\
 F^3N&=A^4+4A^3 L+(4+2R)A^2 JL^2\\
    &\qquad+4A L^3(t/6+JR)+J^2(2J+R)L^4/3 .
 \end{aligned}
$$
For the interior widths $0<L<1$, expand the reduced difference
$$
 \begin{aligned}
 P&=\frac{(FT)^3-F^3N}{tL^2}
     =c_2+c_3L+c_4L^2+j^3t^2L^4,\\
 c_2&=-2jrt-3j-2r,\qquad c_3=8j-2/3,\\
 3c_4&=2-14j+5r+t(2j^2+4jr)-t^2(2j^3+j^2r).
 \end{aligned} \tag{9}
$$

**Finite certificate.** On all of $0\le F\le4$, $P>1/100$. The included program **verify.py** proves this by the following finite interval test, with endpoints included. Divide $[0,4]$ into 1024 equal intervals. On each evaluate (9) with $j=V/S$, $r=-U/S$ where
$$
 U=\sum_{i=1}^\infty\frac{t^{i-1}}{(2i+1)!},\qquad
 V=\sum_{i=1}^\infty\frac{(2i-1)t^{i-1}}{2(2i+1)!},\qquad S=1+tU .
$$
Use terms through $i=17$ for each of $S,U,V$ and enlarge each sum by $10^{-18}$ in both directions. Indeed the first omitted terms are at most $16^{18}/36!$ and subsequent ratios below $1/2$. The test uses 150-bit ball arithmetic. Every lower endpoint exceeds $1/100$.

Thus $D<1$ at all interior widths. Both constant profiles give one. This proves Theorem 2.

## An independent test from the physical intervals

On the zero-drift segment $p,q$ have slopes $1,-1$ with common midpoint value $\beta=a+JL/F$. On the other segment, in the variable $s=M(x-L)$, the solutions are
$$
 p=a+\frac{L e^{-s}}{1-e^{-F}},\qquad
 q=a+\frac{L e^{s-F}}{1-e^{-F}} .
$$
Integrating (2) on these two intervals gives, with $B_0=F\beta=A+JL$,
$$
 \begin{aligned}
 FT &= A+LB_0,\\
 F^3N &= LB_0^3-t L^3 B_0/12\\
      &\qquad+A^4+3A^3L+A^2 J L^2+2A^2 JR L^2+A JR L^3 .
 \end{aligned} \tag{10}
$$
These formulas are valid also at other caps with $F=M(1-L)$.

The companion **direct.py** uses (10). Multiply the reduced difference by $S^3$ to clear the hyperbolic denominators. On setting $x=F/4$, replace $S$ and $(1+\cosh F)/2$ by their Taylor polynomials through $t^{17}$. Exact polynomial division by $tL^2$ yields degree 104 with every Bernstein coefficient on $[0,1]$ greater than $1/100$. For a power expansion $\sum a_i x^i$ of degree $n$, coefficient $k$ is $\sum_{i\le k} a_i\binom{k}{i}/\binom{n}{i}$, by the binomial theorem.

For the truncation error first cancel $tL^2$ algebraically, writing $J=1+t(d_P-d_S)/S$, $R=1-t d_S/S$ with $d_P=(\cosh F-1)/(2t)$ and $d_S=(S-1)/t$. The resulting expression for the scaled difference is polynomial in $S,d_P,d_S,t,L$. All three series values are below eight and their errors below $10^{-18}$. Summing absolute monomial bounds for the three partial derivatives on $[0,8]^3\times[0,16]\times[0,1]$ gives less than $10^9$ in total. Hence the scaled difference remains positive. This second test uses rational arithmetic throughout the sign proof.

\newpage

# 5. What remains and related results

For fixed $F$ both the numerator and the mean time in (3) depend on the shape of the drift. Concentrating the excess measure can increase both. The comparison in Section 3 changes $F$ in order to hold the excess energy fixed. Its advantage in the denominator dominates only in the large-cap estimates given here. At moderate caps the costs in (4) and (7) can compete with that advantage.

An exact formula for the best single interval alone would therefore leave a second comparison against all drift shapes. A counterexample at one cap above four, by itself, might simply raise the possible transition value. We do not claim a numerical value of the transition or that the set of optimal caps is connected.

## Sources

1. P. Reimann, C. Van den Broeck, H. Linke, P. Hänggi, J. M. Rubí and A. Pérez-Madrid, [Diffusion in tilted periodic potentials. Enhancement, universality, and scaling](https://doi.org/10.1103/PhysRevE.65.031104), Physical Review E **65**, 031104 (2002), equations (18) and (22). These expressions for speed and diffusion motivate (2). They also study enhanced diffusion near critical tilt for given potential shapes.
2. E. Heinsalu, R. Tammelo and T. Örd, [Diffusion and current of Brownian particles in tilted piecewise linear potentials](https://arxiv.org/abs/cond-mat/0402022v1), especially the critical tilt and equation (40). Their sawtooth at threshold is the two-level drift used as our benchmark, after rescaling.
3. Y. Wang and L. Tian, [Stability of periodic peakons for the Novikov equation](https://arxiv.org/abs/1811.05835v1), Lemma 4.3 and Section 4. Our extrema inequalities use their method. We include the global optimization over both extrema, the mass-dependent cubic correction, and the comparison as the circumference varies.
4. V. T. Vo, A. Dechant and K. Saito, [Inverse thermodynamic uncertainty relation and entropy production](https://arxiv.org/abs/2503.14204v3), equations (9) and (12). Their upper estimate involves stationary dissipation and a spectral gap. The design constraint here bounds the local drift directly.

Theorems 1 and 2 are proposed partial results for review. We found no previous resolution of the connectedness question in the sources checked.
