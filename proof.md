# Speed peaks in blackbody drag

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

A narrow resonance samples different parts of the thermal spectrum as the speed of a particle changes. One resonance gives one peak in the drag. Can a collection of resonances produce more peaks than there are lines?

## Question

Consider the ideal isotropic dipole model of blackbody friction in a nonequilibrium steady state. Use units with light speed, Boltzmann's constant and the reduced Planck constant one. Write $\eta>0$ for rapidity, so the speed is $\tanh\eta$. For a sharp resonance with angular frequency divided by bath temperature equal to $x>0$, use the drag magnitude
$$
 D_x(\eta)=-\int_{-1}^{1}
       \frac{u\,du}{\exp\big(x(\cosh\eta+u\sinh\eta)\big)-1}.
$$
The drag for $n$ distinct sharp resonances with fixed positive strengths is
$$
 D(\eta)=\sum_{i=1}^n c_i D_{x_i}(\eta),
 \qquad 0<x_1<\cdots<x_n,\qquad c_i>0 .
$$
All frequency-dependent factors outside the angular integral are absorbed into the strengths. The frequencies and strengths are held fixed while speed varies.

**Does $D$ always have at most $n$ strict local maxima on $0<\eta<\infty$?**

Equivalently one can count the peaks on the open speed interval $(0,1)$. There are no endpoint peaks in this count.

\newpage

## Results for review

**Theorem 1.** A single line has exactly one critical speed. It gives a nondegenerate maximum. For two lines the drag has at most two peaks. At any fixed pair of frequencies the set of positive relative strengths producing two peaks is either empty or a bounded open interval separated from zero. Both peaks occur, for example, for
$$
                       D_5+256D_{80}.
$$

**Theorem 2.** For all sufficiently large $x$ there is a unique threshold $r_c(x)>1$ for splitting into two peaks. For the pair $x,rx$ with $r>1$, some positive relative strength gives two peaks if and only if $r>r_c(x)$. As $x\to\infty$,
$$
              r_c(x)=r_*+C_* x^{-2}+O(x^{-4}),
$$
where
$$
 \begin{aligned}
 8.558667117752 &< r_* < 8.558667117753,\\
 8.401200644801 &< C_* < 8.401200644802 .
 \end{aligned}
$$
Thus the first correction at low bath temperature raises the required frequency ratio. The assertion for sufficiently large $x$ is uniform in $r>1$.

**Theorem 3.** For each $n$ there exist $n$ lines giving at least $n$ peaks. We also give a much larger finite upper bound depending only on $n$. If all $x_i$ are sufficiently small, the drag has exactly one peak for any positive strengths, uniformly in the number of lines.

![](peaks.png){width=100%}

The solid curves show the sums for the examples of Sections 8 and 9. Dashed curves show the individual contributions. The dots mark certified comparisons. The curves between the dots are numerical illustrations.

\newpage

# 1. The single-line integral

Let $C=\cosh\eta$, $S=\sinh\eta$, and $n(z)=(e^z-1)^{-1}$. The line integral can also be written
$$
 D_x=\frac1{S^2}\int_{e^{-\eta}}^{e^\eta}(C-y)n(xy)\,dy . \tag{1}
$$
This is the negative of the function $J$ in Guo et al., equation (3.6), at their dimensionless argument $x/2$ and speed $\tanh\eta$. Section 10 identifies the physical assumptions.

Integrating by parts in the original angular integral gives
$$
     D_x=\frac{x S}{2}\int_{-1}^{1}
                 (1-u^2)\frac{e^{x(C+Su)}}{(e^{x(C+Su)}-1)^2}\,du>0 .
$$
Set
$$
 Q(z)=\left(\frac{z}{2\sinh(z/2)}\right)^2,\qquad
 q(v)=Q(xe^v).
$$
The substitution $C+Su=e^v$ gives
$$
 xD_x=\frac{C A-B}{S^2},\qquad
 A=\int_{-\eta}^{\eta} q(v)\,dv,\quad
 B=\int_{-\eta}^\eta \cosh v\,q(v)\,dv . \tag{2}
$$
Here $1-u^2=2e^v(C-\cosh v)/S^2$. In particular $B'=CA'$ with primes in this section denoting rapidity derivatives. Define
$$
           G=B-\tfrac12(C+1/C)A .
$$
Differentiating (2) twice in succession gives
$$
    S^3(xD_x)'=2C G,\qquad
    G'=\tfrac12 S^2 (A/C)' . \tag{3}
$$
The first identity controls the force extrema by $G$, and the second controls the monotonicity of $G$.

\newpage

## Why there is just one peak

The positive function $q$ is decreasing and log concave. Indeed at $z=xe^v$ its logarithmic derivative is $2-z\coth(z/2)<0$, decreasing since $\sinh z>z$ for positive $z$. We next prove log concavity of $A$ directly.

Write $q_-=q(-\eta)$, $q_+=q(\eta)$ and $\lambda=-(\log q)'(-\eta)$. Then $A'=q_-+q_+$, and
$$
   A''=q'(\eta)-q'(-\eta)\le \lambda(q_--q_+),
   \qquad \lambda A\le q_--q_+ .
$$
The second inequality comes from integrating $-q'\ge\lambda q$. Thus
$$
                  AA''\le(q_--q_+)^2<(A')^2 .
$$
In particular $A/C$ is strictly log concave. It is positive inside and tends to zero at both ends, since $0<q\le1$. Its derivative changes sign exactly once, from positive to negative.

By (3), $G$ first rises from zero, then decreases strictly to a negative value and further to $-\infty$. Indeed $B\le2S$ and $A\ge\eta q(0)$, so the negative term dominates. Therefore $G$ crosses zero just once, with strictly negative slope. This proves the first assertion of Theorem 1 including nondegeneracy. The same proof applies to $q=1$, with $\lambda=0$.

## Hot bath

As $x\downarrow0$, on every compact interval of positive rapidities the function $xD_x$ and its first two derivatives tend uniformly to those for $q=1$,
$$
                 \frac{2(\eta C-S)}{S^2}.
$$
This follows from the analytic expansion of $Q$ at zero. Choose a small closed interval around the unique limiting peak, with strictly negative second derivative throughout and opposite first derivative signs at the two ends.

\newpage

For all sufficiently small $x$, each scaled line has negative second derivative on that interval and the same strict first derivative signs at its ends. By uniqueness its derivative is positive everywhere to the left and negative everywhere to the right. Adding with arbitrary positive weights gives one peak, proving the high-temperature assertion even when the line ratios are unbounded.

# 2. A speed coordinate for comparing lines

Let
$$
      t=e^{-\eta},\qquad z=xt,\qquad y=x/t=x^2/z,\qquad u=z/y=t^2 .
$$
The variable $u$ now denotes a squared Doppler factor. For fixed $x$, write
$$
   M_x(z)=\tfrac12 x^2 D_x(\eta),\qquad
   L(z)=-\log(1-e^{-z}),\qquad
   P(z)=\sum_{j\ge1}\frac{e^{-jz}}{j^2}.
$$
Since $L'=-n$ and $P'=-L$, integration in (1) gives the exact formula
$$
 \frac{M_x(z)}z=\frac{L(z)+L(y)}{1-u}
             -\frac{2}{(1-u)^2}\frac{P(z)-P(y)}y . \tag{4}
$$
In particular $D_x\to0$ at infinite rapidity. A line has a unique peak also as a function of $z$ or $t$. Its first derivative in either increasing coordinate is positive before the peak and negative after it.

Below use $\partial=z\,d/dz=t\,d/dt$ along a fixed line. Then $\partial y=-y$ and $\partial u=2u$. The quantity
$$
                   H=z M_x''(z)
$$
will control the comparison. The log curvature $\partial^2\log|H|$ is unchanged if the line is multiplied by a positive constant or expressed as a function of $t$ using $t\,d^2 M_x(xt)/dt^2=xH$.

\newpage

# 3. Two lines at arbitrary frequencies

**Curvature lemma.** Put $z_0=45/64$, $z_1=11/8$. Every peak is at $t<1/4$ and $z<z_0$. Throughout $0<t\le1/4$ the following assertions hold.

1. $H<0$ for $z\le z_1$.
2. For $z\le z_0$ we have $\partial^2\log|H|>-7/2$.
3. For $z\ge z_1$ every zero of $H$ satisfies $\partial H>0$, and wherever $H>0$ we have $\partial^2\log H<-7/2$.

We defer the proof to Sections 4–5.

## Reducing the count to a slope difference

Represent the two line shapes as functions of $t$. If they have the same peak, any positive mixture has only that peak. Otherwise order the two functions $U,V$ by their peak locations $t_1<t_2$ in this coordinate. On the interval $(t_1,t_2)$ we have $U'<0<V'$, and outside it the two derivatives have the same strict sign except at their respective peaks. Consider the mixture $U+wV$ with $w>0$. Its critical points satisfy
$$
                        w=W(t)=-U'(t)/V'(t).
$$
This ratio starts at zero and tends to infinity. Define
$$
       a_F=-t F''/F',\qquad B_F=\partial\log |t F''|
$$
for $F=U,V$ where defined. Then
$$
        \partial\log W=a_V-a_U=:g,\qquad
        \partial a_F=a_F(B_F+a_F). \tag{5}
$$
The first formula for $g$ is valid even where a second derivative vanishes. The peaks are nondegenerate, so $g>0$ near both ends. Note that inverting the relative strength if the two lines are relabeled preserves the property of forming one bounded interval away from zero.

\newpage

Throughout $(t_1,t_2)$ the line $V$ is before its peak and hence its own $z$ is below $z_0$. Thus $V''<0$ and $a_V>0$. Wherever $U''\le0$, $a_U\le0$ so $g>0$. If $U''$ ever becomes positive it stays positive for the rest of this interval by the direction of the zeros in the lemma.

On this last subinterval $a_U>0$ and
$$
 \begin{aligned}
   \partial g &=(a_V+a_U+B_V)g+a_U(B_V-B_U),\\
   \partial(B_V-B_U)&>0 .
 \end{aligned}\tag{6}
$$
The second inequality uses the strict separation of the log curvatures. Multiply the first equation by the positive integrating factor for its homogeneous part, with $\log t$ as independent variable. The derivative of the resulting multiple of $g$ has the sign of $B_V-B_U$. It can switch only from negative to positive and any switch is simple.

It follows that either $g$ is nonnegative throughout, with at most one zero, or $g$ is negative on exactly one interval and has a simple zero at each of its two endpoints. In the nonnegative case $W$ increases strictly and there is just one peak for every $w$. In the other case $W$ increases, decreases and increases again. Its local minimum and maximum values are positive and finite. For strengths strictly between these two values the three simple intersections with $w$ yield two maxima separated by a minimum. At an endpoint strength the tangency gives no local extremum of the mixture, and there is only one peak.

This proves the two-line count and the assertion about the set of splitting strengths. Section 8 gives the finite example.

## Why the direction of speed is immaterial

The coordinate $t$ decreases with rapidity. This reverses the order of the critical points without changing their types. In particular the comparison uses the earlier peak in $t$, which need not belong to the lower resonance frequency.

\newpage

# 4. Certifying the curvature comparison on a compact domain

This section uses the program **boxes.py**. We give the functions, error bounds and domain partition explicitly. The only unbounded part remaining after this calculation, $z\ge16$, is treated analytically in Section 5.

## Tests

Work in $0<u\le1/16$, $0<z\le16$. The peak location follows by checking the sign $M_x'<0$ on
$$
  \{u=1/16,\ 0<z\le z_0\}
         \quad\text{and}\quad \{z=z_0,\ 0<u\le1/16\}.
$$
Indeed the first of $t=1/4$ or $z=z_0$ reached as $t$ increases from zero lies on one of these two sides. By Section 1 the peak occurs strictly earlier.

For the other tests put $v=1-u$ and evaluate
$$
   F=v^3 M_x',\quad H_0=v^4 H,\quad
   H_1=v^5\partial H,\quad H_2=v^6\partial^2 H .
$$
Use the sign of
$$
                  E=H_0(H_2+\tfrac72 v^2 H_0)-H_1^2,
$$
which is that of $\partial^2\log|H|+7/2$ when $H$ is nonzero.

- For $z\le z_0$ require $H_0<0$ and $E>0$.
- For $z_0\le z\le z_1$ require $H_0<0$.
- For $z_1\le z\le16$ accept $H_0<0$ directly. Otherwise require $E<0$ and at least one of $H_0>0$, $H_1>0$. This forces the correct crossing direction even on cells containing a zero.

Every accepted inequality is strict over the full cell.

\newpage

## Evaluating the derivatives

Use the variables
$$
     Z=L(z),\qquad Y=L(y),\qquad W=(P(z)-P(y))/y,\qquad
     p(s)=s/(e^s-1).
$$
In this section $W$ is an auxiliary variable for (4). Put $G=M_x/z$. To obtain the four rows in the program start with $M_x'=G+\partial G$, then apply $\partial$ three times before multiplying by the indicated powers of $v$. The rules are
$$
 \begin{aligned}
  &\partial Z=-p(z),\qquad \partial Y=p(y),\qquad
           \partial W=W-uZ-Y,\\
  &s p'(s)=p(s)(1-s-p(s)).
 \end{aligned} \tag{7}
$$
Derivatives of $p(y)$ carry a minus sign at each application of $\partial$. For example
$$
 F=-4(1+u)W+v[(3u+1)Z+(u+3)Y]+v^2(p(y)-p(z)).
$$
In the three other rows $Z$ occurs only multiplied by $u$. The symbolic check in **identity.py** compares all four implemented rows with this recursion.

## Removing small-argument cancellations

When $0<y\le1$ use $u,y$ as independent coordinates, $z=uy$, and put
$$
       l(s)=L(s)+\log s,\qquad
       m(s)=s^{-1}\int_0^s l(a)\,da.
$$
Both extend to zero with value zero. Both increase since $l'(s)=1/s-n(s)>0$. Also
$$
       P(s)=P(0)+s(\log s-1-m(s)),\qquad P(0)=\pi^2/6 .
$$
The rows are unchanged if $Z,Y,W$ are replaced by
$Z+\log y,\ Y+\log y,\ W+v\log y$, by direct cancellation. The program uses the resulting expressions
$$
          l(z)-\log u,\qquad l(y),\qquad
          u\log u+v-u m(z)+m(y).
$$

\newpage

Use endpoint values for $l,m$ and the decreasing function $p$. When an interval for $u$ touches zero, only $u\log u$ is needed and it is bounded by its endpoint values. The derivative sign on this part of the side is checked only for $u=1/16$.

## The rest of the compact check

For $y\ge1$ use $z,w=1/y$ with $u=zw$. The initial $w$ intervals have endpoints
$$
                  0,\ 1/64,\ 1/32,\ 1/16,\ 1/8,\ 1/4,\ 1/2,\ 1 .
$$
The three ranges of $z$ are those of the curvature tests. For the side tests use $z=z_0$ or, for the hyperbola $zw=1/16$, $z\in[1/16,z_0]$. Intervals wholly outside the required region or missing that hyperbola in its side test can be dropped. Intersect the bounds on $u$ with $[0,1/16]$.

The functions $L,P,p$ decrease, so their endpoint bounds suffice. For a $z$ cell starting at zero the program first subdivides to an upper endpoint $b<1/8$. Only $zL(z)$ is needed to form $uZ=wzL(z)$ there. It is bounded above by $b\log(2/b)$ from $1-e^{-z}\ge z/2$ and monotonicity of $z\log(2/z)$ in this range. The program uses twice this bound.

For $w\le1/64$ the values $L(y),P(y),p(y)$ and the first three logarithmic derivatives of $p(y)$ in absolute value are below $10^{-15}$. Indeed $L(y),P(y)\le2e^{-y}$, $p(y)\le2y e^{-y}$, and applying (7) through order three bounds all these derivatives by $32 y^4 e^{-y}$ there.

The program bisects a coordinate when a test is inconclusive. At 128-bit precision all tests passed on 197167 accepted cells, including the two side checks. The choice of split direction is for efficiency. The enclosures and coverage use dyadic endpoints and outward rounded ball arithmetic.

\newpage

# 5. Large arguments in the curvature lemma

On $z\ge16$, $0<u\le1/16$, write $w=1/z$ in this section only. Put
$$
 \begin{aligned}
 U&=e^z(L(z)+L(y)),\qquad V=e^z(P(z)-P(y)),\\
 J&=e^z M_x(z)/z=(1-u)^{-1}U-2wu(1-u)^{-2} V .
 \end{aligned}
$$
We will use the bounds
$$
 \begin{gathered}
           J>9/10,\quad |J|<2,\quad |\partial J|<1,\\
 |\partial^2 J|<1,\quad |\partial^3 J|<2,\quad |\partial^4 J|<5 .
 \end{gathered}\tag{8}
$$

To verify them, $U-1,V-1$ and their first four logarithmic derivatives have absolute value below $1/50$, where the derivatives mean repeated applications of $\partial$. Indeed use the exponential series for $L,P$. For the arguments $z$ after removing the leading constant, the terms with index $m\ge1$ are bounded with all these derivatives by
$$
                   \tfrac32 (mz)^4 e^{-mz}.
$$
The factor follows by bounding the fourth derivative polynomial by $a^4+6a^3+7a^2+a$ for $a=mz\ge16$, which also suffices for the lower orders. Summing by the ratio bound $16 e^{-16}$ gives less than $0.012$.

For the arguments $y$ we have $y\ge16 z\ge256$. All derivatives of the exponent $z-my$ through order four are bounded by $(17/16)my$. The same polynomial bound at this larger argument gives $2(my)^4 e^{-15my/16}$ for the differentiated terms. Their sum is below $0.001$.

\newpage

By geometric expansion the derivatives of order $j=0,\ldots,4$ of the two multipliers in $J$ have combined absolute values at most
$$
   B_j=\sum_{m\ge0}(2m)^j 16^{-m}
         +\frac2{16}\sum_{m\ge1} m(2m-1)^j16^{-m},
$$
using $0^0=1$. Here $\partial u=2u$ and $\partial w=-w$. Thus
$$
           |\partial^j J|\le B_j+
                    \frac1{50}\sum_{i=0}^j\binom ji B_i .
$$
The five bounds are respectively less than $1.10,0.18,0.38,0.93,2.76$, as follows by differentiating geometric series. Also
$$
 J\ge 1-\frac1{50}-\frac{2}{16^2}
                         \left(\frac{16}{15}\right)^2\frac{51}{50}>9/10 .
$$
This proves (8).

## Completing the comparison

Since $H=(\partial^2+\partial)(M_x/z)$, we get
$$
 H=e^{-z}z^2 R,\qquad
 R=(1-2w)J+(w^2-2w)\partial J+w^2\partial^2J .
$$
In particular
$$
   R\ge \tfrac78\cdot\tfrac9{10}-\tfrac18-\tfrac1{256}>\tfrac35,
              \qquad |\partial^2 R|<4.
$$
For the latter inequality, the terms from the three products are bounded respectively by
$1+4w+4w$,
$4w+8w+2w+4w^2$ and
$(5+8+4)w^2$ using (8) and $0<w\le1/16$.
Consequently
$$
            \partial^2\log H\le-z+|\partial^2 R|/R<-7/2 .
$$
This finishes the curvature lemma and the all-temperature peak bound for two lines.

\newpage

# 6. A frequency ratio for the onset of two peaks

At low bath temperature $x\to\infty$. Use the common coordinate $z=xt$ and consider
$$
               M_x(z)+w M_{rx}(rz),\qquad w>0,\quad r>1 .\tag{9}
$$
This corresponds to the relative coefficient $wr^2$ in front of $D_{rx}$ in the original problem. On compact subintervals of $0<z<\infty$, (4) gives
$$
 \begin{aligned}
 M_x(z)&=f(z)+x^{-2}j(z)+O(x^{-4}),\\
 f(z)&=zL(z),\qquad j(z)=z^3 L(z)-2z^2P(z).
 \end{aligned} \tag{10}
$$
This expansion holds with any fixed number of derivatives in $z$. The dependence is smooth up to $\epsilon=x^{-2}=0$. In fact $L(1/(\epsilon z)),P(1/(\epsilon z))$ and all their derivatives extend by zero for $\epsilon\le0$ near any fixed positive $z$.

## Limiting line

Let $\ell=\log2$, $p(z)=zn(z)$ and $v(z)=z+p(z)$. Then
$$
      f'=L-p,\quad f''=n(v-2),\quad
      \partial p=p(1-v),\quad\partial v=v(1-p).
$$
Thus $v$ increases from one to infinity. The inflection point $b$ is given by $v(b)=2$. Since $v(\ell)=2\ell<2$, we have $\ell<b$. Also $f'(\ell)=0$ and $f'$ tends to zero from below at infinity. Hence $\ell$ is the unique peak and is nondegenerate.

For $0<z<\ell$ or $b<z<\infty$ write
$$
       a(z)=-\frac{z f''}{f'},\qquad
       B(z)=1+\frac{z f'''}{f''}
            =1-v+\frac{v(1-p)}{v-2}.
$$

\newpage

## Matching the two branches

The function $a$ is positive and increases strictly from zero to infinity on each of these two intervals. Moreover
$$
 \partial B(z)>-2.12 \quad(0<z<\ell),\qquad
 \partial B(z)<-2.36 \quad(z>b). \tag{11}
$$
For the proof,
$$
 -\frac{\partial B}{v}
     =1-p+\frac{2(1-p)^2}{(v-2)^2}-\frac{p(v-1)}{v-2}
     =1-2p+\frac{2(1-p)^2}{(v-2)^2}-\frac{p}{v-2}.
$$
On the lower branch $1<v<1.4$ and $0.69<p<1$. The first expression is positive and gives
$$
   -\partial B<1.4\left(0.31+\frac{2(0.31)^2}{(0.6)^2}
                             +\frac{0.4}{0.6}\right)<2.12.
$$
On the upper branch use the second expression. The following bounds use monotonicity of $p,v$, testing $v$ at $1.59,2.23,2.8$ respectively.
$$
 \begin{array}{c|ccc}
 v&(2,2.5]&[2.5,3]&[3,4]\\ \hline
 \text{upper bound on }p &0.41&0.27&0.20
 \end{array}
$$
Insert each upper bound for $p$, then the largest $v-2$ in the range, since the resulting expression decreases as a function of $v-2$ there. Multiplication by the lower bound on $v$ gives more than $2.36$ in each case. For $v\ge4$ complete the square in $1/(v-2)$ to obtain
$$
        -\partial B\ge4\left(0.6-\frac{0.2^2}{8(0.8)^2}\right)>2.36 .
$$
This proves (11), and $\partial B<0$ on both branches.

\newpage

The endpoint values of $a$ follow from $f'\sim-\log z$ at zero, the simple zeros of $f'$ at $\ell$ and of $f''$ at $b$, and $a(z)=z-1+O(1/z)$ at infinity. To prove monotonicity, $\partial a=a(a+B)$ by (5). Any zero of $a+B$ has strictly negative logarithmic-coordinate derivative by (11) and the lower-branch sign calculation. It would then stay negative to the right, contradicting the divergence of $a$ there. Thus $\partial a>0$ throughout both branches.

For each $u\in(0,\ell)$ let $Y(u)>b$ be the unique upper-branch argument with $a(Y(u))=a(u)$. Consider
$$
                         \rho(u)=Y(u)/u .
$$
This ratio tends to infinity at both ends. Differentiating the matching condition gives
$$
       \frac{d\log\rho}{d\log u}
          =\frac{B(u)-B(Y(u))}{a(Y(u))+B(Y(u))} . \tag{12}
$$
At a zero of this derivative, $d\log Y(u)/d\log u=1$. Thus the numerator has strictly positive derivative in $\log u$ by (11). Since an interior minimum exists, this proves that it is unique and nondegenerate. Denote the minimizing pair by $(u_*,v_*)$ and set $r_*=v_*/u_*$.

For the limiting two-line mixture $f(z)+w f(rz)$ the peaks of the individual lines lie at $\ell,\ell/r$. On the interval between them the slope difference in (5) is $a(z)-a(rz)$ using the same expression for $a$ also below $b$ on the descending side. It is positive for $rz\le b$. For $rz>b$ it is negative precisely when $r>\rho(z)$. Thus $r_*$ separates the frequency ratios admitting splitting from those that do not.

\newpage

# 7. Passing the splitting criterion to finite temperature

Write $\epsilon=x^{-2}$ and use $a_x(z)=-z M_x''(z)/M_x'(z)$ for the exact slope quantity. Let $\ell_x$ be the peak of $M_x$. By (10), nondegeneracy and the single-line result,
$$
                         \ell_x=\ell+O(x^{-2})
$$
smoothly in $\epsilon$. The function $x\mapsto\ell_x/x$ therefore decreases strictly for all sufficiently large $x$. For these $x$ the higher frequency peaks first in the coordinate $t$, for every $r>1$.

By Section 3, splitting is possible precisely when
$$
  g(z,r,\epsilon)=a_x(z)-a_{rx}(rz)<0
   \quad\text{somewhere on}\quad \ell_{rx}/r<z<\ell_x . \tag{13}
$$
This uses the ratio of the two derivative magnitudes. Exchanging which component has unit coefficient only inverts the variable strength.

## Local threshold

At $(u_*,r_*,0)$ we have
$$
           g=0,\quad g_z=0,\quad g_{zz}>0,\quad
           g_r=-u_*a'(v_*)<0 .
$$
Indeed $g(u,\rho(u),0)=0$, so the first two derivative assertions in $z$ follow from the strict nondegenerate minimum in (12). All these points are away from derivative zeros of the constituent lines. The implicit function theorem applied to $(g,g_z)$ gives smooth functions $u_c(\epsilon),r_c(\epsilon)$ solving both equations. Locally $g$ has a strictly convex minimum in $z$ with value decreasing strictly in $r$. Therefore (13) holds in that neighborhood exactly for $r>r_c(\epsilon)$. We also denote this threshold by $r_c(x)$ in terms of $x$.

\newpage

## Ruling out further thresholds

First restrict to $1<r\le R$ for any fixed $R>r_*$. In searching for $g\le0$ one must have $M_{rx}''(rz)>0$, since $a_x(z)>0$ while $M_{rx}'(rz)<0$. The curvature lemma then requires $rz>z_1$. Thus the arguments lie in a fixed compact subset of the positive real axis and are separated from the higher line's peak in its own argument.

If $\epsilon\to0$ along such a sequence, pass to converging $z,r$. The limit cannot have $z=\ell$, since $a_x(z)$ would diverge to positive infinity while $a_{rx}(rz)$ stays bounded, by (10). Nor can $rz=b$ in the limit since the higher line's slope quantity would tend to zero while the lower line's is strictly positive. Hence any limit for $g\le0$ satisfies
$$
                  0<z<\ell,\qquad rz>b,\qquad r\ge\rho(z).
$$
For $r\to r_*$ the limit must be $z=u_*$. This proves that near $r_*$ no points outside the local comparison can produce another negative interval as $\epsilon\to0$. It also excludes splitting uniformly on closed ratio ranges below $r_*$ separated from it, including ratios approaching one. On a compact ratio range strictly above $r_*$, $g(u_*,r,0)<0$ uniformly, giving splitting for all sufficiently small $\epsilon$.

Finally consider $r\to\infty$, $x\to\infty$. Use the same test point $z=u_*$. The lower line's slope quantity stays bounded. For the upper line at argument $s=ru_*$ set $t=u_*/x$ and use the representation of Section 5, $M_{rx}(s)=s e^{-s}J$. By (8)
$$
           a_{rx}(s)=s+O(1)
$$
uniformly, by differentiating this expression twice. Thus (13) holds for all such sequences. These alternatives prove the claimed uniformity in $r$.

\newpage

## First correction

Set
$$
      A(z)=-z\left(\frac{j'(z)}{f'(z)}\right)' .
$$
Equation (10) gives $a_x(z)=a(z)+\epsilon A(z)+O(\epsilon^2)$ near either matching argument. The upper line has perturbation parameter $\epsilon/r^2$. Differentiating $g=0$ along the local threshold, the term containing the change in the minimizing argument drops out since $g_z=0$. This yields
$$
 C_*=\frac{r_*\big(A(u_*)-A(v_*)/r_*^2\big)}
                    {v_*a'(v_*)}. \tag{14}
$$
Smooth dependence gives the stated $O(x^{-4})$ remainder.

# 8. Certified constants and an example

The program **verify.py** checks the elementary bounds in (11). For the matching equations it takes
$$
 \begin{aligned}
     u_-&=0.39969289401845757073609,\\
     u_+&=0.39969289401845757073610 .
 \end{aligned}
$$
For each endpoint it brackets the unique $Y(u)$ in $[3,4]$ by 116 sign-checked bisections on $a(v)-a(u)$ using 196-bit Arb ball arithmetic. It verifies
$$
                 B(u_-)-B(Y(u_-))<0<B(u_+)-B(Y(u_+)).
$$
Consequently (12) puts $u_*$ between the two endpoints. Since $Y(u)$ increases, it also bounds $v_*$. Substituting these enclosures in $v_*/u_*$ and (14), using $v_* a'(v_*)=a(v_*)[a(v_*)+B(v_*)]$, gives the certified numbers in Theorem 2. In particular $C_*>0$. The limiting weight in (9) at the tangency is
$$
                -f'(u_*)/(r_* f'(v_*))=0.421110167102\ldots .
$$

\newpage

## Two peaks at finite frequencies

In (9) use $x=5$, $r=16$, $w=1$. Equation (4) gives the following strict enclosures, with the function in (9) denoted by $M$.
$$
 \begin{array}{c|rr}
   z&\text{lower bound on }1000M & \text{upper bound on }1000M\\ \hline
 0.02&492&493\\
 0.05&627&628\\
 0.30&439&440\\
 0.65&466&467\\
 1&442&443
 \end{array}
$$
Each interval between two successive low samples, $[0.02,0.30]$ and $[0.30,1]$, contains a strictly larger interior value. Analyticity and nonconstancy make each interior maximum strict. By Section 3 these are the only two peaks. This completes Theorem 1.

# 9. General finite spectra

## At least as many peaks as lines can occur

The function $f(z)=zL(z)$ is positive and tends to zero at both zero and infinity. Fix $n$. In the sum
$$
                          \sum_{j=0}^{n-1} f(R^j z)
$$
take the $n$ arguments $z=\ell R^{-j}$, at which the sum is at least $f(\ell)$. Separate these by testing also at the $n+1$ points $z=\ell R^{1/2-j}$, $j=0,\ldots,n$. At each of these latter points every term tends to zero as $R\to\infty$.

First fix a sufficiently large $R$ to make all these comparisons strict. Then replace each $f(R^j z)$ by $M_{R^j x}(R^j z)$ with $x$ sufficiently large for (10) to preserve the strict comparisons. All points are then in $0<z<x$. These shapes form a positive mixture after rescaling. The same interior maximum argument as above gives at least $n$ strict peaks.

For a concrete three-line instance, take $x=5$, $R=32$, $n=3$. At $z=\ell R^{-i/2}$ for $i=-1,0,1,2,3,4,5$, the sum of the three scaled lines is below $0.37$ for odd $i$ and above $0.46$ for even $i$, checked in **verify.py**. Thus this example has at least three peaks.

\newpage

## A finite upper bound for each line count

Here is one coarse bound requiring no compactness restriction on frequencies or strengths. Put
$$
              m=25^n,\qquad
              N=m\left(1+\sum_{k=1}^m k(k+7)\right).
$$
The number of stationary points of $D$ is at most $N$. This bound leaves a wide gap to the proposed number of maxima.

Use the linear identities (2) and (3) with
$$
          q(v)=\sum_i(c_i/x_i)Q(x_i e^v),\qquad
          \Phi(\eta)=q(\eta)+q(-\eta)=A'(\eta).
$$
Then $D=(CA-B)/S^2$. If $D'$ has $k$ distinct zeros, $G$ has those zeros and $G(0)=0$. Rolle's theorem and (3) give at least $k$ positive zeros of $C\Phi-SA$. Its derivative is $C(\Phi'-A)$, so $\Phi'-A$ has at least $k-1$ positive zeros, and it vanishes also at zero. Hence
$$
                             \Phi''-\Phi
$$
has at least $k-1$ positive zeros. This last function is not identically zero. It tends to $-\sum_i c_i/x_i$ at infinity by the limits of $Q$ and its first two logarithmic derivatives.

In the variable $t=e^{-\eta}$, the $2n$ arguments are $z_i=x_i t$ and $z_{i+n}=x_i/t$. Each summand of $\Phi''-\Phi$ is a multiple of
$$
             \big[(z\,d/dz)^2-1\big]\frac{z^2 e^{-z}}{(1-e^{-z})^2}.
$$
After multiplication by $(1-e^{-z})^4$ this is a polynomial of degree at most four in $z$ and at most four in $e^{-z}$. Therefore multiplying the sum by $t^4\prod_{i=1}^{2n}(1-e^{-z_i})^4$ gives at most $5^{2n}$ terms of the form
$$
             p(t)e^{a t+b/t},\qquad \deg p\le8.
$$

\newpage

Select a maximal linearly independent subfamily of these terms and order it arbitrarily. Write its size as $l\le m$. Every initial Wronskian of size $k$ is nonzero as an analytic function. To see this at any interior point, take linear combinations to get distinct orders of vanishing in the Taylor series there. This elimination terminates by finite dimension and analytic independence. The leading coefficient of the Wronskian is then a product of nonzero leading coefficients and the Vandermonde determinant of the orders.

The $j$th derivative of a term has the form $t^{-2j}p_j(t)e^{a t+b/t}$ with $\deg p_j\le8+2j$, by induction. Removing exponentials from columns and powers of $t$ from rows leaves a Wronskian polynomial of degree at most
$$
                    \sum_{j=0}^{k-1}(8+2j)=k(k+7).
$$
Split $(0,1)$ at the distinct zeros of all these initial Wronskians, at most $\sum_{k=1}^m k(k+7)$ points.

On each remaining interval every nonzero linear combination has at most $l-1$ zeros. For completeness divide by the first function, which never vanishes there, and differentiate. For functions $f_1,\ldots,f_k$ the Wronskian of $(f_i/f_1)'$, $2\le i\le k$, is the original Wronskian divided by $f_1^k$, by the product rule. Hence the derivative family again has nonvanishing initial Wronskians. Induction and Rolle prove the bound. A constant quotient is immediate.

Counting also the splitting points gives at most $N-1$ distinct zeros of $\Phi''-\Phi$. This proves the stationary point bound and completes Theorem 3. The argument treats arbitrary finite selections of zeros, so it also excludes accumulation at an endpoint.

## Remaining question

Section 3 relied on comparing a line before its maximum with a single other line after its maximum. For three or more lines the logarithmic curvature of a positive sum can differ from those of its terms. The argument for two lines therefore leaves open how many additional extrema the combined spectrum can produce.

\newpage

# 10. Checks and physical source

## Checks

The finite interval calculation in Section 4 and the large-argument estimates in Section 5 give a uniform result for the exact drag. The symbolic program checks the logarithmic derivative recursion for the four interval rows including cancellation in the $y\le1$ region. It also evaluates the geometric moments in the large-argument bounds. The second interval program checks the constants in the limiting comparison and the finite two-peak example.

Independent numerical checks use the exponential series for the limiting line, the integral in (1) for the finite line and a range of points for the scaled derivative formulas. The checks on finite grids do not give bounds between samples. The continuum comparison uses full interval enclosures plus the analytic estimates.

## Source and conventions

X. Guo, K. A. Milton, G. Kennedy, W. P. McNulty, N. Pourtolami and Y. Li, [Energetics of quantum vacuum friction. II: Dipole fluctuations and field fluctuations](https://arxiv.org/abs/2204.10886v1), Sections III A–C.

We use their steady-state condition in (3.4), the isotropic velocity factor (3.6) and the sharp positive resonance idealization in (3.16)–(3.17). Their radiation variable is half of ours. For rapidity $\eta$, their Doppler endpoints are $e^{-\eta}$ and $e^\eta$, and their denominator $\gamma_{\rm Lorentz}^2 v_{\rm speed}^2$ is $\sinh^2\eta$. The signed force in their convention opposes the motion. We count maxima of its magnitude.

Their (3.7) gives an equivalent exact formula in terms of logarithms and dilogarithms. They illustrate the intermediate-speed maximum for a single line in Figure 3 and use (3.12) to obtain the leading cold-line location, corresponding to $z=\log2$ here. The present question concerns positive sums of these line responses and the number of speed peaks at fixed bath temperature.

All claims refer to the specified line model. They do not address finite damping, a speed-dependent change of line strengths or the general force away from steady state.
