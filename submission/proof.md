# One bilayer at every composition

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. PC-90404, 19 December 2026.

## The result

Take the periodic screened electrolyte model in [PC-90404](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90404). Keep the mean ion filling $1/4$ but prescribe **any** slow material fraction $0<f<1$. Write $e=2h\ge\log 4$, finite. Let $C(e,f)$ be the infimum of resistance per length over all positive periods and all finite stacks at that fraction. Let $B(e,f)$ restrict the infimum to one layer of each material.

**Theorem.** At every such contrast and composition,
$$
                    C(e,f)=B(e,f).
$$
The critical contrast $3.063197<e_*<3.063198$ of [1] is the same for all compositions.

1. If $e<e_*$, the value is strictly below $1+3f$. There is a unique optimal bilayer period. Up to translation and null sets, **all** finite optimizers repeat that bilayer an integer number of times.
2. In this regime $C$, the two optimal layer widths and their sum are jointly real analytic in $(e,f)$, with local continuation at $e=\log4$. Moreover $C_{ff}>0$. Section 7 gives the curvature in terms of the stationary cell. The optimal period diverges as $e\uparrow e_*$, uniformly on compact subintervals of $0<f<1$.
3. If $e\ge e_*$, then $C=1+3f$. No finite stack attains it. At the pure endpoints the values are always 1 and 4.

At $f=1/2$ the equality of infima and the uniqueness of the improving bilayer period are due to Bo Chen [2]. We use his field normalization and global critical-point argument. The bound on the two support prices at equal material fractions does not cover all fractions. We replace it by a weighted restriction, retain a positive moment in the Hessian and certify the resulting two-variable test globally. No interpolation between sampled fractions is involved. The finite equality argument extends our review [3].

\newpage

# 1. Model and supporting prices

Let $s(x)\in\{0,1\}$ be piecewise constant on a circle of length $L$, with finitely many layers. The slow fraction is the average of $s$. Put
$$
 z=u+(1-2s)h,\quad c(z)=\frac1{1+3\exp z},\quad
 g(z)=\frac{1/4-c(z)}{3/16},\quad G(z)=\frac{16}3\log\frac{1+3\exp z}{4}-4z .
$$
Use $u''=g(z)$ with continuous $u,u'$ and minimize the average of $4^s\rho(c(z))$, where $\rho(c)=3/[16c(1-c)]$. There are no interface costs. Since $G'=g$ and $g'>0$, minimizing the periodic integral of $|u'|^2/2+G(z)$ gives the unique equilibrium: truncate to $[-h,h]$ for compactness, then use strict convexity. The weak equation gives the stated regularity. With both materials present $-h<u<h$ by the strong minimum principle applied to $u+h,h-u$ with positive divided-difference coefficients. Integration gives mean filling $1/4$.

Fix $e$. Close the set of bilayer points (fraction, average resistance), adjoining $(0,1),(1,4)$. This set is compact by the bounds on $z$. Take the lower boundary of its convex hull at $f$ and any supporting line
$$
 \ell(v)=(1-\alpha)(1-v)+(4-\beta)v=a+mv,\qquad m=3+\alpha-\beta .
$$
The pure points give $\alpha,\beta\ge0$. We claim the strict restriction
$$
                 \frac85\alpha+\frac{21}{10}\beta<1. \tag{1}
$$

Indeed, add $\frac{8b}{3}(c-1/4)$ to each local excess $a_i(\rho(c)-1)$ over the neutral value, where $a_i=1,4$ in the fast and slow phases. This leaves its mean unchanged. For $a_i=b$ the result is nonnegative by convexity and $\rho'(1/4)=-8/3$. For $(a_i,b)=(1,4),(4,1)$ take tangents to the adjusted functions at $13107/100000,398/1000$ respectively. At $c=0,1$ both values of the first tangent exceed $-5/8$ and both of the second exceed $-10/21$ by rational substitution (audit.py). Hence the same inequalities hold with fixed positive margins throughout. They persist for limits and mixtures. Thus
$$
 (1-f)\alpha+f\beta<\min\{(5/8)(1-f),(10/21)f\}.
$$
Divide by the minimum. The coefficients on the left are at least $8/5$ and $21/10$, giving (1) even arbitrarily near a pure phase.

\newpage

# 2. Why the line bounds every stack

We recall the replacement argument from [1, §§4–7] and [2, §1], including its equality condition. Equation (1) places $m$ in $[7/4,17/4]$. For each potential define $A,B$ by
$$
 4^s\rho(c(z))-ms=A(u)+B(u)g(z),\qquad s=0,1.
$$
Then $A\ge a$: choose the fraction for which the averaged acceleration vanishes at this $u$. In the limit of vanishing bilayer period the potential converges uniformly to that constant by bounded second derivative and strict monotonicity of the averaged acceleration. Apply the line bound. Also $B'>0$: multiplying by $256kt^2(k^2-1)/3$ with $k=\exp h\ge2,\ t=3\exp u$ gives
$$
\begin{aligned}
 &6k(k^2-4)t^4+[3k^4+(16m-27)k^2-12]t^3\\
 &+[12k^4+(27-16m)k^2-3]t+6k(4k^2-1).
\end{aligned}
$$
All coefficients are nonnegative over the indicated range and the constant is positive.

Cut the potential at its zero slopes. There are finitely many, by strict acceleration signs on the open layers. On each excursion orient the path from the lesser potential $u_0$ to the greater $u_1$; let $v=|u'|$. Integrating $Bu''$ by parts, the integrated excess over the supporting line is
$$
 \int_{u_0}^{u_1}\left[\frac{A(u)-a}{v}-B'(u)v\right]du.
$$
It decreases strictly in the speed at each interior potential. Integrate $d(v^2)/du=2u''$ from the respective ends. The speed squared is at most
$$
 2\min\{G(u+h)-G(u_0+h),\,G(u-h)-G(u_1-h)\}.
$$
The two expressions inside the minimum increase and decrease strictly, respectively. The bound is attained by the fast phase up to their intersection and slow thereafter. Both endpoint zeros are simple, so the lengths are finite. Reflection makes a bilayer, of nonnegative excess by the line bound, irrespective of its new fraction.

Thus every original excursion has nonnegative excess. Equality forces equality of the speeds everywhere by continuity. The differentiated equation then forces these same materials on the two subintervals. This will turn uniqueness of a bilayer contact into a classification of arbitrary optimal stacks.

\newpage

# 3. Field chart and the thick line

Use indices $i=+,-$ for fast, slow, signs $\sigma_i=1,-1$ and prices $\alpha_i=\alpha,\beta$. Set
$$
 F_i(q)=G(\sigma_i q),\quad g_i(q)=F_i'(q),\quad
 H(z)=\frac{27\exp z+6-\exp(-z)}{64},
$$
$$
 L_+(q)=H(q),\qquad L_-(q)=-4H(-q).
$$
Both $L_i$ increase strictly. In one bilayer reflection about either center preserves the equilibrium. On the increasing half cell the peak slope $V$ occurs at the interface. Put $X_+=X,\ X_-=e-X$ for the two mismatch magnitudes there, $E_i=F_i(X_i)$ and $T=V^2/2$. The first integrals at slope $tV$ give
$$
 F_i(q_i(t))=E_i-(1-t^2)T,\quad
 0<X<e,\qquad 0<T<\min_i E_i. \tag{2}
$$
Conversely every point of (2) gives a bilayer by integrating to both centers and reflecting. Write $\langle\cdot\rangle$ for integration in $0<t<1$. Define
$$
 D_i=\langle 1/g_i(q_i)\rangle,\quad D=D_++D_-,\quad
 F=D_-/D,\quad J=\sum_i\langle L_i(q_i)\rangle.
$$
The full widths are $2VD_i$ and the fraction is $F$. Since $\rho(c(z))-1=g(z)H(z)$, changing variables from length to slope gives the half-cell excess divided by $V$:
$$
 \Phi=J+\alpha D_++\beta D_-=\sum_i\langle h_i(E_i-(1-t^2)T)\rangle,
 \quad h_i=(L_i+\alpha_i/g_i)\circ F_i^{-1}. \tag{3}
$$
The line is below every bilayer exactly when $\Phi\ge0$.

**Threshold input.** We use the switch comparison of [1, §§9–14]. For clarity we give its scope and numerical checks on the next page. If both widths tend to infinity, the center mismatches tend to zero (compare inside each layer with decaying exponentials of rate $\sqrt{\min_{[-e,e]}g'}$). Their first integrals imply $E_+,E_-\to T_0$, the common energy at the unique balanced split. Thus $VJ$ tends to the isolated-interface excess by bounded convergence, at **every** fixed interior fraction. In particular $1+3f$ is approached.

\newpage

## The comparison used from [1]

For $x_i(v)=F_i^{-1}(v^2/2)$ set
$$
 W(v)=\int_0^v\left[H(x_+(s))-4H(-x_-(s))\right]ds.
$$
The integrand increases strictly from $-3/2$ to infinity. There is one positive zero $V_*$ of $W$. Define $e_*=\sum_i x_i(V_*)$. The limiting excess above is $W(\sqrt{2T_0})$; hence if $e<e_*$ thick enough bilayers strictly improve the neutral line. In the rest of the proof the supporting prices then obey $\alpha+\beta>0$.

For $e\ge e_*$, the precise result we use from [1] is
$$
                J(X,\min_i E_i)\ge0\quad(0<X<e), \tag{4}
$$
where only the bounded $L_i$ integrals are taken at the limit. This is a pointwise switch comparison, independent of the fraction constraint. At $e=e_*$ the limiting function decreases to zero and then increases. For larger $e$, if one mismatch is below its starred value, reduce the other to restore sum $e_*$, keeping the smaller energy unchanged and decreasing $J$. If both are above, both intermediate energies are at least $t^2 V_*^2/2$.

We include [1]'s scalar verifier as threshold.py. It encloses $W$ with opposite strict signs at $v=1.4604370,1.4604372$; the sums of interface mismatches, $\sum x_i(v)$, lie between 3.063197 and 3.063198 at both tests. It also checks the strict derivative margins in [1, §§11–12]. It uses 131072 midpoint panels per transformed integral and the second derivative bound 160 from [1, §13], with the factor four applied after enclosing the slow integral.

At a finite cell $J$ is strictly larger than (4), by monotonicity of both $L_i$ in (2). Apply §2 with $a=1,m=3$. Each excursion has strictly positive excess, proving nonattainment. This proves the theorem above and at the transition.

From now on we may use
$$
                 1.386\le e\le3.064
$$
for the stationary test, since this covers the whole improving regime. We first state the analytic reduction of that test and then give the finite certificate.

\newpage

# 4. Retaining a positive moment

**Stationary lemma.** For the above contrast interval and nonnegative prices satisfying (1), every interior critical point of $\Phi$ has both prices strictly positive and a positive definite Hessian. On $T=0$, $0<X<e$, no point has $\Phi_X=0,\ \Phi_T\ge0$.

We prove the lemma in §§4–5. Write $k=1-t^2$, $g_i=g_i(X_i)$ when no argument is displayed, $D_0=\sum 1/g_i$, and $\nu_i=1/(g_iD_0)$. Derivatives of $h_i$ refer to the energy arguments in (3). As in [2, §3], at a stationary cell
$$
 g_i\langle h_i'\rangle=c_0,\qquad \sum_i\langle k h_i'\rangle=0 .
$$
Put $K_i=\langle k h_i''\rangle$, $M_i=\langle t^2h_i''\rangle$, $Z=c_0D_0/T$. In a variation $\xi_+=dX,\ \xi_-=-dX,\ \tau=dT$, set $q_i^*=g_i\xi_i-\tau$. These are independent coordinates:
$$
 \tau=-\sum_i\nu_i q_i^*,\qquad
 \xi_+=\frac{q_+^*-q_-^*}{g_++g_-}.
$$
Direct differentiation gives the second variation as
$$
 \sum_i\langle h_i''(g_i\xi_i-k\tau)^2\rangle
       +\sum_i g_i'(X_i)c_0\xi_i^2/g_i .
$$
Integrating $(tk h_i')'$ in $t$ and summing gives $\sum_i\langle t^2k h_i''\rangle=Z$. Thus the displayed form equals
$$
 \sum_i K_i(q_i^*)^2-Z\tau^2+
 \sum_i\left(g_i^2M_i+g_i'(X_i)c_0/g_i\right)\xi_i^2 .
$$
We verify $c_0\ge0$, $K_i,M_i>0$. Keeping the $M_i$ terms gives a lower bound in the new coordinates:
$$
 \operatorname{diag}(K_+,K_-)+
 E\begin{pmatrix}1&-1\\-1&1\end{pmatrix}-Z\nu\nu^\top,\qquad
 E=\frac{g_+^2M_++g_-^2M_-}{(g_++g_-)^2}. \tag{5}
$$
If $Z=0$ we are done. Otherwise divide by $Z$, write $b_i=Z/K_i,\ Y=E/Z$, and test the rank-one subtraction.

\newpage

## A two-dimensional test

Positive definiteness of (5) is equivalent to
$$
 \mathcal R=
 \frac{b_+\nu_+^2+b_-\nu_-^2+Y b_+ b_-}
      {1+Y(b_++b_-)}<1. \tag{6}
$$
Indeed, before subtracting $\nu\nu^\top$, the scaled matrix is positive definite. Evaluating its inverse on $\nu$ gives this expression since $\nu_++\nu_-=1$. By order reversal of positive definite inversion, (6) worsens when either $b_i$ increases or $Y$ decreases. In particular we can first try $Y=0$, the test in [2]. Failure of that test alone need not matter.

To evaluate (6), put $S_i=\sqrt{2E_i}$, $r_i=\sqrt{1-T/E_i}$. Drop $i$ on one side; $w=\sqrt{r^2+(1-r^2)t^2}$ and $s=Sw$. The following local names follow [2, §4], distinct from the material label and §2. For $q=F_i^{-1}(s^2/2)$ and all right-hand derivatives now in $q$, put
$$
\begin{aligned}
 p(s)&=g(q)/s,\quad A(s)=L'(q)/p(s),\quad B(s)=g'(q)/p(s)^3,\\
 U(s)&=(L''g-L'g')/p^3,\quad
 J_c(s)=(3(g')^2-gg'')/p^5 .
\end{aligned}
$$
Here $g=g_i,L=L_i$ and $p(0)=1$. Then
$$
 h'=A/s-\alpha_i B/s^3,\qquad h''=U/s^3+\alpha_i J_c/s^5.
$$
Both $B,J_c$ are positive: $g'=1-\sigma_i g/2-3g^2/16$ and $3(g')^2-gg''=g'(3-\sigma_i g-3g^2/16)>0$ for $0\le g_+<4/3,\ 0\le g_-<4$.

Use moments for $j=0,2$:
$$
 A_j=\langle t^j A/w\rangle,\quad B_j=\langle t^j r^2B/w^3\rangle,\quad
 U_0=\langle k r^2U/w^3\rangle,\quad J_0=\langle k r^4 J_c/w^5\rangle.
$$
Write $m_i=B_2/B_0$, $p_i=p(S_i)$ and $d_i=\alpha_i/(r_i^2 S_i^2)$. Then $m_i\le1/3$ since $B/s^3$ decreases (its energy derivative is $-J_c/s^5$). Also $A_2-m_i A_0\ge0$ by positive covariance of $t^2$ and $L'g^2/g'$ in the $B$ measure: the latter is proportional to
$27(\exp(\sigma_i q)-1)^2+(1-\exp(-\sigma_i q))^2$ and increases with $q$.

\newpage

## From stationary prices to the test

The first stationary equality reads $p_i(A_0-d_i B_0)=c_0$. Use $\sum\langle t^2 h_i'\rangle=c_0D_0$ to eliminate $d_i$ and get
$$
 c_0=\frac{\sum_i\nu_i p_i(A_2-m_i A_0)_i}
           {\sum_i\nu_i(1-m_i)},\qquad
 d_i=\frac{A_{0,i}-c_0/p_i}{B_{0,i}}. \tag{7}
$$
In particular $c_0\ge0$. Integration of $(t h_i')'$ gives the second of
$$
 \widehat K_i=r_i^2S_i^3 K_i=U_{0,i}+d_iJ_{0,i},\qquad
 N_i=2TS_i M_i=A(S_i)-r_i^2 d_i B(S_i)-c_0/p_i .
$$
Consequently for $c_0>0$ the entries needed in (6) are
$$
 b_i=\frac{2c_0 r_i^2}{\nu_i p_i(1-r_i^2)\widehat K_i},
 \qquad
 Y=\sum_i\frac{\nu_i\nu_{-i}^2 p_i N_i}{2c_0}. \tag{8}
$$
Here $-i$ denotes the opposite material. The crossed weights in $Y$ come from $g_i/(g_++g_-)=\nu_{-i}$.

**Thin end.** At $T=0$, $h_i'$ is independent of $t$. A constrained critical point would have both $g_i h_i'$ equal and nonpositive since $\Phi_T=-\frac23\sum h_i'\ge0$. Hence both prices must be at least $L_i'g_i^2/g_i'$ at $X_i$. These are exactly the prices from (7) at $r_+=r_-=1$, since both covariance terms then vanish. The price exclusion below applies to these lower bounds as well. We do not apply (8) at a zero denominator.

**Why a wider price check is necessary.** The price sum bound $0.29$ at $f=1/2$ cannot be assumed near an endpoint: (1) alone permits an individual price approaching $5/8$. We test the entire triangle in (1) without solving for the optimum, even when the material fractions are very unequal. This also allows a later change of slope without knowing the continuity of the minimizing cell in advance.

\newpage

# 5. Finite verification of the lemma

We adapted Chen's tabs.py, verify.py and shape.cpp [2]. The proof uses the first two files with 192-bit Arb arithmetic. The following records the construction so the certificate can be checked or reimplemented.

**Domain.** Cover $(X_+,X_-,r_+,r_-)$ by $[0,12551/4096]^2\times[0,1]^2$. Bisect on integer grids of denominators 4096 and 2048 respectively. Discard a box if its sum of mismatches misses $[1.386,3.064]$ or if its two ranges for $S_i^2(1-r_i^2)$ do not overlap. These quantities must coincide since both equal $2T$. Faces at zero are included to bound limits, not to evaluate singular expressions.

**Coefficients.** On each mismatch bin $[j,j+1]/4096$, enclose $g(q)/q$ and $2F(q)/q^2$ by their left values (one at zero) plus symmetric radii $2/(3\cdot4096)$ and $4/(9\cdot4096)$. Indeed they equal the integrals of $g'(qt)$ and $2(1-t)g'(qt)$ and $|g''|\le4/3$. Their ratio with the second square-rooted gives $p$. Use the full bin for the other quantities. Disjoint ordered endpoint balls for $\sqrt{2F}$ allow outward binary search; two overlapping power-of-two blocks cover the entire selected range of bins. The final bin extends past the upper boundary.

**Weights.** Partition $t$ into 16, 32 or 128 equal bins depending on depth. Enclose $Sw$ on each by monotonicity in $r,t$ and use the coefficient table there. With $v=1-r^2,\ b=t/w$ the cumulative masses up to $t$ for $1/w,t^2/w,r^2/w^3,k r^4/w^5$ are
$$
 P=\frac{\operatorname{arsinh}(t\sqrt v/r)}{\sqrt v},\quad
 \frac{tw-r^2P}{2v},\quad b,\quad b-b^3/3 .
$$
Differentiate to check. All decrease in $r$, by the densities for the first two and monotonicity in $b\in[0,1]$ for the last two. At $r=1$ they are $t,t^3/3,t,t-t^3/3$. At $r\downarrow0$ the last three tend to $t^2/2,1,2/3$ for $t>0$, and all vanish at $t=0$. If the box touches $r=0$, use only a **lower** bound on $A_0$ from the largest $r$ (pointwise density comparison and $A>0$), and separately $r^2 A_0\le r\max A$.

\newpage

## Leaf conditions and results

Bound coefficient step functions from below and above separately, allowing signed values. For step values $a_j$ and right cumulative masses $P_j$, evaluate $a_nP_n+\sum_{j<n}(a_j-a_{j+1})P_j$. In the third mass use coefficients $B,t^2B,kU$ for $B_0,B_2,U_0$, respectively.

Use $\nu_i=g_{-i}/(g_++g_-)$ and intersect the $m_i$ ranges with $[0,1/3]$. In (7) bound $c_0$ above by using lower bounds on the subtracted $m_iA_0$ and at least $2/3$ for the denominator. This gives lower bounds $\underline d_i$. Exclude prices when the lower bound on
$$
 \frac85 \max(0,\underline d_+)r_+^2S_+^2+
 \frac{21}{10}\max(0,\underline d_-)r_-^2S_-^2
$$
exceeds one. Otherwise require positive $S_i,\nu_i,\underline d_i,J_{0,i}$ and $r_i^2<1$ on the box. Thus no thin cell can pass here. Require strict positivity of $\widehat K_i$ using $\underline d_i$, and of $N_i$ using
$$
 A(S_i)-r_i^2 A_0 B(S_i)/B_0
 -\left(1-r_i^2 B(S_i)/B_0\right)c_0/p_i .
$$
The multiplier in parentheses is nonnegative since $B(s)/s^3$ decreases. Therefore replacing $c_0$ by its upper bound is safe.

Finally check (6) first at $Y=0$ using the cancelled product $b_i\nu_i^2$, and if necessary using upper bounds for $b_i$ and a nonnegative lower bound for $Y$ from (8). Undecided boxes split along the longest divisible index width, with $r$ widths weighted by five; exhaustion without success aborts.

**Result.** At depth at most 33 there are 26160 splits and 26161 leaves: 2164 sum, 8288 field, 6454 price, 8296 basic Hessian, 959 retained-moment Hessian. This proves the stationary lemma. As a cross-check using the same coefficient construction, shape.cpp uses dyadic tables and binary64 with outward rounding. It tests the leading entry and determinant of (5) divided by $Z$, with lower diagonal ratios and lower $Y$. It finishes with 23349 leaves, none unresolved. Only the Arb route is required.

\newpage

# 6. The unique contact

Take $e<e_*$. Follow the compact-contact argument in [2, §6], now with (1) at the prescribed $f$. A finite convex combination realizes the lower hull point at $f$ and every term of positive weight must be a contact. The only limits over 0 and 1 are the pure values: if one fraction tends to zero, the signed mean acceleration in the other material tends to zero. Since its sign there is fixed and $H$ is bounded, $\rho-1=gH$ gives the result. The endpoints cannot both be contacts since $\alpha+\beta>0$. So there is a contact at an interior fraction.

Pass to a converging subsequence in the closed field region (2) for such a contact. If $X\to0$, then $T\to0$ and the slow mismatch tends uniformly to $e$ while the fast one tends to zero. Mean acceleration then forces the slow fraction to zero. The opposite endpoint is symmetric. If $T\to\min E_i>0$, one $D_i$ diverges logarithmically since $g_i(F_i^{-1}(w))\sim\sqrt{2w}$ near zero. As $J$ is bounded, the value tends to the neutral line, strictly above our support at any interior fraction. If $T\to0$ with interior split, $D$ tends to a positive finite limit. Contact would imply a constrained minimum of $\Phi$ at zero field, excluded by the lemma.

Thus a contact occurs in (2), where $\Phi=0$ is a minimum. By the lemma both prices are positive, eliminating pure contacts. We need uniqueness of the critical point, including possible positive critical values. Include $T=0$ and leave all other inequalities strict. This domain is connected by paths via its bottom edge. Sublevels are compact: each positive price forces divergence when its mismatch tends to zero or its center energy tends to zero at a positive limiting field. The $L_i$ terms stay bounded.

Use Chen's descent field
$$
 (\dot X,\dot T)=(-\Phi_X,\max(0,-\Phi_T)-T\max(0,\Phi_T)).
$$
It is locally Lipschitz, leaves the domain invariant and strictly decreases $\Phi$ except at interior critical points. The lemma excludes constrained stationary points at the bottom. Compact sublevels give global forward existence. A trajectory has a compact connected limit set, invariant with constant $\Phi$, hence consisting of critical points. There are only finitely many on each sublevel by isolation and the boundary test. Each trajectory thus converges. Each strict minimum has an open basin: surround it by a small sphere with higher values and no further critical point inside, then use descent and continuous dependence. Connectedness allows only one basin.

\newpage

# 7. Composition response

It follows that the contact is unique, so its fraction is $f$. Its two widths are fixed by (2), hence its period is unique. Section 2 yields $C=B=\ell(f)$. Each excursion in any finite optimizer must saturate the speed bound; reflecting it gives a zero-excess bilayer. Every excursion therefore coincides with this same half cell, alternately in opposite orientations. This proves the finite classification.

**Local continuation.** Put $y=(X,T)$ and vary the slope $m$, with intercept $a$. Write
$$
 \Phi(y;a,m,e)=J+(1-a)D_++(4-a-m)D_- .
$$
All functions are analytic in a neighborhood of an interior cell: both energy arguments are uniformly positive on the compact integration interval and the inverse functions have nonzero derivatives there. Equivalently, local holomorphic extensions exist on a common neighborhood by compactness. Solve
$$
                   \Phi=0,\qquad \nabla_y\Phi=0
$$
for $(a,y)$ with parameters $(m,e)$. The Jacobian is block triangular with diagonal $-D$ and $\mathcal H=\nabla_y^2\Phi\succ0$. The implicit function theorem gives a local analytic solution. The strict bounds on prices, including (1), persist. For nearby physical contrasts in the improving regime this is still a supporting line: with those prices the compact-sublevel and descent argument of §6 applies without assuming support, since it needs only positivity of prices and the stationary lemma. There is only one critical point and the minimum is attained there, at zero. Hence all bilayers, and by §2 all stacks, satisfy the line bound.

Differentiate in $m$ at fixed $e$. The first equation gives $a_m=-F$. In the gradient equation the parameter terms give $F\nabla D-\nabla D_-=-D\nabla F$, whence
$$
 y_m=D\mathcal H^{-1}\nabla F,\qquad
 F_m=D\,\nabla F^\top\mathcal H^{-1}\nabla F>0. \tag{9}
$$
Here $F_m$ is the total derivative along the branch. Indeed $F_X>0$ at fixed $T$: increasing $X$ strictly decreases $D_+$ and increases $D_-$, with strict derivative signs since $g_i'>0$. Invert the local map $(m,e)\mapsto(F,e)$. At $F=f$ the value $a+mf$ has derivative $m$ in $f$; thus
$$
           C_{ff}=\big(D\,\nabla F^\top\mathcal H^{-1}\nabla F\big)^{-1}.
$$
Uniqueness patches the cells. This proves the analyticity and strict curvature assertions, without assuming a priori continuity of the optimum.

\newpage

# 8. Approaching the transition

Suppose optimal periods remain bounded along $e\uparrow e_*$ with fractions in a compact interior interval. Pass to limits in the closed chart, including the fraction. The zero mismatch and positive upper field boundaries are impossible by the same bounds as in §6 (the latter would send the period to infinity). Thus the limiting split is interior and $0\le T<\min E_i$. The formula for the excess per length over the neutral line is $J/D$, continuous there, including $T=0$. At $e_*$ it is strictly positive by (4) and strict decrease in $T$. This contradicts the negative excess along the sequence and proves uniform divergence.

## Checks and limitations

The argument is a computer-assisted proof for the posted model. For example, at $e=2$, the cell diagnostic gives the following approximate values. Widths in the period are measured in neutral screening lengths.

| Slow fraction | Resistance per length | Period | Curvature |
|:---:|---:|---:|---:|
| 0.30 | 1.830020 | 10.3019 | 0.56970 |
| 0.50 | 2.406541 | 8.6557 | 1.30544 |
| 0.70 | 3.030410 | 11.1796 | 0.52198 |

The optional response.py compares (9) with centered differences of the supporting slope at three fractions for each of three contrasts. It uses direct differentiation of the integrals with 160 Gauss–Legendre nodes. It is not a global search or an input to the theorem. The exact comparison in audit.py checks both rational tangents and tests (6) against determinants on positive and negative examples. Reproduction commands, logs and licenses accompany the proof.

## Sources and contributions

[1] X. Zhang and Z. Cui, [PC-90404 proposal #3448](https://github.com/OpenRSI-Foundation/physics-commons/issues/3448), [support and threshold note](https://github.com/DelicateNorman/screened-ion-layers/blob/05dd070b0cd233b13887142cac0e81c60286b662/proof.md), and [scalar verifier](https://github.com/DelicateNorman/screened-ion-layers/blob/05dd070b0cd233b13887142cac0e81c60286b662/verify.py). We use the switch comparison and reuse the verifier.

[2] B. Chen, [solution #3649](https://github.com/OpenRSI-Foundation/physics-commons/issues/3649), [fixed proof and code](https://github.com/bochencs/pc90404-ionic-stack-equal-bilayer-optimality/tree/db9df650b1ba7475a53ef9339a8f4188dc798239). The field test, coefficient and cumulative tables, subdivision and descent proof are adapted from this work. Software changes and credit are indicated in the files. Text of [1] and [2]: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

[3] X. Zhang and Z. Cui, [review #3662](https://github.com/OpenRSI-Foundation/physics-commons/issues/3662), finite equality cases for equal fractions. Our extension here treats arbitrary fractions and the analytic response. OpenAI Codex (gpt-6.3-astra xhigh) assisted throughout.
