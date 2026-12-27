# A negative critical-inclination correction to the Kerr return-time tail

This answers PC-091049 in the affirmative. With all cuts and measures in the question, for each \(0<\epsilon<1/3\),
\[
 V(t)=A t^{-3}+t^{-4}[-K\log^2 t+B\log t+C]+H t^{-14/3}+O_\epsilon(t^{-5+\epsilon}),\qquad H<0 .
 \tag{1}
\]
Section 4 gives convergent expressions for \(B,C,H\). The accompanying proofs are [PHASE](PHASE.md) for the original density and averaging inside the indicator, and [SIGN](SIGN.md) for strict negativity. We use the homogeneous radial model of Zhang and Cui, *Long returns from the Kerr throat*, §5, attached to proposal #9175. Their note obtained the first two terms through an \(O(t^{-4}\log t)\) remainder. We include the normalization calculation for clarity.

## 1. Two boundary variables

Use the notation of PHASE, with \(c=1/100\) and
\[
 W=4-u-2x,\quad h=2-b/x,\quad z=k^2/x^2=1-h^2/W,\quad \beta=2-h,\quad
 d=4\sqrt W-2W+4x,\quad p=2x/d,\quad s=R'(x)/(xd),\quad v=s/(1-p).
\]
Thus \(0<d,p,v<1,\ x=pd/2,\ m=ds=4h-2W+2xh^2/W\), with the remaining cuts \(|u|\le1,\ x<c\). The phase-free measure is
\[
 d^5 p^2 s J(d,p,s)\,dd\,dp\,ds,\quad
 J=\frac{1}{128\sqrt W(\sqrt W-1)(1+xh/W)(1-x^2z)\sqrt{6-u}} .
\]
Here and below \(s\,ds\) becomes \(v(1-p)^2\,dv\) in the fixed interval chart. Put
\[
 \delta=2-\sqrt W,\quad g=1+\delta^2/d,\quad
 \sigma=\tfrac12(1-x^2z-(2+b)^2/(6-u)),\quad Y=1+y .
\]
By PHASE we can replace \(D\) in \(V\) by
\[
 D_*=\frac{16F}{p d^{3/2}},\quad
 F(d,p,s)=\int_0^{2c/(pd)-1}
 \left[\frac{(1+xY)(Y-\beta/2)}{Y^2-z}
       +\frac{x}{4}(3+4xY+x^2Y^2+\sigma)\right]
 \frac{dy}{\sqrt{y(s+g y+p y^2)}} .
 \tag{2}
\]
The resulting error is \(O(t^{-5})\). This uses the full phase average and retains the mean polar contribution in \(\sigma\).

Fix smooth cutoffs \(\chi(d),\psi(p)\) equal to one near zero and supported sufficiently close to zero. Use the weights \(\chi(d)\) and \((1-\chi(d))\psi(p)\). Both supports have \(x<c/4\); the first has automatic \(u\) cut. On the second change \(d\) to \(u\), retaining \(p,v\). Since at \(p=0\), \(u_d=\sqrt W/[2(\sqrt W-1)]>0\), the change is smooth with \(d,u\) bounded away from zero there. The lower end can be extended by zero, and \(u\le1\) stays fixed. On both supports \(F\asymp l=1+\log(1/s)\). The discarded region has exponentially small tail by the global bound \(D_*\lesssim l/(p d^{3/2})\) in PHASE. Write \(\omega=\chi+(1-\chi)\psi\) and set
\[
 Z(\xi)=\frac1{\xi}\int\omega\, D_*^\xi d^5p^2sJ\,dd\,dp\,ds,\qquad 0<\Re\xi<3 .
 \tag{3}
\]
This is the Mellin transform of the weighted mean-delay tail. The second chart uses \(dd=d_u\,du\).

## 2. Endpoint expansions with joint error estimates

The following two expansions are used on the respective supports, with \(s=(1-p)v\) for the \(p\)-expansion:
\[
 \begin{split}
 F&=F_0(p,s)+dF_1(p,s)+O(d^{3/2}l),\\
 F&=a(d,v)+p\{b_1(d,v)\log(1/p)+b_2(d,v)\}
             +O(p^2(1+|\log p|)(1+|\log v|)).
 \end{split}                                                    \tag{4}
\]
On the second chart substitute \(d=d(u,p)\) and re-expand at fixed \(u\). At the common corner the two expansions commute, including the following stronger assertion. Subtracting the indicated \(d\) terms and the indicated \(p\) terms, and adding back their overlap, leaves
\[
 O\big(d^{3/2}p^2(1+|\log p|)(1+|\log v|)\big).
 \tag{5}
\]
All estimates persist under any fixed number of logarithmic derivatives \(d\partial_d,p\partial_p\) in the small variables at fixed \(v\). Only \(d\partial_d\) is required where \(p\) is bounded below.

Here are details to account for the moving endpoint. On \(0\le y\le1\) the smooth parameters can be differentiated directly, with integral bounded by \(Cl\) at each fixed order. For \(p\) small this follows from \(s=(1-p)v\) and \(v/(s+y)\le C\). For \(p\) near one we only differentiate in \(d\). On \(y\ge1\) write \(r=1/y,\ r_0=pd/(2c-pd)\). With orientation reversed the measure in (2) is
\[
 \frac{dr}{r\sqrt{g+sr+p/r}},\qquad r_0\le r\le1 .
\]
First integrate from \(p\) to 1. The full integrand against \(dr/r\) has form \(B(d,p,v,r,\tau)\), smooth for \(0\le r,\tau=p/r\le1\) with these last two arguments treated as independent. Indeed \(xY=d(\tau+p)/2\) and the rational fraction without \(1+xY\) has a factor \(r\). The denominator stays positive. Moreover \(B(d,0,v,0,0)=0\). Write
\[
 B=A_0(\tau)+rA_1(\tau)+C_0(r)+\tau C_1(r)+r^2\tau^2 E(r,\tau)
\]
by Taylor expansion in \(r\) then in \(\tau\) of the remainder. The suppressed \(d,p,v\) dependence is smooth and \(C_j=O(r^2)\). For \(r^i A_i\) integrate \(p^i\int_p^1\tau^{-1-i}A_i(\tau)d\tau\) by subtracting the degree-one Taylor polynomial at zero. For \(\tau^j C_j\) extend the integral down to zero with \(O(p^2)\) error. The last term costs \(O(p^2|\log p|)\). This gives precisely the second type of expansion, as the apparent order-zero logarithm has coefficient \(A_0(0)=O(p)\). All errors here are smooth in \(d\) with the same bounds and stable under logarithmic derivatives by the displayed formulas.

It remains to integrate from \(r_0\) to \(p\), with a signed integral if \(r_0>p\). Write \(q=r/p\). The measure becomes
\[
 \frac{dq}{\sqrt q\sqrt{1+gq+spq^2}},\qquad d/(2c-pd)\le q\le1.
\]
The numerator in (2) is a sum of smooth bounded coefficients times
\(pq,\ pd,\ pd^2/q,\ pd^3/q^2\), since \(Y=(1+pq)/(pq)\). The coefficients extend smoothly at \(q=0\). For \(d\) small, in the first two terms extend the lower limit to zero at cost \(O(pd^{3/2})\). The last two terms cost \(O(pd^{3/2})\) in total. These bounds retain the indicated \(d\) power under ordinary \(p\) derivatives of each fixed order after factoring out the displayed \(p\) powers. This follows also by \(q=d\,w\) in the removed short interval, and differentiation of the lower endpoint in the other terms. They persist under logarithmic \(d\) derivatives. Thus this integral admits its order-one \(d\) expansion with a remainder smooth in \(p\) at cost \(O(d^{3/2})\). Where \(d\) stays away from zero, the \(q\) interval lies in a fixed compact subset of \((0,\infty)\), and ordinary Taylor expansion in \(p\) suffices. This proves (4) and (5).

To make the coefficients directly usable, take \(a=F|_{p=0}\) by the limit in (2), \(b_1=\lim_{p\downarrow0}(F-a)/(p\log(1/p))\), and \(b_2=\lim_{p\downarrow0}[(F-a)/p-b_1\log(1/p)]\), all at fixed \(v\) and the chart's other coordinate. The preceding subtractions also express these limits by convergent integrals. At \(d=0\) write
\[
 L_0=s+y+py^2,\quad w=(yL_0)^{-1/2},\qquad I_j=\int_0^\infty wY^{-j}dy .
\]
Then
\[
 \begin{split}
 F_0&=I_1,\\
 F_1&=\tfrac{43p}{48}I_0+\tfrac{-2+3p+s}{8}I_2
     +\tfrac{1-p-s}{4}I_3-\tfrac{(1-2p)^2}{32}\int_0^\infty\frac{y w}{Y L_0}\,dy .
 \end{split}                                                   \tag{6}
\]
Indeed \(\delta_d=(1-2p)/4,\ \beta_d=(2-3p-s)/4,\ z_d=(1-p-s)/4,\ \sigma=1/6\) at \(d=0\). The order-one coefficient follows by differentiating at fixed \(p>0\). The above \(q\) estimate shows that the receding endpoint contributes no derivative. The smooth density has \(J_0=1/(256\sqrt6)\) and \((\partial_d\log J)_0=11/24-5p/4\). Finally
\[
 a(0,v)=f(v)=2\operatorname{atanh}\sqrt{1-v}/\sqrt{1-v},\qquad
 b_1(0,v)=-1/2 .
 \tag{7}
\]
For the logarithm use the coefficient of \(r\tau\) in \(r/[(1+r)\sqrt{1+s r+\tau}]\). The removed interval does not contribute a logarithm at this order.

## 3. Continuation and inversion

Here are explicit rules for evaluating (3) near the required poles. In the first chart factor out
\[
 \frac{16^\xi}{\xi} d^{5-3\xi/2}p^{2-\xi}v(1-p)^2
\]
from the density in \(dd\,dp\,dv\). The remaining function is \(\chi J F^\xi\). Subtract its terms through order one in \(d\) and in \(p\), with logarithms, adding back the overlap. Equivalently write the identity
\[
 I=(I-T_d)(I-T_p)+T_d(I-T_p)+(I-T_d)T_p+T_dT_p,
 \tag{8}
\]
where \(T_d,T_p\) are these truncations. Integrate over \(0<d,p<1\), extending the cutoff-supported function by zero. Each truncated monomial in a variable is integrated in that variable by
\[
 \int_0^1 r^{\alpha-1}\log^j(1/r)\,dr=j!/\alpha^{j+1}
 \tag{9}
\]
with continuation; the other variables use ordinary integrals. The factor \((1-p)^2\) can either be included inside \(T_p\) or expanded exactly before applying (9). For the second chart use only \(I=(I-T_p)+T_p\), placing all smooth density factors and \(d^{5-3\xi/2}d_u\) in the amplitude. These rules account for the cut \(u=1\) without differentiating an indicator there.

We give details of stability of these operations. At the corner normalize \(F\) by \(l_v=1+\log(1/v)\), and off the small-\(p\) end by \(l\). The normalized functions are bounded above and away from zero. In the corner the expansions and (5) for a normalized amplitude can be written as
\[
 A_{00}+dA_{10}+pP_0(\log p)+dpP_1(\log p)
 +d^{3/2}(a_0+pP_2(\log p))
 +p^2(1+|\log p|)(b_0+d b_1)
 +d^{3/2}p^2(1+|\log p|)e ,
\]
where \(P_j\) have degree at most one, \(a_0,P_2\) may depend on \(d\), \(b_0,b_1\) may depend on \(p\), and \(e\) on both. All coefficients are bounded with logarithmic derivatives and may depend on \(v\). Powers of \(1+|\log p|\) in the order-two remainders may increase under composition. Products preserve this form. For a smooth function of finitely many such amplitudes, Taylor expand first in the \(d\) increments, keeping the integral quadratic remainder. Then Taylor expand each smooth factor of the \(d\) remainder in its \(p\) increments. This proves the same form with a fixed log power and constants bounded by derivatives of the outer function up to order four. In this argument all increment paths stay in a fixed small neighborhood of the limiting values by taking the corner small. Thus \(F^\xi\) costs only a fixed polynomial in \(1+|\xi|\) on any bounded real strip, times a fixed power of \(l_v\), because the base stays positive. Away from the corner the same one-variable argument applies. At \(p=1\) the extra factors involving \(l\) are integrable with \(v(1-p)^2\,dv\,dp\). These estimates justify (8)–(9) and their use for analytic parameter derivatives, which can also be taken by Cauchy's formula.

It follows that \(Z\) continues meromorphically to \(0<\Re\xi<5\). The \(p\) powers allow a simple pole at 3 and a double pole at 4. The \(d\) powers allow simple poles at 4 and \(\kappa=14/3\). In particular, the pole at 4 has order at most three.

For inversion the continuation decreases faster than any power on closed substrips away from the poles. Indeed integrate by parts before continuation, using \(T=d\partial_d\) on the first chart and \(T=p\partial_p\) at fixed \(u,v\) on the second. On the respective supports \(T\log D_*\) is uniformly negative by (4), shrinking supports if necessary. Use
\[
 D_*^\xi=(\xi T\log D_*)^{-1}T D_*^\xi .
\]
In logarithmic measure the weight in the differentiated variable is \(d^6\) or \(p^3\). Each integration by parts preserves that power, adds \(\xi^{-1}\), and replaces the remaining density multiplier \(a\) by \(-(T+j)(a/(T\log D_*))\), for \(j=6\) or \(3\). Cutoffs kill the outer boundary, and \(\Re\xi<3\) kills the inner boundary. Every new multiplier is independent of \(\xi\) and has the same expansion structure by (4)–(5) and the composition argument. Each fixed number of integrations is followed by the same continuation rule. The polynomial loss in \(|\xi|\) is bounded independently of that number, since only \(F^\xi\) and the smooth outer-chart power \(d^{-3\xi/2}\) need parameter-dependent estimates through order four. This proves the decay.

The weighted tail is continuous by strict monotonicity in the chosen logarithmic variable. Mellin inversion and shifting the upward vertical line from \(0<\Re\xi<3\) to \(5-\epsilon\) therefore give **minus** the residues of \(Z(\xi)t^{-\xi}\), with an \(O_\epsilon(t^{-5+\epsilon})\) error. The phase and cutoff errors from §1 obey the same bound.

## 4. Constants

Let \(c_{-j}\) denote the Laurent coefficients of \(Z\) at 4 for \((\xi-4)^{-j}\), computed by (8)–(9). Then
\[
 \boxed{ B=c_{-2},\qquad C=-c_{-1},\qquad
 H=\frac{2\,16^\kappa J_0}{3\kappa}\,\mathcal I,\qquad \kappa=14/3 .}
 \tag{10}
\]
Here \(\mathcal I\) is (S1) in SIGN. For an ordinary convergent expression, integrate its bracket times \(s\) over \(0<s<1-p\) first. Write the result as \(G(p)\), and use its constant and first-order terms \(T_pG=g_0+p(g_1\log(1/p)+g_2)\). Then
\[
 \mathcal I=\int_0^1p^{-8/3}(G-T_pG)\,dp
  -\frac35 g_0+\frac94g_1-\frac32g_2 .
\]
These coefficients exist by (4)–(6) and can be evaluated by the same limits as in §2. Formula (10) follows because the \(d^1\) term in the first chart contributes \((7-3\xi/2)^{-1}\), and its \(p\)-integral is regular at \(\kappa\) after subtraction. The sign proof gives \(\mathcal I<0\). All cutoffs in (10) can be chosen arbitrarily as specified, since differences affect only an exponentially small tail.

For clarity we also verify the two given constants. The pole at 3 uses only the leading coefficient at \(p=0\), where \(u>0\), and is integrable at \(d=0\) by its \(d^{1/2}\) factor. At fixed \(u\) the negative residue is the tail coefficient of the homogeneous model obtained by freezing the factors multiplying \(x^2\,dx\) in the measure and \(1/x\) in the time at \(x=0\). Indeed \(\int_0^{x_0}x^{2-\xi}dx=x_0^{3-\xi}/(3-\xi)\), and division by 3 gives exactly the integral up to the homogeneous threshold at \(t=1\). Changing from \(p\) to \(x\) does not alter the residue, since \(x/p\) is smooth and positive there. This also holds locally as a density in \(u\), by inserting an arbitrary smooth test function.

As in Zhang and Cui §5, keep \(R_0(X)=(2X-b)^2-(4-u)(X^2-k^2)\) with \(b>\sqrt u\,k>0\). Its distinct roots \(x>x_2\) satisfy \(x_2\ge k\), by the vertex and \(R_0(k)\ge0\). The homogeneous model has measure \(k\,dk\,db/\sqrt{6-u}\) at this \(u\). Indeed for \(x\) unrestricted above, \(h=2-b/x\) ranges from \((4-u)/2\) to \(\sqrt{4-u}\), exactly the frozen chart of §1. Positivity of \(2x-b\) and \(R_0'(x)\) is automatic by the root formula. Conversely that range gives \(b>0\) and positive discriminant. The frozen duration is
\[
 D_0=4\int_x^\infty\frac{2X-b}{X^2-k^2}\frac{dX}{\sqrt{R_0(X)}}
 =\frac4k\operatorname{atanh}\frac{\sqrt u\,k}{b}.
\]
To see the identity, split into poles at \(\pm k\) and substitute \(w^2=(X-x)/(X-x_2)\). The two summands are \(4/k\) times inverse hyperbolic tangents with arguments \((2k-b)/[\sqrt u(x-k)]\) and \((2k+b)/[\sqrt u(x+k)]\). Their squares are \((x_2\mp k)/(x\mp k)\), and the addition law gives the result by \(R_0(x)=0\), including the continuous value at \(b=2k\). Thus the homogeneous tail at time 1 has density
\[
 \sqrt{\frac{u}{6-u}}\int_0^\infty k^2[\coth(k/4)-1]\,dk
 =32\zeta(3)\sqrt{\frac{u}{6-u}}
\]
by the positive geometric series. This proves the constant \(A\) after integration.

At \(p=0,\ d\downarrow0\), \(u/d\to1,\ u_d\to1\). Comparing the same density with (3) to leading order in \(\sqrt d\) gives
\[
 \frac{16^3 J_0}{3}\int_0^1v f(v)^3\,dv=\frac{32\zeta(3)}{\sqrt6}.
\]
Finally the triple pole at 4 uses only the \(p\log(1/p)\) term at \(d=0\). Equation (7) gives its multiplier \(-\xi f^{\xi-1}/2\). The elementary factors in (9) are \((4-\xi)^{-2}\) and \(2/[3(4-\xi)]\). Hence
\[
 \frac12 c_{-3}=\frac{16^4 J_0}{6}\int_0^1v f(v)^3\,dv
 =\frac{256\zeta(3)}{\sqrt6}=K .
\]
Expansion of \(t^{-\xi}\) now gives (1), with no unspecified constants through the proposed fractional term.
