# The sign of the critical coefficient in PC91049

## 1. Reduction to two integrals

Use the critical-face functions of MELLIN. Here \(F\) denotes \(F_0\) there. Put
\[
 \kappa=14/3,\quad Y=1+y,\quad L_0=s+y+py^2,\quad
 w=(yL_0)^{-1/2},\qquad I_j=\int_0^\infty Y^{-j} w\,dy,\quad F=I_1.
\]
We prove the strict negativity of
\[
 \mathcal I=\operatorname{Fp}\iint_{p,s>0,\ p+s<1}
 p^{2-\kappa}s \left[(11/24-5p/4)F^\kappa+\kappa F^{\kappa-1}F_1\right]\,dp\,ds ,
 \tag{S1}
\]
where
\[
 F_1=\frac{43p}{48}I_0+\frac{-2+3p+s}{8}I_2+
 \frac{1-p-s}{4}I_3-\frac{(1-2p)^2}{32}\int_0^\infty\frac{y w}{YL_0}\,dy.
\]
Fp throughout uses analytic continuation in the exponent of \(p\). Equivalently multiply by \(p^\epsilon\), do all ordinary operations for large \(\Re\epsilon\), and continue to zero. At zero, no integer-power expansion here has a pole. For the integrals extended to infinity below, continue the two halves separately across \(p=1\).

Differentiating \(yw/Y\) and \(\sqrt{yL_0}/Y^2\) in \(y\) and integrating yields, with \(h=1-p-s\),
\[
 I_2=F+sF_s-pF_p,\qquad
 2h I_3=-p I_0/2+(-1+3p)F+3(h+1-2p)I_2/2.
\]
Also the last integral in \(F_1\) equals \(F+2sF_s+2pF_p\). Substitution gives
\[
 F_1=\tfrac56 p I_0+\tfrac{-1+10p-2s-4p^2}{32}F
       +A sF_s+B pF_p ,
\quad
 A=\tfrac{1+p-s-4p^2}{16},\quad B=\tfrac{-3+7p+s-4p^2}{16}.
\]
The vector \((sA,pB)\) is tangent to \(s+p=1\). At \(s=0\) the flux vanishes by the weight \(s^2\) and logarithmic growth. Thus integration by parts on \(F^\kappa\) gives
\[
 \mathcal I=\operatorname{Fp}\iint_{p,s>0,\ p+s<1}p^{-8/3}s
 \left[\tfrac{3p-1}{8}F^\kappa+\tfrac{35}{9}p I_0 F^{\kappa-1}\right]\,dp\,ds .
 \tag{S2}
\]
Indeed the divergence correction is \(-2A-sA_s-(3-\kappa)B-pB_p\). The additional \(-\epsilon B\) vanishes at zero. The expansions in MELLIN, or the estimates below with the linear Mellin transform in §3, justify continuation.

## 2. The two terms with positive coefficients

Set
\[
 f(s)=F(0,s)=2\frac{\operatorname{atanh}\sqrt{1-s}}{\sqrt{1-s}},
\qquad M=\int_0^1s f^\kappa ds,\quad
 N=\int_0^1 s f^{\kappa-1} ds,\quad L=\int_0^1s f^{\kappa-1}\log(1/s)\,ds.
\]
The formula follows by \(y=st^2/(1-t^2)\). In particular \(M\ge2N\), and \(L\ge N/2\) by the positive covariance of two decreasing functions under \(2s\,ds\). Since \(f\ge2(1+(1-s)/3)\),
\[
 N\ge2^{\kappa-1}(1/2+(\kappa-1)/18)>8.
 \tag{S3}
\]

We claim on the triangle that
\[
 I_0 F^{\kappa-1}\le f^{\kappa-1}\log(16/(sp)).
 \tag{S4}
\]
In fact, \(I_0=J(ps)\) with
\[
 J(z)=\int_0^\infty (1+u+z/u)^{-1/2}\frac{du}{u},\qquad
 R(z)=J(z)-\log(16/z).
\]
Symmetry under \(u\mapsto z/u\) reduces \(J\) to twice the integral from \(\sqrt z\) upwards. Dropping \(z/u\) there costs \(O(\sqrt z)\), and the elementary remaining integral gives \(R(0+)=0\). The same symmetry applied after differentiation gives
\[
 R'(z)=\frac1{2z}\int_0^\infty\left[(1+u)^{-3/2}-(1+u+z/u)^{-3/2}\right]du.
\]
On \((0,z),(z,1),(1,\infty)\) use respectively \(1,3z/(2u),3z/(2u^{7/2})\) as bounds for the difference. Hence
\(0\le R(z)\le z(0.75\log(1/z)+1.55)\le0.75z\log(16/z)\) for \(0<z\le1\).

On the other hand \(1-(1+x)^{-1/2}\ge x/[2(1+x)]\) gives
\[
 f-F\ge\frac p2\int_0^\infty
 \frac{(1+1/y)^{-3/2}}{(1+y)(1+py)}\,dy
 \ge p\left(\frac15+\frac{1-p}{7}+\frac{(1-p)^2}{9}\right)
 \ge \frac9{22}p\sqrt{s}.
\]
The middle estimate uses \(t=y/(1+y)\) and three terms of a geometric series. For the last, \(1-p\ge s\) and \(g(t)=1/5+t^2/7+t^4/9-9t/22\) is positive. Indeed \(g''\ge2/7\), \(g(3/4)>0.008\) and \(|g'(3/4)|<0.01\). Also \(sf\le2\sqrt{s}\), since \(\tau\le\sinh\tau\) for \(\tau=\operatorname{atanh}\sqrt{1-s}\). Thus
\((f/F)^{\kappa-1}\ge1+(\kappa-1)(f-F)/f\ge1+3ps/4\), proving (S4).

For \(0<p<1\), \(0\le f-F\le C p(1+|\log p|)\) uniformly in \(s\in(0,1]\). Split the defining integral at \(1/p\) and use \(1-(1+x)^{-1/2}\le\min(x/2,1)\). Consequently the differences in (S4) and \(F^\kappa\le f^\kappa\), integrated with \(s\,ds\), are \(O(p(1+|\log p|)^2)\), including the omitted strip \(1-p<s<1\) near \(p=0\). They are integrable against \(p^{-5/3}\). The positive terms in (S2) therefore have combined finite part at most
\[
 -\frac9{16}M+\frac{35}9
 \left[\left(\frac94-\frac32\log16\right)N-\frac32 L\right].
 \tag{S5}
\]
Here \(\operatorname{Fp}\int_0^1p^{-5/3}dp=-3/2\) and the extra \(-\log p\) gives \(9/4\).

## 3. The term with negative coefficient

For \(s>0\) extend the definition \(F(p,s)=I_1\) to all \(p>0\). For \(-1/4<\Re\beta<0\), integrating first in \(p\) gives
\[
 \int_0^\infty p^{-1-\beta}F(p,s)dp=
 c_\beta\int_0^\infty y^{\beta-2}
 (1+1/y)^{-1}(1+s/y)^{-\beta-1/2}dy,\qquad
 c_\beta=\frac{\Gamma(-\beta)\Gamma(\beta+1/2)}{\sqrt\pi}.
\]
At \(\beta=5/3\) the continued right side is given by subtracting 1 from the product inside the integral. This follows by first subtracting on \(y>1\), integrating the pure power and then combining on \(y<1\). Since \(c_\beta>0\) at this value, replacing \(s\) by 1 gives a lower bound \(-J_*\). Integration by parts gives
\[
 J_*=\frac{\Gamma(-\beta)\Gamma(\beta+1/2)}{\sqrt\pi}
 \frac{\Gamma(2-\beta)\Gamma(2\beta+1/2)}
 {(\beta-1)\Gamma(\beta+3/2)}
 =\frac{(9/10)\Gamma(1/3)^2\Gamma(23/6)}{(2/3)(13/6)\sqrt\pi}
 <12.5 .
\]
For example, apply the standard Stirling upper bound
\(\sqrt{2\pi}\,x^{x-1/2}\exp(-x+1/(12x))\) at \(4/3,23/6\), with \(\Gamma(1/3)=3\Gamma(4/3)\). The result is below \(12.36\) (one can use \(\pi<22/7\) and the degree 24 Taylor lower bound for the exponential of the positive combined exponent in the denominator).

The tangent inequality
\(F^\kappa\ge\kappa f^{\kappa-1}F-(\kappa-1)f^\kappa\)
has a nonnegative remainder bounded by \(C f^{\kappa-2}p^2(1+|\log p|)^2\) near zero. The integral of the constant term over the full half-line has zero finite part. The estimates also justify integration in \(s\), since the subtracted \(y\) integral is uniformly bounded at \(\beta=5/3\) and nearby. Thus
\[
 \operatorname{Fp}\int_0^\infty p^{-8/3}\int_0^1 s F^\kappa ds\,dp
 \ge-\kappa J_* N .
\]
The part \(p\ge1\) costs at most \(3M/5\). It remains to bound \(C(p)=\int_{1-p}^1sF^\kappa ds\). We use
\[
 s f^\kappa\le 2^\kappa+120(1-s),\qquad 0<s\le1.
\]
For \(s\le1/4\), \(f\le\log(4/s)/\sqrt{1-s}\), so \(sf^\kappa\le4(4/3)^{\kappa/2}(\kappa/e)^\kappa<98\). For \(s\ge1/4\), \(f\le2 s^{-1/3}\) follows by comparing power series in \(1-s\), since \((1/3)_j/j!\ge1/(2j+1)\) by induction. Bound the convex function \(s^{-5/9}\) by its chord on \([1/4,1]\).
Consequently \(C(p)\le2^\kappa p+60p^2\) and \(C(p)-2^\kappa p=O(p^2(1+|\log p|))\) near zero. Its finite part against \(p^{-8/3}\) is at most \(-3\cdot2^\kappa/2+180<180\).

Combining with (S5) yields
\[
 \mathcal I\le
 \frac{\kappa J_* N+3M/5+180}{8}
 -\frac9{16}M
 +\frac{35}9\left[\left(\frac94-\frac32\log16\right)N-\frac32L\right]
 <-N<0.
\]
The last estimate uses (S3), \(M\ge2N,\ L\ge N/2,\ \log16>2.77\). The multiplying constant in MELLIN is positive, so the fractional term is strictly negative.
