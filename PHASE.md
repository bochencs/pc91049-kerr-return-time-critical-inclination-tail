# Coordinates and phase elimination for PC-91049

Use the notation of the question. Write \(c=1/100\), \(L=\sqrt{6-u}\)
and let \(\Lambda\) be one positive radial leg in Mino time. The following
replaces \(D\) by its exact phase mean \(D_*\) in the volume, with error
\(O(t^{-5})\). This is \(o(t^{-2/3})\) after multiplying by \(t^4\).

## 1. Root chart and density

Set \(W=4-u-2x,\ h=2-b/x,\ z=1-h^2/W\). Then
\[
 k^2=x^2z,\qquad m=R'(x)/x=4h-2W+2xh^2/W .
\]
A simple largest root requires \(m>0\), hence \(h>0\) since
\(|h|<\sqrt W\) and \(W\ge2.98\). The right side is increasing in \(h>0\),
so the full range is \(0<m<m_0=4\sqrt W-2W+2x\). Define
\[
 d=m_0+2x,\quad p=2x/d,\quad s=m/d,\quad v=s/(1-p).
\]
In these coordinates
\[
 \sqrt W=1+\sqrt{1-d(1-2p)/2},\quad
 u=4-W-pd,\quad x=pd/2,\quad
 6x+u=d+(\sqrt W-2)^2.
\]
The domain is \(d>0,\ 0<p<1,\ 0<s<1-p,\ pd<2c,\ |u|\le1\),
with the displayed real branch of \(\sqrt W\). Necessarily \(d<1\),
by \(W\ge2.98,\ 4x<.04\) and monotonicity of \(4\sqrt W-2W\) there.
The inverse satisfies \(h>W/(1+\sqrt{1+x})\), and \(m_0>0\) gives
\(\sqrt W<1+\sqrt{1+x}\). Hence \(|2-h|<.6\), \(0<\ell<2.01\) and
\(q>0\). In particular reconstruction imposes no additional inclination
cut. The identity
\[
 R(x+y)=y\{xm+(6x+u)y+2y^2\}
\]
excludes a larger root. Conversely all kept returns give these variables.

At fixed \(u,k\), implicit differentiation gives \(b_x=m/(2h)\).
At fixed \(x,u\), \(k|k_h|=x^2h/W\), \(m_h=4(1+xh/W)\). Also
\[
 \left|\frac{\partial(x,u,m)}{\partial(d,p,s)}\right|
  =\frac{d^2\sqrt W}{4(\sqrt W-1)} .
\]
The absolute volume element \(k\,dk\,db\,du/[(1-k^2)L]\), with normalized
phase suppressed, becomes
\[
 d^5p^2s J(d,p,s)\,dd\,dp\,ds,\qquad
 J=\frac1{128\sqrt W(\sqrt W-1)(1+xh/W)(1-x^2z)L}.
\]
For coordinates \(d,p,v\) replace \(s\,ds\) by \(v(1-p)^2\,dv\).
All smooth factors and their derivatives of fixed finite order are uniformly
bounded up to the closure, with \(J\) bounded below. At \(d=0\),
\[
 J_0=(256\sqrt6)^{-1},\qquad
 (\partial_d\log J)_0=\frac{11}{24}-\frac54p .
\]
Indeed \((\sqrt W)_d=-(1-2p)/4,\ u_d=1-3p,\ h=2\) at zero.

## 2. Radial integrals and uniform differentiation

Put \(Y=X/x,\ y=Y-1,\ \beta=2-h,\ B=1+(\sqrt W-2)^2/d\),
and \(Q=\sqrt{y(s+By+py^2)}\). The expression for \(B\) extends smoothly
to zero. Write \(A_\theta=a^2 q/L^2\). Direct integration over the two
legs gives
\[
 \Lambda=d^{-1/2}\int_1^{c/x} Q^{-1}\,dY,\quad
 D=D_*+E\cos(2\phi),\quad E=-\frac{A_\theta}{2L}\sin(2L\Lambda),
\]
\[
 D_*=\frac{16F}{p d^{3/2}},\qquad
 F=\frac18\int_1^{c/x}\frac{N}{Q}\,dY,\qquad
 N=\frac{4(1+xY)(2Y-\beta)}{Y^2-z}
   +2x[(1+xY)^2+2(1+xY)]+xA_\theta.
\]
In particular \(|E|\le1\). Set \(l=1+\log(1/s)\). Uniformly \(N\asymp1/Y\)
and \(F\lesssim l\), with \(F\asymp l\) for \(x\le c/4\).
For \(y\le1\) use \(\int_0^1[y(s+y)]^{-1/2}dy=2\operatorname{arsinh}(1/\sqrt s)\).
For \(y\ge1\) use \(Q\asymp y\sqrt{1+py}\).

Consider two types of logarithmic derivative.
For \(p\) sufficiently small take \(T=p\partial_p\) at fixed \(d,v\)
or at fixed \(u,v\) with \(d\) bounded below. In the latter case
\(d=d(u,p)\) is smooth by \(u_d|_{p=0}=\sqrt W/[2(\sqrt W-1)]>0\)
and \(T^j d=O(p)\) for \(j=1,2\).
For \(d\) sufficiently small take \(T=d\partial_d\) at fixed \(p,v\).
Then, for \(j=1,2\),
\[
 |T^j F|\lesssim
 \begin{cases}
 p\,[l+\log(1/p)] & (T=p\partial_p),\\
 d\,l+x\log(1/x) & (T=d\partial_d).
 \end{cases}                                                    \tag{1}
\]
To check this, the first and second logarithmic derivatives of \(N\)
relative to \(1/Y\) cost \(O(p+xY)\) or \(O(d+xY)\) respectively.
For \(Q^{-1}\) the relative costs are
\(O(p+\min(1,py))\) or \(O(d)\), since \(|T^js|/s=O(p)\) in the
first case and \(s\) is fixed in the second. Integrate the product
by the preceding bounds, using \(x\le p/2\). For the moving endpoint
the two boundary terms are \(O(x)\). Indeed the integrand and its first
\(Y\partial_Y\) derivative there are \(O(Y^{-2})\), and the first two
derivatives of \(\log(c/x)\) are bounded.

For \(T=p\partial_p\) one also has
\[
 |TE|\lesssim d^{-1/2}l .                                      \tag{2}
\]
In fact the integral for \(\sqrt d\,\Lambda\) is
\(O(l+\log(1/p))\). Its derivative is \(O(l)\), using
\(\int_1^\infty\min(1,py)\,dy/(y\sqrt{1+py})=O(1)\)
and an \(O(1)\) endpoint term. The derivatives of \(L\) and the relative
derivative of \(d\) are \(O(p)\).

## 3. Moving threshold

Take a smooth cutoff in \(d\), equal to one near zero and supported on
a sufficiently small interval. There all cuts except the \(p,v\) ranges
are automatic. Split this part by a smooth cutoff in \(p\), equal to one
near zero. On the complementary part in \(d\), again use the small-\(p\)
cutoff, now changing to \(u,p,v\), so \(|u|\le1\) has fixed endpoints.
The change is regular on an enlarged neighborhood of the support because
\(d\) stays bounded below and \(u_d>0\). All cutoffs can be fixed once.
Where both \(d,p\) are bounded below, any discrepancy of indicators
requires \(l\gtrsim t\), so integration against \(s\,ds\) is exponentially
small.

In the small-\(d\) region with \(p\) bounded below,
\(\partial_{\log d}\log D_*\le-1\) by (1). Discrepancy requires
\(|D_*-t|\le1\), an interval of logarithmic width \(O(1/t)\) with
\(d^6\lesssim (l/t)^4\). Integrating in \(p,s\) gives \(O(t^{-5})\).

In either small-\(p\) region use \(r=\log p\) and hold \(d,v\) or \(u,v\)
fixed as appropriate. Let \(l_v=1+\log(1/v)\asymp l\). Write
\(g(r)=D_*(r)\). On an enlarged support (1) gives
\[
 -g'\asymp g,\qquad |g''|\lesssim g.
\]
The density \(w(r)\,dr\), including cutoffs and any extra Jacobian, satisfies
\[
 |w|+|w'|\lesssim d^5 p^3 v
\]
where the factor \(d^5\) can be absorbed in constants for \(d\) bounded
below. If \(|g-t|\le1\) meets the support, the enlarged chart contains
the entire band for large \(t\), with a unique \(r_0\) satisfying
\(g(r_0)=t\). Throughout it \(r-r_0=O(t^{-1})\),
\(p\asymp l_v/(t d^{3/2})\), and \(d^{-1/2}l_v/t\lesssim pd\).
By reducing the small-\(p\) cutoff, (2) gives \(|E'|\le|g'|/2\) in
the band. Thus the perturbed threshold \(r_\phi\) is unique there,
endpoints allowed. Taylor expansion yields
\[
 r_\phi-r_0=-\frac{E(r_0)\cos(2\phi)}{g'(r_0)}
       +O\!\left(\frac{1+d^{-1/2}l_v}{t^2}\right).
\]
Integrate \(w\) between the thresholds with sign. The leading displacement
has zero phase average. The remaining absolute error after averaging is at most
\[
 C d^5p^3v\,t^{-2}(1+d^{-1/2}l_v)
 \ \le\ C t^{-5}v\,l_v^3(\sqrt d+l_v).
\]
This bound integrates in \(d,v\) or \(u,v\). The cutoffs are smooth, so the
same estimate covers thresholds crossing their support boundaries.
This proves the claimed replacement with the original spin, inclination,
turning-point and phase cuts.
