# A separately priced deterministic benchmark

This companion calculation concerns the particular auction $\mathcal B$ in the paper. It uses a different set of prices from the deterministic restriction $\mathcal D$. The proof of the randomized auction's revenue bound does not use the files in this directory.

## Reproduction

Run these commands from the release root. The optional calculation uses SymPy 1.14.0. The first two evaluation commands and the standalone integration work without the randomized tariff archive. Leave Python assertions enabled.

```bash
python3 -m pip install -r deterministic/requirements.txt
python3 -B deterministic/benchmark.py --profile .91 .35 .86 .42
python3 -B deterministic/benchmark.py --profile .91 .370005 .86 .42
python3 -B deterministic/benchmark.py
python3 -B deterministic/direct.py
python3 -B deterministic/benchmark.py --report verification_summary.json
```

The last command expects a fresh full verification report from `code/verify.py`. It checks the revenue ledger sum and subtracts the upper endpoint of the benchmark interval from the randomized lower bound. It cannot authenticate a report supplied by someone else. All benchmark integrals are recomputed. The comparison uses neither the plots nor saved numerical integrals.

| Quantity | Lower endpoint | Upper endpoint |
|---|---:|---:|
| Symmetric reference | 0.877036169529573769791864 | 0.877036169531377833814678 |
| With the coordinate deduction | 0.877036169547191577046007 | 0.877036169608929028254422 |
| With monopoly restoration, $\mathcal B$ | 0.877036169553203281385932 | 0.877036169614940732594348 |

The projected and restored auction is asymmetric across bidders and goods. At the first example, buyer 1 exits and buyer 2 pays $251999/200000$ for the bundle. In the second example both exit. There the transformed totals are equal and both bundle utilities are zero. This second profile lies on a tie surface.

## Definition and compatibility of the reference

The exact evaluation order is `curve.menu`, `central.menu`, then `prices.menu` for the unchanged regions. Only the symmetric reference uses this same rule for both buyers. Its conditional prices $a,b,P$ are for item 1, item 2 and the bundle, respectively. Select the first utility maximizer in the order exit, item 1, item 2, bundle. Put

$$
 A=2/3,\quad Q=(4-\sqrt2)/3,\quad Z=Q-A,\quad
 t=d+e,\quad \theta=1/2+3e^2/4,\quad D=t-\theta,
$$
$$
 p_*=Q+\eta,\quad A_L=A-\tau,\quad H=p_*-A_L,\quad
 B(k)=1/2+3(A-k)_+^2/4,\quad X=B(A_L-e).
$$

The exact fixed parameters are in `prices.params`. Use $R=1-0.015250930$ in the final reference. The symbol $D$ in these notes denotes a scalar. The wing function $z(s)$ on $[A,C]$ is the nonnegative zero of

$$
 2HD+3e(H-d)(s-A)-(2H-3e(s-A))z-\tfrac32(s-A)z^2.
$$

It decreases from $D$ and stays positive. The polynomial decreases in $z$ and in $s$ on $0\le z\le D$, and the endpoint signs are checked in `base_bounds.py` and `broad.py`. Consequently $T(s)=s+d-z(s)$ increases. The clamped inverse $I$ takes values in $[A,C]$ and satisfies $I(S)\le\max(A,S-d+D)$. The narrow price revision uses a second increasing function $u(x)$ and its clamped inverse, described below.

### Pointwise supply

The following is the analytic argument for the benchmark. The interval programs check scalar inequalities and compute revenue. They do not enumerate all pairs of reports.

Write $S=x+y$ for the sum of a rival report $(x,y)$. In the reference, each price is at least the value of the corresponding allocation to that rival. Also $a,b\le1$ and $\max(a,b)\le P\le a+b$. To see the price bounds, let $q(x)=\max(d,x)$ and $g(x)=\min(e,(x-d)_+)$. Outside $R$ the separate prices dominate their coordinates. Between $C$ and $R$ the singleton prices are capped at $R$ and $P=q(x)+q(y)$, with $g(x)\le q(x)$. If both coordinates exceed $t$ inside $C$, the prices add $e$ to each singleton and $P=S$. For a mixed pair $s>t\ge l$ inside $C$, the large price lies between $s$ and $\max(C,s+g(l))$. The small price $\beta$ is at least $\max(\theta,l+e)$ and $P=s-e+\beta$. Indeed eligibility for a lower price implies $l\le p_*-t<d-D$. Thus $P\ge S$ and $P\ge s+d-D>C$. In the central square, ordinary prices lie between $A_L$ and $\max(C,t+e)<Q$, and $P\le2t<2A_L$. The two central revisions have strong price $A$ and weak price $P-k$ with $Z\le k\le H$, weak price above $t$ and $P\ge\max(Q,S)$. Raising a low singleton and its bundle by the same amount preserves the bounds here since the raised singleton is at most $X$.

These floors exclude two bundles or two sales of the same singleton. It remains to exclude a singleton against a bundle. Suppose buyer $(x,y)$ can strictly gain from item 1 against $(v,w)$, so $x>a(v,w)\ge v$. The reverse bundle cannot win if

$$
 v+w\le P(x,y)\quad\text{or}\quad v\le P(x,y)-b(x,y).
$$

Equality suffices because exit and singletons have priority. By item symmetry one orientation is enough. For a target $(x,y)$ with $\max(x,y)\ge R$, the second inequality follows from separate pricing. In the remaining cases the following checks apply.

* **$x>t$.** The target has $P-b\ge x-e$. If the source $(v,w)$ is exterior, either $v\le H<x-e$ or its first price is at least $\min(R,v+e)$. For an interior source with $w>t$ its first price is also at least $\min(R,v+e)$, including the eligible small-price case. This proves the second inequality. If $w\le t$, the source has $a(v,w)\ge\min(R,v+g(w))$, so $v+w<x+d$. This suffices when $\max(x,y)>C$ or $y>t$. In the remaining mixed target, $t<x\le C$ and $y\le t$, so $P\ge x+d-D>p_*+\tau$. A source with sum at most $p_*+\tau$ is covered. Otherwise the central exceptions do not apply, $v<x\le C$, and $x>a(v,w)\ge\max(A,\min(C,v+e,I(v+w)))$. Hence $v<x-e$ or $v+w<T(x)\le P$, using the target weak-price bound $\beta\ge t-z(x)$.
* **$x\le t$.** A strict source requires $x>1/2$. Only the low exterior tiers and an eligible mixed small price can be below $t$. In particular $v\le H$ or $v+w\le p_*$, and $v\le p_*-t<d$. If $x\le\theta$, only the first exterior tier qualifies, so $v\le Z$. If $x>\theta$ and $y>t$, then $P\ge p_*$ and $P-b\ge H$ by the outer price or the mixed bound $\min(x+y-C,d)$. The same two inequalities hold when $y\le t$ outside the two central revisions. Indeed the reduced price is $\max(A_L,S-H)$ up to $S=p_*+\tau$, and the ordinary price is at most $\max(A,S-d+D)$ above this sum. For $1/2<x\le\theta$ the corresponding lower bound is $P-b\ge Z$, using $P\ge Q$ in the central square and $\min(t+1/2-C,d)>Z$ in mixed rows.
* **Central revisions with $\theta<x\le X$.** Only the case $S\le p_*$ remains. Strict sources have $v\le H$. Otherwise eligibility forces $w<A_L$ and the small price is at least $B(A_L-e)=X$. When $Q<S\le p_*$, $P-b=H$. When $S\le Q$, the inverse reserve on $Z<v\le H$ forces $v\le u(x)$, and $P-b=u(x)>Z$. This also covers equality at the endpoints.

### Deduction and restoration

Put $c=1/200000$. Evaluate the reference at $((x-c)_+,y)$ and the unmodified buyer 2 report. At $x>c$ buyer 1 pays an extra $c$ per unit of item 1. At $x\le c$ withhold that item and charge the old payment. Buyer 2 keeps the reference outcome. For buyer 1 this implements utility $U((x-c)_+,y)$ using the supporting slope zero of the positive part at the kink. Equivalently the prices of item 1 and the bundle both increase by $c$. Buyer 2 faces a fixed transformed rival report under any own deviation. These operations preserve truthfulness, individual rationality and supply.

Every singleton price of the reference is at least $1/2$, and $P\ge Q$. Therefore every type in $D_0=\{w:\max w_j\le1/2,\ w_1+w_2\le Q\}$ exits against every opponent, including on the boundary. Every row against such a type offers $(A,A,Q)$. When buyer 2 reports in $D_0$, restoring exactly these prices for buyer 1 is safe. Buyer 2's allocation and payment stay zero on this set and the entire menu of buyer 1 still depends only on buyer 2's report.

## Derivation of the revenue calculation

For a symmetric reference with singleton prices $a,b$ and bundle price $P$ the mean payment at a fixed rival report is

$$
 \rho=a(1-a)(P-a)+b(1-b)(P-b)
      +P[(1-P+a)(1-P+b)-(a+b-P)^2/2].
$$

The two singleton demand regions are rectangles and the bundle region is a rectangle with a triangle removed. Useful identities are $\rho_a=(2-3a)(P-a)$ and

$$
 \rho=P-P^3/2+\sum_{k\in(P-a,P-b)}[(3P/2-1)k^2-k^3],
$$

counting both terms even if the margins coincide. Before the asymmetric transformation, the total expected revenue is twice the integral of this polynomial over rival reports.

### Base integral and exterior width

The calculation proceeds through intermediate prices to make the changes easy to check. In `base_bounds.py` the initial radius is $r=1-h$ from `prices.params`. The following quantities include both buyers when used in the final sum.

* Extend the outer-interior menu to the whole interior square. Prior to capping, the margins are $q(y)-g(y)$ and $q(x)-g(x)$. Integrating the second identity above gives `unc` from the moments `qm` and `cm`. For a fixed second report, put $k=q(y)-g(y)$ and $j=3r-2$. Integrating the price-cap correction in the first coordinate gives $jkg(y)^2/2+(j+3k)g(y)^3/6+g(y)^4/8$. Its integral in $y$ is `cap`. The remaining term in `ref` integrates separate prices on the exterior.
* On $[0,t]^2$, the old margins are both $d$. Replace the bundle price by $\max(Q,S)$ and start with both singletons at $A$. Above $S=Q$ the change from the monopoly payment is $f(S-Q)$ with $f(z)=(-\sqrt2 z^2+z^3)/2$. Above $A+d$ raising both singletons to $S-d$ changes this by $-3d l^2-l^3$, where $l=S-A-d$. The slice length $2t-S$ gives `cen`. For a high coordinate in $(\theta,t]$, raising the floor to $p_*$ contributes the integral of $f(\eta)-f((S-Q)_+)$ over $S<p_*$. Reducing the other singleton to $A_L$ costs $3(P-A)\tau^2/2+\tau^3$ over $S\le p_*+\tau$. These give `lift` and `strip`.
* In the mixed region, raising the large singleton to at least $A$ gains $(3d\delta^2-\delta^3)/2$ with $\delta=(A-s-g(l))_+$ for reports $s>t\ge l$. This gives `va`. For $s\le A$ the remaining weak-price derivative along $P=s-e+\beta$ with strong price $A$ is $2(B(s-e)-\beta)$. Put $s_1=A-\sqrt{4(t-1/2)/3}+e$. Integrating up to $s_1$ gives `vb`. From $s_1$ to $A$ only the eligible interval changes, giving `vw`. On the changed slices the large singleton equals $A$, since $s+B(s-e)-t\le s_1$ below $s_1$ and eligibility entails $l<d$ above it.
* Above $A$ the weak-price reduction is $z=z(s)$ on an interval of width $H$. With $w=s-A$ the gain is $H[2z(D+3ew/2)-z^2]$. The inverse guard raises a singleton through price level $s$ on slices $0\le u=s-x<e$ and $d+u-z(s)<y\le d+u$. This follows by imposing $x+g(y)\le s$, $x+e>s$ and $x+y>T(s)$. Here $P=x+q(y)$ and integrating $P-s$ over the slice gives $edz-ez^2/2+z^3/6$. Subtract $3w$ times this quantity from the gain to obtain the integrand $\Phi(w,z)$ used in `vg`. Its derivative vanishes at the wing root. For $W=C-A$, $m=2H-3eW$ and $L=2H+3WD$, the negative second derivative is in $[m,L]$. At a rational quadratic trial with derivative residual $g_0$, the correction is between $mg_0^2/(2L^2)$ and $g_0^2/(2m)$. Polynomial integration includes the factor four for the two orientations and two buyers.
* The intermediate exterior prices have cutoff $z_0$ and allocation multiplier $\lambda$. Adding `collar1`, `collar2_H` and the `radius.corrected_bounds` exterior correction replaces the old separate price $t$ over $[0,H]$ by $1/2$ up to $Z$ and $\theta$ above it. The multiplier cancels. Moving the reduced central price to $\max(A_L,S-H)$ gains $4D(H\tau^3+3\tau^4/8)$ by integrating $\rho_b$ over the strip. Collecting the terms in the exterior width in `ref` and the exterior correction gives `radius_polynomial` up to a constant. Substitute the final width $1-R$ and subtract its value at $h$.

### Price curve

On the first revised target $\theta<x\le X$, $x+y\le p_*$, replace $(A,A_L,p_*)$ by $(A,P-H,P)$ with $P=\max(x+y,H+B(H))$. The derivative with respect to the weak price is $2(B(H)-b)$. With $\delta=A_L-B(H)$, integration gives the gain $4(X-\theta)\delta^2(p_*-(X+\theta)/2-\delta/3)$ in `central.py`.

On the second target $\theta<x\le X$, $x+y\le Q$, the weak price is $B(u)$ and the bundle price is $u+B(u)$. The associated price floor at source coordinate $z\in(Z,H]$ is the clamped inverse of $u$. For $x=1/2+3(e+l)^2/4$, $k=t-x$, set

$$
 W_x=\frac{2H(x-\theta)}{3e(d-H-k)+3k^2/2},
\qquad L(x)=(1-R)(2x-1)+3el^2/2+l^3+2(x-\theta)W_x+3eW_x^2/2.
$$

The three costs of raising the reserve through $x$ come from the exterior, eligible mixed rows with $A-l<s\le A$, and the wing interval $A<s<A+W_x$ obtained by inverting $z(s)=t-x$. They follow by integrating the weak-price derivative over those intervals. Let $f(z)=z(2-3B(z))$. The equation $(Q-x)f(u(x))=L(x)$ has a unique increasing solution in $(1/5,41/200)$ on the given range. The left side increases in $u$ and the right side increases in $x$. In particular $W_x$ increases by the denominator inequality tested in `curve.py`. The gain is

$$
 4\int_\theta^X\left[(Q-x)\int_{u(x)}^H f(z)\,dz-(H-u(x))L(x)\right]dx.
$$

For fixed $u$ the bracket decreases with $x$. The specified $u(x)$ maximizes it in $u$ by differentiation, so the optimized bracket also decreases. The program uses rational bisection, the polynomial primitive, and left and right sums over 8,192 intervals. It bounds $\sqrt2$ using integer square roots.

### Asymmetric corrections

With $d_0=a+b-P$, $I=\mathbb E[1-P+d_0(1-3P/2)]$ and $E_j=\int_0^1\rho(\mathrm{menu}(j,y))\,dy$, the deduction changes total revenue by

$$
 c(I+E_0-E_1)-c^2+2c^3/3 .
$$

For fixed first coordinate $s$, write $T_0(s)$ for the reference mean total payment and $q_1(s)$ for buyer 1's mean allocation of item 1. The change of variables gives $cT_0(0)-\int_{1-c}^1T_0(s)ds+c\int_0^{1-c}q_1(s)ds$. Buyer 1's edge payments against fixed prices average $b(1-b)$ and $P-(P-a)^2$. Its first-item marginal is $1-a+d_0(1-b)+d_0^2/2$. Averaging the resulting expression under coordinate exchange gives $I$, and the other bidder supplies $E_0-E_1$. For $s=1-t'>R$, the first buyer's mean payment falls from the upper edge by $t'-t'^2/2$ and the other's rises by $t'-t'^2$. This follows from the separate prices at the exterior and the interior singleton cap $R$. Also $q_1(s)=s$. Substitution gives the formula.

The program `integrals.py` encloses these three integrals by adaptive rectangular subdivision. It uses affine forms with integer scale $2^{40}$, centered coordinates, and a remainder that covers products of displacement bounds and rounding. If a branch is unresolved, `broad.py` takes a union of possible prices at scale $2^{30}$. Tables enclose monotone roots by sign-checked endpoints. Derivative bounds refine the wing and its inverse, including slope zero across clamping boundaries. Integrand symmetry permits transposing the symmetric reference rows only. The separate `direct.py` check integrates $2\rho$ on the reference rows by this same rectangle machinery. It checks the scale of the base revenue without the staged revenue formulas. Its wider interval cannot establish the last digits of the comparison.

Finally $\rho(A,A,Q)-\rho(A+c,A,Q+c)=c^2$ by substitution. Multiply by $|D_0|=1/12+\sqrt2/9$ to obtain the restoration correction. The auxiliary calculation relies on these analytic reductions and the interval implementation. It gives a comparison with this single deterministic auction.
