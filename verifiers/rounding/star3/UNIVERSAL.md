# The degree-24 star estimate

The ratio for rounding any supplied half-integral symmetric subtour point with nonnegative metric costs is at most
$$
 \rho=\frac{5926578}{4066973}=1.4572454747\ldots .
$$
The conclusion bounds expected tour cost relative to the supplied point. For the corresponding LP gap statement the supplied point must be optimal. This supplementary argument uses the lemmas of Section 2. The polynomial has been checked separately. The cone subdivision has one implementation.

## Inputs and notation

Use the hierarchy, split graph and spectral estimates of Section 2 of the paper. Start with the trace inequality before applying the quadratic minorant.

At a simple leaf, after deleting the root, consider any partition into $k+1$ blocks with $u$ nonsingletons. For $k>0$ the $m=2k+B$ crossing copies satisfy $B\ge u$. Retain the union of two edge-disjoint quotient spanning trees. On its $2k$ indices let $R=I-2K$ be the limiting symmetric orthogonal reflection of the balanced cut-space projection, with zero diagonal. Set $r_{ij}=R_{ij}^2$ and let $D_*$ be its ordered squared mass on pairs disjoint in the original atom. Write $\ell$ for the sum of complementary graphic ranks on the retained set minus k.

## Cubic minorant

For the uniform even law U, the fourth moment and the conditional test matrix in Section 2 give
$$
16(E_U\ell-k/2)\ \ge\
2k-\sum_{i,j}r_{ij}^2
-\sum_{\text{full stars}}\sum_{\rm perm}R_{ij}R_{jh}R_{hl}R_{li}
+\frac14\sum_{i\ne j}\frac{g_{ij}^2}{1-q_{ij}}.
$$
Here $g_{ij}=R_{ij}(1-r_{ij})$ less the two three-step detours within the full star containing the pair, if present. On disjoint pairs $q=0$. On incident pairs $q=(1-x)/4$, where x is the row mass from i to other retained edges at the common endpoint. Indeed the remaining spectral credit tested with entry $t_{ij}$ contributes at least $16(1/4)[2(g_{ij}/4)t_{ij}-(1-q_{ij})t_{ij}^2]$ in this scaling. Use $t_{ij}=g_{ij}/[4(1-q_{ij})]$.

Multiply the previous reciprocal lower polynomial by q and add one. This preserves its contact at $q=1/6$ and reduces the error by the factor q. Specifically
$$
 \frac1{1-q}-\left(1+q+\frac{24q^2}{25}+\frac{36q^3}{25}\right)
 =\frac{q^2(6q-1)^2}{25(1-q)}\ge0 .
$$
Thus the new factor on incident pairs is
$f(x)=1+(1-x)/4+3(1-x)^2/50+9(1-x)^3/400$.

## Row allocation with exact polynomial checks

In one row let $A,B$ be the endpoint masses and $d=1-A-B$. Expand the first two terms as ordered distinct triples using unit row mass. Outside the two internal endpoint groups, the triples and the disjoint bonus give at least
$1-A^2-B^2-d^2+d(1-d)^2/4$, since each disjoint entry has squared mass at most d. Give each endpoint
$$
 W=x(1-x),\qquad H(x)=W[1+(1-2x)(885/1000+23889W/10000)].
$$
Write $s=A+B,h=A-B$. Subtract $H(A)+H(B)$ from the available amount and divide by $d/80000$. The resulting polynomial is even in h and concave quadratic in $h^2$. Check $h=0,s$, dividing respectively by $s,8s$. After $s=y/(1+y)$ and multiplication by $(1+y)^3$ the results are
$$
40711y^3+42844y^2-12556y+9200,\qquad
21350y^3+67739y^2-239y+1150 .
$$
The same transform on $10000H/W$ gives $1150y^3-2739y^2+62739y+18850$. Each is nonnegative by the quadratic discriminant on the three consecutive terms surrounding its negative term. Use continuity at the boundary. [Exact symbolic check](row.py)

## Star estimate with exact integer proof

Orient the original singleton star outward and restrict $-R$ to its four slots, padding missing slots by zeros, to obtain M. Put
$$
 x_i=\sum_jM_{ij}^2,\quad
 L=\sum_{\rm perm}(M_{ij}^2M_{jh}^2-M_{ij}M_{jh}M_{hl}M_{li}),\quad
 b_{ij}=M_{ij}(1-M_{ij}^2)-M_{hl}(M_{ih}M_{jl}+M_{il}M_{jh})
$$
with h and l the remaining two slots. Then
$$
 L+\sum_i H(x_i)+\tfrac14\sum_{i\ne j} f(x_i)b_{ij}^2
 \ \ge\ \gamma(2-\sum_i x_i),\qquad \gamma=8917/4000.
$$
By the star reduction in Section 2, the nonnegative voltage transfers and a nonnegative eigenvector of eigenvalue one reduce the domain to $M_{ij}=w_{ij}/\sqrt{d_i d_j}$ for six nonnegative weights of positive degrees $d_i=\sum_j w_{ij}$. A separate block outside the positive support has at most two slots and contributes only nonnegative terms after moving the mass term left. Missing slots follow by limits.

[strong.py](strong.py) uses $a=2229250,b=1000000,D=\prod_i d_i,U_{ij}=w_{ij}^2d_hd_l,X_i=\sum_jU_{ij}$ and clears by $1600bD^6$. In detail,

* $D^3L=2D\sum_{e<e'\ {\rm adjacent}}U_eU_{e'}-8D^2\sum_Q\prod_{e\in Q}w_e$ for the three undirected quadrilaterals Q.
* The code's base is $2bD^3$ times the slack before the square bonus with H replaced by $2W(1-x)$. For $P=X_i(D-X_i)$, add $P[(47778b/10000)P-(230b/1000)D^2](D-2X_i)$ to the base multiplied by $D^2$, once per slot. Multiply the result by $800D$.
* $D^3 b_{ij}^2=d_hd_l[w_{ij}(D-U_{ij})-d_i d_j w_{hl}(w_{ih}w_{jl}+w_{il}w_{jh})]^2$. Multiply by b and the sum of the two endpoint factor numerators $400D^3 f(X_i/D)$. These are $400D^3+100D^2Y+24DY^2+9Y^3$, $Y=D-X_i$.

Total degree 24 fits base-32 exponent packing. The code verifies that the 30 representatives and slot permutations cover all 720 weight orders. On each ordered cone use nonnegative successive increments, rescaling the last by 16. A negative term of magnitude t is canceled using available positive terms of magnitudes u,v only after checking coordinatewise midpoint equality and $4uv\ge t^2$. This is AM–GM. Where needed, subdivide the original cone by the two orders of a pair of its variables and retry on both children. The four shards in [star.log](star.log) cover 552 terminal cones and 32,905 such cancellations. The certificate is regenerated deterministically from the integers in the script.

## Summation and rounding

The $k+1-u$ singleton stars use at most $2k-D_*$ ordered incident mass. Omitted internal triples dominate their cyclic terms by pairing two products and using $2ab\le a^2+b^2$, summed over permutations. Other unused terms are nonnegative. Consequently
$$
 E_U\ell\ge k/2+\gamma(D_*+2-2u)/16.
$$
For the complement-symmetric biased law L with incident sign mean $-a$ and disjoint upper bound b, the first trace estimate in Section 2 gives
$E_L\ell\ge (1+a)k/2-(a+b)D_*/4$.
The cycle word lemma supplies $a=3/13,\ b=121/169$. In the split graph prescribe link rate $4/5$, use marginal amplitude $1/5$, the fixed-pair three-link parity inequality and the certified floor $12/65$ within a cycle. Independently flip each monochromatic cycle. Mix this row with weight $10/13$ and the whole-color row with weight $3/13$. All incident disagreements are $8/13$. The finite words and tail are checked in [exact.py](../exact.py).

Use L with probability $\theta=\gamma/[\gamma+4(a+b)]$, otherwise U. Then
$$
 \theta=1506973/4066973,\quad t=a\theta=347763/4066973,\quad
 z=(1+t)/2,\quad g=(1-\theta)\gamma/16,\quad \beta=(1-z)/4 .
$$
The disjoint coefficient cancels, giving $E\ell\ge zk+2g(1-u)$. Complement symmetry gives expected connector deficit at most
$(k-E\ell)/2\le(1-z)k/2+g(u-1)\le\beta m$
because $g\le\beta$ and $B\ge u$. One block costs nothing. Integrate over Kruskal thresholds and double purchases to bound the total expected charge by $1/2+2\beta$ times the sum of the inner copy prices. This argument gives an aggregate price bound. The star probabilities are $z/4$ for each specified pair and $1/2-3z/4$ for each constant state. Since $t\le1/7$, use the earlier four-cut gluing, doubled triangle, small kernels and top root with this common z. The resulting ratio on $2x$ copies relative to x is $1+4\beta=(3-t)/2$. Metric shortcutting completes the claim.

The same calculation works for any stronger uniform disjoint floor d by setting $b=1-2d$, capping t at $1/7$ if necessary and reducing the biased probability to $t/a$. This leaves nonnegative disjoint coefficient. For different leaf types use a common t no larger than any guaranteed local value. See [the arithmetic checks](../check_v3.py).
