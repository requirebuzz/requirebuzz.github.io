# Log-concavity of Ooms spectra in signed Euclidean remainder families

29 November 2026

## 1. The result

**Theorem.** Let $`h,r\ge2`$, $`\epsilon\in\{-1,1\}`$, and $`b=hr+\epsilon`$. For every $`q\ge0`$, take either
```math
a=qb+r,\qquad a=qb+(b-r).
```
In the type-A maximal parabolic $`W(a,b)`$, the rising-half first differences of the Ooms multiplicities are log-concave. The multiplicities are strictly log-concave at every internal point of the support.

This proves cases of Mayers and Russoniello's conjecture [1] and of Coll's stronger first-difference conjecture [2, Conjecture 8.1]. Coll's Theorem 1.2 establishes log-concavity of the multiplicities for signed residues $`1,2,3`$. The residue parameter $`r`$ above is unbounded. Coprimality follows from $`b=hr+\epsilon`$. We use Coll's Euclidean recursions and his strict unimodality theorem, which gives positivity of the rising-half differences.

## 2. Difference formula and reversal

Write $`I_d=1+z+\cdots+z^{d-1}`$, $`I_0=0`$, and $`Y^\vee(z)=Y(z^{-1})`$. Start from histograms $`(z,1)`$ for $`W(1,1)`$. The left and right Euclidean operations send $`(A,C)`$ to $`(z(A+C),C)`$ and $`(zA,A+C)`$. For the seed $`W(r,b)`$, they give
```math
\epsilon=1:\quad (A,C)=(z^{h+1}I_r,\ 1+zI_rI_h).
```
```math
\epsilon=-1:\quad (A,C)=(z^hI_r,\ I_{r-1}+zI_rI_{h-1}).
```
Put $`\ell=\deg A`$, $`V=C^\vee C`$, and $`G=C+(1-z^{-1})A`$. The product
```math
P=Cz^\ell G^\vee=z^\ell V+C(1-z^r)
```
has nonnegative coefficients $`p_i`$, of total mass $`b^2`$, on $`0\le i\le2\ell-1`$. Let $`e_i=\sum_{k\le i}p_k`$, and put $`v_i=[z^i]V`$ and $`T_t=\sum_{i=1-t}^{t}v_i`$.

In Coll's sign convention the rising-half differences after $`q`$ left operations are
```math
D_t(q)=e_{q+\ell-t}-e_{q+\ell+t}+T_t,\qquad 1\le t\le q+\ell.
```
Indeed, insert $`z^qA+zI_qC`$ into the spectral identity $`M=A^\vee A+A^\vee C+C^\vee C-1`$. The seed symmetry $`M^\vee=zM`$ yields
```math
(1-z)M_q=z^{-q}A^\vee C-z^qAC^\vee+
 V\left(\sum_{i=-q}^{-1}z^i-\sum_{i=1}^{q}z^i\right).
```
Taking the coefficient of $`z^{-t}`$ gives the formula.

Replacing $`r`$ by $`b-r`$ reverses the coefficients of $`P`$ and preserves $`V`$. To see this, let $`(A_0,C_0)`$ denote the histograms for $`W(r,b-r)`$. The right operation gives $`C=A_0+C_0`$, $`G=C_0+zA_0`$. A block interchange interchanges and reverses the histograms up to a common monomial, as follows by conjugating left into right operations. After interchange and a right operation the new histograms give $`C'=z^{\ell-1}C^\vee`$ and $`z^\ell(G')^\vee=G`$. Thus $`P'=z^{2\ell-1}P^\vee`$. In cumulative notation, $`e'_n=b^2-e_{2\ell-2-n}`$; the reflected difference is $`D_t(-q-2)`$ evaluated by the same coefficient formula.

## 3. Central indices

Write $`m=\min(h,r)`$, $`M=\max(h,r)`$, $`F=(1-z)C`$, $`J=(1-z^r)F`$, and $`K=FF^\vee`$. For an integer $`i`$ put
```math
S(i)=(m-|i|)_+,\quad
B(i)=2S(i)+\mathbf1_{|i|=m}-\mathbf1_{|i|=1},\quad
U(i)=S(i)+\mathbf1_{i=\epsilon m}-\mathbf1_{i=0}.
```
Then $`K_i=B(i)-U(i-M)-U(-i-M)`$. For the plus sign, $`F=L_m-z^{M+1}I_m`$, where $`L_m=I_{m+1}-z`$. For the minus sign, $`F=I_m-z^{M-1}L_m`$ when $`r=M`$ and $`F=z^m L_m^\vee-z^M I_m`$ when $`r=m`$. These factorizations give the coefficient identity by direct multiplication. In particular $`B`$ is symmetric and nonincreasing on nonnegative indices, and $`U\ge0`$.

Put $`H_t(u)=\sum_{i=u-t+1}^{u+t}K_i`$. Since $`(1-z)P=-z^{\ell+1}K/(1-z)+J`$, the two ordinary second differences at $`t`$ are
```math
H_t(q)-H_t(0)+J_{q+\ell-t+1}-J_{q+\ell+t+1}
```
for the seed $`r`$, and
```math
H_t(u)-H_t(0)+J_{\ell-u-t}-J_{\ell-u+t},\qquad u=q+1,
```
for the seed $`b-r`$. We show that both are nonpositive at $`2\le t\le M-1`$.

For $`1\le w<t`$, with $`k=M-t\ge1`$, the loss in moving the window by one is
```math
H_t(w-1)-H_t(w)=B(t-w)-B(t+w)+U(w-k)-U(-w-k)\ge0.
```
The inequality for $`U`$ follows from $`|w-k|\le w+k-2`$, accounting for the unit point corrections at zero and at the endpoint. For the original seed and $`q<t`$, the left $`J`$-term is nonpositive and the right one nonnegative. In the order $`r=M`$ the earlier coefficient in the left difference $`F_i-F_{i-r}`$ is still in the nonnegative initial block, whereas $`F_i\le0`$. In the order $`r=m`$ the negative part of $`F`$ is a contiguous suffix, so the same inequality follows.

For the reflected seed and $`u<t`$, the right $`J`$-term is nonnegative and the left one is at most 1. For $`t\le m`$, already $`B(t-1)-B(t+1)\ge1`$. For $`t>m`$, positive $`J_{\ell-u-t}`$ requires $`F_{\ell-u-t}=1`$, by the explicit form of $`F`$. This requires $`u\ge k`$ in the plus case and $`u\ge k-1`$ in the minus case. If $`k\ge2`$, step $`w=k-1`$ gives at least one unit of loss from the $`U`$ terms. If $`k=1`$, step 1 suffices except for the minus sign at $`m=2`$. There step 2 suffices if $`u\ge2`$. For $`u=1`$, the left coefficient index is 1; its $`J`$-coefficient is zero when $`r=m=2`$, and is cancelled by the right one when $`r=M`$.

For shifts at least $`t`$, the shifted window is positive and its mass is at most $`\sum_{i=1}^{2t}B(i)`$. At $`t<m`$, the loss of the triangular part $`2S`$ is $`2t(t+1)-d(d+1)`$, $`d=(2t-m)_+`$. The central shifted-kernel mass is at most $`t^2+2`$, and the point corrections in $`B`$ cost at most 2. At $`t\ge m`$, the central $`B`$-mass is at least $`2m^2-1`$, the shifted-kernel mass is at most $`(m-1)^2+2`$, and the positive $`B`$-mass is at most $`m^2-m`$. Both shifted-kernel bounds improve by 2 for the plus sign. The $`J`$-difference is at most 1 for the original residue and at most 3 for the reflected one, since $`-2\le J_i\le1`$. These estimates suffice except potentially in the reflected minus case with $`m=2`$ or $`m=3,t=2`$. When $`m=2,t\ge3`$ the central $`B`$-mass is the full 8. When $`m=2,t=2,M\ge4`$ the shifted-kernel mass is at most 1. When $`m=3,t=2,M\ge4`$ it is at most 3. This leaves only $`(m,M,t)=(2,3,2),(3,3,2)`$, checked by direct substitution in the verifier; the shifted terms vanish for $`u>\ell+t`$.

## 4. Exterior and boundary differences

Here $`e`$ denotes the cumulative sequence for the chosen residue. For $`t\ge\ell`$ the difference equals $`e_{q+\ell-t}`$. At the join $`n=q`$, its next neighbor is $`e_{q+1}-1`$, so log-concavity of $`e`$ suffices there.

The exterior $`e`$ is ordinarily concave at $`n\ge\ell`$. For the original seed its second difference is
```math
s_{n+1}=-(v_{n-\ell}-v_{n-\ell+1})+J_{n+1},\qquad s_i=p_i-p_{i-1}.
```
The superlevel sets of $`C`$ are nested intervals, so their pairwise overlap lengths decrease weakly under nonnegative translation. The full-support pair supplies one unit of decrease in $`v_k-v_{k+1}`$ for $`k<\ell`$, which suffices when $`J_{n+1}=1`$, since then $`n-\ell\le r-1`$. For the reflected seed the second difference is $`-s_{2\ell-1-n}`$. For $`1\le i\le\ell-1`$, the same overlap argument gives $`s_i=v_{\ell-i}-v_{\ell-i+1}+J_i\ge0`$ unless potentially $`J_i=-2`$. In the plus case such $`i`$ is at least $`M+1`$, and the level-two interval has length $`\ell-3\ge m-1`$; its self-overlap supplies the additional unit. In the minus case $`i\ge M-1`$, and length at least $`\ell-3`$ suffices when $`M\ge4`$. The smaller minus seeds are checked directly in the verifier.

The remaining centers are $`n=q+j`$, with $`1\le j\le m`$ for the plus sign and $`1\le j<m`$ for the minus sign. At the center and its two neighbors use
```math
D_{q+j}=e_{q+j}-\delta_j+\rho_{j-q-1}+
 (1+\mathbf1_{m=M})\mathbf1_{j=j_*}.
```
Here $`j_*=m+1`$ in the plus case and $`j_*=m`$ in the minus case. The deficits are $`\delta_j=(j^4+11j^2)/12`$ in the plus case and $`\delta_j=\binom{j+3}{4}+\binom{j+2}{4}`$ in the minus case. The tail term $`\rho_u`$ is zero for $`u\le0`$. For positive $`u`$, at the original and reflected seeds respectively, it is
```math
\begin{aligned}
\epsilon=1:\quad
\rho_u &= \binom{u+1}{2}+\binom{u+2}{4}, &\quad
\rho_u^{\mathrm{ref}} &= 1+u(u-1)+\binom{u+1}{4},\\
\epsilon=-1:\quad
\rho_u &= \binom{u+3}{4}, &\quad
\rho_u^{\mathrm{ref}} &= [z^{u-1}]X/(1-z)^5 .
\end{aligned}
```
with $`X=1-z+z^2`$. In the plus case the head and reversed tail of $`C`$ begin with $`1,1,2,\ldots`$ and $`1,2,3,\ldots`$, so the overlap $`v_{\ell-j}`$ has baseline $`(j^3+5j)/6`$. In the minus case both begin with $`1,2,3,\ldots`$, giving baseline $`\binom{j+2}{3}`$. At $`j=j_*`$ the overlap loses $`1+\mathbf1_{m=M}`$ at the endpoints. Summing the overlaps gives $`\delta_j`$ and the stated correction. The tail term is the sum of the last $`u`$ coefficients of the applicable $`P`$, obtained by multiplying the two end sequences. For $`n\ge\ell`$ this term vanishes on the triple. The second difference of $`\delta`$ is $`j^2+2`$ or $`(j+1)^2`$, so the correction of at most 2 at the endpoint preserves convexity of the subtracted deficit. Thus ordinary concavity of $`e`$ covers this tail too.

## 5. Finite symbolic verification

For the remaining centers $`1\le n<\ell`$, write $`\mathcal C=(1-z)^2C`$ and $`\mathcal G=(1-z)^2z^\ell G^\vee`$. In the plus case their factorizations are
```math
\mathcal C=X-z^{m+1}-z^{M+1}+z^{\ell+1},\qquad
\mathcal G=X(1-z^r+z^\ell)-z^{h+1}.
```
In the minus case with $`r=M`$,
```math
\mathcal C=1-z^m-z^{M-1}X+z^{\ell+1},\qquad
\mathcal G=X(1-z^m-z^M)+z^{\ell+2}.
```
For $`r=m`$ add $`(1-z)^2(z^{M-1}-z^{m-1})`$ to $`\mathcal C`$. The cumulative series has numerator $`\mathcal C\mathcal G`$ and denominator $`(1-z)^5`$. For the reflected seed the numerator is reversed at degree $`2\ell+3`$. The verifier discards shifts above $`\ell`$. For a monomial of degree $`w`$ with $`n\ge w-1`$, its three coefficients, scaled by 24, use the polynomial
```math
(x-w+1)(x-w+2)(x-w+3)(x-w+4),\qquad x=n-1,n,n+1.
```
If $`n<w-1`$ all three are zero.

The verifier splits the parameter lattice into $`M=m+d,\ m=d+g`$ with $`d,g\ge0`$, and $`M=2m+1+d`$ with $`d\ge0`$. It imposes $`m\ge2`$. Each free base coordinate is split into its first eight values and a shifted nonnegative coordinate. It verifies the order of affine cutoffs by their coefficient signs, then partitions the admissible interval for $`n`$ at these cutoffs. Every consecutive interval is covered by splitting its nonnegative affine width into summands. A bounded offset lies in a completed prefix plus one summand. For a summand $`kx`$, write the offset inside it as $`ky+s`$ with $`0\le s<k`$; the upper bound becomes $`x=y+w+\mathbf1_{s>0}`$ with $`w\ge0`$. Negative constant terms in a width are handled by splitting at coordinate thresholds. For $`j`$, split parity to make $`\lfloor n/2\rfloor`$ affine, and partition its interval according to the presence of $`\rho`$ and the endpoint correction.

The code expands each log-concavity determinant after these substitutions and checks every integer coefficient for nonnegativity. It checks 26,564 exterior and 224,362 boundary polynomials, with 1,811,465 nonzero coefficients. Thus the finite computation certifies unbounded parameters. An independent evaluation compared 8,468 spectral polynomial products, of which 2,934 were also computed directly from the directed meander.

[Download the exact Python/SymPy verifier](https://requirebuzz.github.io/verify-ooms-signed-remainders.py).

Strictness for the multiplicities follows by summing the positive log-concave differences. If $`S_i=\sum_{j=0}^i u_j`$ for a positive log-concave sequence $`u`$, then
```math
S_i^2-S_{i-1}S_{i+1}
=u_0u_i+\sum_{j=1}^i(u_ju_i-u_{j-1}u_{i+1})>0
```
by monotonicity of ratios. The equal central pair gives strict inequalities against its smaller outer neighbors, and symmetry supplies the other half.

## References

1. Nicholas Mayers and Nicholas Russoniello, *Seaweed algebras and the unimodal spectrum property*, Communications in Algebra (2026), doi:10.1080/00927872.2026.2630271. Conjecture 75 refers to the numbering in [arXiv:2306.10154](https://arxiv.org/abs/2306.10154).
2. Vincent E. Coll, *Ooms spectra of Frobenius maximal parabolics: strict unimodality and Euclidean log-concavity* (2026). [arXiv:2609.27153](https://arxiv.org/abs/2609.27153).

**Provenance.** ChatGPT generated the proof and prepared this exposition at the request of the person sharing it.
