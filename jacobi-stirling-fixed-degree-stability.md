# Fixed-Degree Stability Certificates for Jacobi-Stirling Descent Polynomials

29 November 2026 · Version 1 · Research note

## 1. Results and scope

Let $A_{n,i}(x)$ be the Jacobi-Stirling descent polynomial with $i$ deleted barred letters, using internal descents and removing the common factor $x$ in Gessel, Lin and Zeng [1]. Thus $A_{1,0}=1+x$, $A_{1,1}=1$, and $\deg A_{n,i}=2n-i-1$. For $d\ge0$, put $N=d+1$ and $m=\lceil N/2\rceil$, and define

```math
H_d(x,u)=\sum_{n=m}^{N} A_{n,2n-N}(x)u^n,
\qquad h_d(x,u)=u^{-m}H_d(x,u).
```

A nonzero real polynomial is **real stable** if it does not vanish when every variable has strictly positive imaginary part. For a univariate real polynomial, this is equivalent to having only real zeros.

More explicitly, order the letters as $\overline1<1<\overline2<2<\cdots<\overline n<n$. Delete a set $S$ of barred letters from the multiset $\{\overline1,1,1,\ldots,\overline n,n,n\}$ and consider permutations in which all entries between two copies of an unbarred letter are larger than that letter. Let $A_{n,S}(x)$ count these permutations by the number of adjacent descents, without an added terminal descent. Then $A_{n,i}=\sum_{|S|=i}A_{n,S}$.

**Theorem A (exact finite stability).** For every integer $0\le d\le15$, each of the following polynomials is real stable:

```math
\begin{aligned}
&H_d(x,-u),\\
&R_d(x,v)=v^{d+1}H_d(x,1/v),\\
&M_d(x,-w)=(1-x)^{d+1}H_d\!\left(x,-\frac{w}{1-x}\right).
\end{aligned}
```

The finite part of the proof uses integer polynomial discriminants and exact Bernstein subdivision. It covers every real parameter value, rather than a sampled set of parameters. A complete executable verifier and its output table are given in Section 6.

Two general statements explain the certificate. First, for every $d$, real stability of $H_d(x,-u)$ is equivalent to real-rootedness in $x$ of $h_d(x,a)$ for **every real** $a$. We determine the half-plane orientation by an explicit, strictly positive root-velocity formula at $x=0$. Second, for any polynomial with nonnegative coefficients, the reciprocal and perspective transformations appearing above give equivalent stability conditions. Both statements hold without a bound on $d$.

This note does **not** prove Gessel-Lin-Zeng Conjecture 15 in full. Stability in every degree would imply that conjecture by coefficient extraction, but the converse is not established here. Nor does the finite theorem assert an improved numerical range for the original one-variable conjecture: its assertion is the stronger, two-variable property of the specified diagonal sums. For example,

```math
R_d(x,v)=\sum_{r=0}^{\lfloor(d+1)/2\rfloor}
A_{d+1-r,d+1-2r}(x)v^r.
```

Theorem A therefore also proves real-rootedness in $x$ after every real specialization of $v$ in these degrees.

Ma and Wang [2, Theorem 2 and Corollary 2] prove the infinite families $i=1,2,3,n-2,n-1$, including arbitrary nonzero nonnegative mixtures over deletion sets; the endpoint families $i=0,n$ were already known [1]. Their insertion lemmas are prior results. The present note provides independently derived diagonal identities and reproducible finite certificates; it makes no claim of priority or of peer review.

Multivariate stable refinements related to these permutations have also been studied in [4,5]. The fixed-multiplicity results inspected in [4] do not directly identify the changing-multiplicity sum above. The full text of [5] was unavailable during this comparison, so this note does not assert that its general results cannot imply some of the statements here. The results and verification below are presented independently of that unresolved literature comparison.

## 2. A recurrence at fixed degree

For a polynomial $f$ of degree $k$, define

```math
D_Lf=(1+Lx)f+x(1-x)f',
\qquad T_sf=D_{s+k}f.
```

The degree dependence in $T_s$ must be retained. It is linear on polynomials of the same degree. The insertion recurrence [2, Section 4] is

```math
A_{n+1,i}=D_{3n-i+1}
\left(D_{3n-i}A_{n,i}+A_{n,i-1}\right),
```

with out-of-range terms zero. For $s>0$, applying $T_s$ to a polynomial with positive leading coefficient and simple negative zeros produces one additional simple negative zero, interlacing the input zeros. Indeed, at an input zero $r<0$, the value is $r(1-r)f'(r)$, and the signs at these zeros, at zero, and at negative infinity account for all the new roots. This is the standard insertion argument [2, Lemma 2].

A deletion set corresponds to a composition of $N$ with parts 1 and 2: a deleted barred letter contributes 1, and a retained barred letter contributes 2. If the composition has $n$ parts, its operator word uses the label $j$ as many times as part $j$, except that the first part contributes one fewer occurrence of $T_1$. The word acts on 1 in increasing order of its labels. This also follows directly from the two insertion operations in [2, equations (8)-(9)].

Let $F_{d,n}$ be the sum for compositions ending in 1, and $G_{d,n}$ the sum for compositions ending in 2. Then

```math
\begin{aligned}
F_{d,n}&=T_nH_{d-1,n-1},\\
G_{d,n}&=T_nF_{d-1,n},\\
H_{d,n}&=F_{d,n}+G_{d,n}=A_{n,2n-d-1}.
\end{aligned}
```

The initial values are $F_{0,1}=1$ and zero elsewhere. The second recurrence changes the last part from 1 to 2; it includes $G_{1,1}=T_1F_{0,1}$. All nonzero polynomials in degree $d$ have degree exactly $d$ in $x$.

Writing $F_d=\sum_n F_{d,n}u^n$ and similarly for $G_d$, set

```math
\mathcal L_d=1+(d-1)x+x(1-x)\partial_x+xu\partial_u.
```

The recurrence becomes

```math
F_d=u(\mathcal L_d+x)H_{d-1},
\qquad G_d=\mathcal L_dF_{d-1},
\qquad H_d=F_d+G_d.
```

For instance, $H_0=u$, $H_1=u(1+x)+u^2(1+2x)$, and

```math
H_2=u^2(2+12x+6x^2)+u^3(1+8x+6x^2).
```

## 3. Root orientation in every degree

Put $P_N(u)=H_{N-1}(0,u)$ and $Q_N(u)=\partial_xH_{N-1}(0,u)$ for $N\ge1$. Introduce $P_0=1$, $Q_0=0$. Counting compositions gives

```math
P_1=u,\qquad P_N=u(P_{N-1}+P_{N-2}),
\qquad P(z):=\sum_{N\ge0}P_Nz^N=\frac1{1-uz-uz^2}.
```

Since $[x]T_sf=2[x]f+(s+\deg f)f(0)$, the two-state recurrence gives, for $N\ge2$,

```math
\begin{aligned}
Q_N={}&2uQ_{N-1}+4uQ_{N-2}\\
&+u(N-1+u\partial_u)P_{N-1}\\
&+u(3N-5+3u\partial_u)P_{N-2}.
\end{aligned}
```

In particular, $Q_1=0$ and $Q_2=u+2u^2$. Summing the recurrence yields

```math
Q(z):=\sum_{N\ge0}Q_Nz^N
=\frac{uz^2(1+2u+8uz+8uz^2)}
{(1-uz-uz^2)^2(1-2uz-4uz^2)}.
```

The Chebyshev polynomial of the second kind satisfies

```math
P_N(-v^2)=(-v)^NU_N(v/2).
```

Consequently, the roots of $P_N(u)/u^{\lceil N/2\rceil}$ are simple and are precisely

```math
r_k=-4\cos^2\!\left(\frac{k\pi}{N+1}\right),
\qquad 1\le k\le\lfloor N/2\rfloor.
```

They lie in $(-4,0)$. Differentiating the trigonometric expression for $U_N$ gives, at any such root $r$,

```math
P_N'(r)=\frac{N+1}{4+r}P_{N-1}(r),
\qquad
\frac{rP_{N-1}'(r)}{P_{N-1}(r)}
=\frac{2(N-1)-r}{4+r}.
```

Here $P_{N-1}(r)\ne0$. The rational identity

```math
\begin{aligned}
Q(z)={}&(uz-3)P(z)^2\\
&+\frac{2u+15-2uz}{2u+9}P(z)\\
&+\frac{4(2uz+u+3)}{2u+9}P(2z)
\end{aligned}
```

together with $P^2=P+u\partial_uP$ allows coefficient extraction at $P_N(r)=0$. Substituting the two derivative identities gives

```math
Q_N(r)=rP_{N-1}(r)
\left(\frac{2^{N+2}-2}{2r+9}-\frac{N+1}{4+r}\right).
```

**Proposition 1 (orientation).** For every $N\ge2$, the analytic root $u(x)$ of $h_{N-1}(x,u)$ with $u(0)=r_k$ satisfies

```math
u'(0)=-\frac{Q_N(r_k)}{P_N'(r_k)}
=-r_k\left(
\frac{(2^{N+2}-2)(4+r_k)}{(N+1)(2r_k+9)}-1
\right)>0.
```

To prove the strict inequality, write $r_k=-4\cos^2\theta$. The root range gives $\sin\theta\ge2/(N+1)$, so

```math
\frac{4+r_k}{2r_k+9}
=\frac{4\sin^2\theta}{1+8\sin^2\theta}
\ge\frac{16}{(N+1)^2+32}.
```

The remaining inequality is

```math
16(2^{N+2}-2)>(N+1)((N+1)^2+32),\qquad N\ge2.
```

It holds at $N=2$. The left side more than doubles at the next step, while the right side less than doubles: with $k=N+1\ge3$, the difference is

```math
2(k^3+32k)-((k+1)^3+32(k+1))
=k^2(k-3)+29k-33>0.
```

This proves the proposition in every degree.

## 4. From real fibers to stability

**Theorem B.** For every $d\ge0$, the following are equivalent:

1. $h_d(x,a)$ has only real zeros in $x$ for every real $a$.
2. $H_d(x,-u)$ is real stable.

All real fibers in statement 1 are nonzero. Indeed, $h_d(0,a)$ can vanish only at a nonzero simple root $r$ of $P_{d+1}$, and then $\partial_xh_d(0,r)=Q_{d+1}(r)/r^m\ne0$ by Proposition 1. At $a=0$, the constant term is positive.

For $d\ge1$, the leading coefficient of $h_d$ as a polynomial in $u$ is $A_{N,N}(x)$. Repeated insertion shows that all its zeros are negative. Hence its value is nonzero for every $x$ in the upper half-plane, and the degree in $u$ remains constant there.

Assume statement 1. At $x=\mathrm{i}\varepsilon$ with $\varepsilon>0$ sufficiently small, every $u$-root lies in the upper half-plane by Proposition 1. Follow $x$ along any continuous path in the upper half-plane. No $u$-root can cross the real axis, because a crossing at a real value $a$ would give a nonreal zero of the nonzero real fiber $h_d(x,a)$. Roots cannot escape to infinity along a compact path, because the leading coefficient in $u$ stays bounded away from zero. Thus every $u$-root remains in the upper half-plane. Replacing $u$ by $-u$ proves statement 2.

Conversely, specialize a real value of $u$ into the stable polynomial $h_d(x,-u)$. Real specialization preserves stability or gives the zero polynomial [3, Proposition 3.1]; the latter alternative has just been excluded. Real coefficients then give statement 1. The case $d=0$ is immediate.

**Proposition 2 (a discriminant certificate).** For $d\ge1$, define

```math
\Delta_d(u)=\mathrm{disc}_x h_d(x,u).
```

If $\Delta_d(a)>0$ for every real $a$, then $H_d(x,-u)$ is real stable.

To see this, regard $h_d$ as a binary form of degree $d$ by homogenizing in $x$. At $u=0$, its $d$ roots are simple, real, and negative. For odd $d$, this is the all-retained insertion word. For even $d\ge2$, it is the one-deletion sum, covered by [2, Corollary 2]. A nonzero discriminant of this degree $d$ binary form prevents collision of projective roots. As $u$ moves along the real line, a pair of nonreal conjugate roots can only arise through a collision, so all finite roots stay real. A drop of degree by one corresponds to a simple root at infinity and causes no problem; a drop by at least two would force the binary discriminant to vanish. For $d=1$, every nonzero fiber is already real-rooted. Theorem B applies.

Strict positivity is a sufficient condition; no necessity is asserted for this particular discriminant test.

## 5. Equivalent nonnegative and perspective forms

The following elementary consequence of [3, Theorem 4.5] justifies the change of variables. That theorem states that a polynomial with nonnegative coefficients is stable if and only if its total-degree homogenization is stable, equivalently if that homogenization is hyperbolic with respect to some nonnegative direction.

**Proposition 3.** Let $p(x,u)$ be a nonzero polynomial with nonnegative coefficients, and let the integer $q$ satisfy $q\ge\deg_u p$. Put

```math
R(x,v)=v^qp(x,1/v),
\qquad
M(x,w)=(1-x)^qp\!\left(x,\frac{w}{1-x}\right).
```

Then $p(x,-u)$, $R(x,v)$, and $M(x,-w)$ are stable simultaneously.

**Proof.** The map $v\mapsto-1/v$ preserves the upper half-plane, so the first two stability conditions are equivalent. Also

```math
S(x,v):=v^qM(x,1/v)=R(x,v(1-x)),
```

and the same reversal makes stability of $S$ equivalent to that of $M(x,-w)$. Let $D=\deg R$ be the total degree and let

```math
h(X,V,Z)=Z^DR(X/Z,V/Z)
```

be its homogenization. If $R$ is stable, then $h$ is stable by [3, Theorem 4.5]. The identity

```math
S(x,v)=(1-x)^D
h\!\left(\frac{x}{1-x},v,\frac1{1-x}\right)
```

proves stability of $S$, because both $x/(1-x)$ and $1/(1-x)$ have positive imaginary part when $x$ does.

For the converse, suppose $S$ is stable. Since $\deg_xS\le D$,

```math
Q(t,v)=(1+t)^DS\!\left(\frac{t}{1+t},v\right)
=h(t,v,1+t)
```

is a stable polynomial. It has nonnegative coefficients and total degree exactly $D$. Its homogenization

```math
Q^{\mathrm h}(t,v,z)=h(t,v,z+t)
```

is therefore stable. A homogeneous real stable polynomial is hyperbolic in every strictly positive direction: along a real line in such a direction, a nonreal zero would give a zero in an upper or lower half-plane, the latter also excluded by conjugation. Apply this to direction $(1,1,1)$ for $Q^{\mathrm h}$. The invertible linear substitution $(t,v,z)\mapsto(t,v,z+t)$ shows that $h$ is hyperbolic in direction $(1,1,2)$. Theorem 4.5 of [3], using the nonnegative coefficients of $R$, implies that $h$ and $R$ are stable. This proves the converse. $\square$

Applying the proposition to $p=H_d$, $q=d+1$ gives the three equivalent stability statements in Theorem A for every fixed $d$, including degrees where stability has not been established.

Define $M_d^F(x,w)=(1-x)^{d+1}F_d(x,w/(1-x))$, and define $M_d^G$ in the same way using $G_d$. The transformed two-state recurrence contains no $w$-derivatives:

```math
M_d^F=wD_{2d}M_{d-1},
\qquad M_d^G=(1-x)D_{2d-1}M_{d-1}^F.
```

Thus, for $d\ge2$,

```math
M_d=wD_{2d}M_{d-1}
+w(1-x)D_{2d-1}D_{2d-2}M_{d-2},
```

with $M_0=w$ and $M_1=w^2(1+2x)+w(1-x^2)$. For verification, the vector field $x(1-x)\partial_x+xu\partial_u$ annihilates $w=u(1-x)$; applying the product rule to $(1-x)^{-d}K(x,w)$ gives the displayed recurrence.

## 6. Exact certificates through degree fifteen

For each $1\le d\le15$, the supplied Python/SymPy program computes $\Delta_d$ in exact arithmetic and checks three conditions:

1. All monomial coefficients of $\Delta_d(u)$ are strictly positive. This covers $u\ge0$.
2. All monomial coefficients of $\Delta_d(-4-v)$ are strictly positive. This covers $u\le-4$.
3. Exact dyadic Bernstein subdivision certifies strict positivity on $[-4,0]$.

Here is why the third check is a proof on a whole interval. If $p(a+(b-a)t)=\sum_{j=0}^{D}c_jt^j$, write it in Bernstein form of degree $D$ as

```math
p(a+(b-a)t)=\sum_{i=0}^{D}
b_i\binom Di t^i(1-t)^{D-i},
\qquad
b_i=\sum_{j=0}^{i}c_j\frac{\binom ij}{\binom Dj}.
```

All basis functions are nonnegative on $[0,1]$ and sum to one. Thus $b_i>0$ for every $i$ certifies strict positivity throughout the interval. Multiplying by $D!$ makes the coefficients integral. At a dyadic subdivision, de Casteljau's averages can be replaced by integer sums and row-dependent powers of two, chosen so that each child coefficient list has one common positive scale. The recursive computation stops only after both children are certified. This uses no floating-point roots or approximate sign tests.

The complete successful run produced the following table. A leaf is a certified terminal interval of the subdivision of $[-4,0]$.

| $d$ | $\deg\Delta_d$ | Leaves | Maximum depth |
|---:|---:|---:|---:|
| 1 | 0 | 1 | 0 |
| 2 | 2 | 4 | 3 |
| 3 | 8 | 5 | 4 |
| 4 | 12 | 5 | 3 |
| 5 | 24 | 7 | 5 |
| 6 | 30 | 5 | 3 |
| 7 | 48 | 7 | 5 |
| 8 | 56 | 6 | 4 |
| 9 | 80 | 9 | 6 |
| 10 | 90 | 7 | 4 |
| 11 | 120 | 10 | 7 |
| 12 | 132 | 12 | 6 |
| 13 | 168 | 15 | 8 |
| 14 | 182 | 12 | 6 |
| 15 | 224 | 15 | 7 |

This certifies $\Delta_d(u)>0$ on the whole real line. Proposition 2 proves the first assertion of Theorem A, and Proposition 3 gives the other two. The case $d=0$ is immediate. The verification is a computer-assisted exact calculation, not a proof checked by a formal proof assistant.

**Reproduction.** Download [jacobi_stirling_degree_diagonal.py](https://requirebuzz.github.io/jacobi_stirling_degree_diagonal.py), which is also included alongside this manuscript in the Gist. With Python 3 and SymPy installed, run:

```bash
python3 jacobi_stirling_degree_diagonal.py 15
```

Run normal Python, without the optimization flag `-O`, because the verifier uses assertions for its exact checks. It needs no external data. Its output must match the table and report the degree-eleven counterexample below. The script also verifies the constant-term recurrence and, after clearing denominators, the root-velocity numerator identity modulo $P_N(u)/u^m$ in each computed degree. The symbolic derivation of Section 3 establishes that identity without a degree bound.

## 7. Two limits of stronger approaches

### Arbitrary mixtures along a diagonal

Real stability does not permit arbitrary nonnegative reweighting of its coefficients. In the present family this distinction is explicit. The polynomial

```math
p(x)=350A_{6,0}(x)+A_{12,12}(x)
```

has degree 11, but exact integer arithmetic gives

```math
p'(-10)^2-p(-10)p''(-10)
=-119559485505979743930081710710089956<0.
```

Every real-rooted real polynomial satisfies the opposite weak inequality at each real point. Away from its roots this follows from

```math
\frac{p'(x)^2-p(x)p''(x)}{p(x)^2}
=\sum_j\frac1{(x-r_j)^2}\ge0,
```

and continuity covers the roots. Thus $p$ is not real-rooted. The supplied verifier reconstructs both summands and checks the displayed integer. This is not a counterexample to Conjecture 15, and it does not contradict Theorem A.

### A natural auxiliary state is not stable

Let $R_d^F=v^{d+1}F_d(x,1/v)$, and define $R_d^G$ similarly. Setting

```math
E_L=(1+Lx)+x(1-x)\partial_x-xv\partial_v
```

gives

```math
R_d^F=E_{2d}R_{d-1},
\qquad R_d^G=vE_{2d-1}R_{d-1}^F.
```

One might try to prove stability of $R_d$ by proving stability of the extra-state polynomial $R_d^F+yR_d^G/v$. This invariant already fails at $d=2$, where it equals

```math
1+8x+6x^2
+v(1+5x+2x^2)
+y(1+7x+4x^2).
```

At $x=-2$ this becomes $9-v+3y$, which vanishes at $v=9+3\mathrm i$, $y=\mathrm i$. It is a nonzero real specialization, so it could not arise from a stable polynomial. This rules out this particular state invariant, without refuting stability of $R_d$.

The remaining all-degree problem is precise: prove stability of $R_d(x,v)$, or equivalently of either signed form in Theorem A, for arbitrary $d$. The initial specialization

```math
R_d(0,v)=\sum_{r=0}^{\lfloor(d+1)/2\rfloor}
\binom{d+1-r}{r}v^r
```

is the matching generating polynomial of a path with $d+1$ vertices. The two-state recurrence deforms that familiar real-rooted polynomial in a way whose general stability remains unproved here.

## References

1. I. M. Gessel, Z. Lin and J. Zeng, *Jacobi-Stirling polynomials and P-partitions*, European Journal of Combinatorics 33 (2012), 1987-2000. [arXiv:1201.0622](https://arxiv.org/abs/1201.0622), especially Theorem 2 and Conjecture 15 in the author version.
2. S.-M. Ma and M.-X. Wang, *Binomial expansions of Jacobi-Stirling numbers and real-rootedness of Jacobi-Stirling descent polynomials*, preprint, 2026. [arXiv:2610.03111v1](https://arxiv.org/html/2610.03111v1), Theorem 2, Section 4, Corollary 2 and Remark 1.
3. J. Borcea, P. Brändén and T. M. Liggett, *Negative dependence and the geometry of polynomials*, Journal of the American Mathematical Society 22 (2009), 521-567. [arXiv:0707.2340v2](https://arxiv.org/html/0707.2340v2), Proposition 3.1 and Theorem 4.5.
4. Z. Lin, J. Ma and P. B. Zhang, *Statistics on multipermutations and partial gamma-positivity*, Journal of Combinatorial Theory, Series A 183 (2021), 105488. [Author version](https://zhangbiaomath.github.io/papers/2021-jcta-Stirling.pdf), Sections 2 and 4.
5. Z. Huan, L. L. Liu and X. Yan, *A unified approach to multivariate polynomial sequences with real stability*, Advances in Applied Mathematics 148 (2023), 102534. [DOI:10.1016/j.aam.2023.102534](https://doi.org/10.1016/j.aam.2023.102534). Bibliographic and abstract-level comparison only.

**Provenance.** ChatGPT generated the proof and prepared this exposition at the request of the person sharing it.
