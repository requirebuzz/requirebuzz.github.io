# Fixed-Degree Stability Certificates for Jacobi-Stirling Descent Polynomials

30 November 2026 · Version 3 · Research note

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

**Additions in Version 2.** Sections 8-11 prove an all-parameter stability-preserving operator theorem, give an exact obstruction to a proposed two-state induction, derive a product generating function for every degree, and prove that $R_d(1,v)$ has only simple negative zeros for every $d\ge1$ (with $R_0=1$). Section 12 explains two precise limitations of the product approach. These additions do not extend the two-variable degree bound in Theorem A or settle Conjecture 15. The univariate variable in the new $x=1$ result is $v$, whereas the original conjecture concerns the descent variable $x$.

**Additions in Version 3.** Sections 13-14 prove an optimal translation theorem and local two-variable nonvanishing in every degree. The polynomial $2^{d+1}R_d(x,(z-1)/4)$ has nonnegative integer coefficients, and $1/4$ is the largest uniform translation preserving coefficientwise nonnegativity. Consequently all zeros of $R_d(1,v)$ lie strictly below $-1/4$. Their transverse velocity at $x=1$ is exactly $(1+4v)/20<0$, giving nonvanishing whenever $x$ is in a sufficiently small upper half-disk about 1 and $v$ is anywhere in the upper half-plane. The size of the disk may depend on the degree. Global two-variable stability remains certified only for $0\le d\le15$.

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

## 8. An operator preserving stability for every real parameter

**Theorem C.** Suppose that $f(x,v)$ is a nonzero real stable polynomial with nonnegative coefficients, and write $D=\deg f$ for its total degree. For every real number $L$, the polynomial

```math
E_Lf=(1+Lx)f+x(1-x)\partial_xf-xv\partial_vf
```

is real stable. More strongly, $E_Lf-yxf$ is real stable jointly in $(x,v,y)$. The coefficients of $E_Lf$ are nonnegative if and only if $L\ge D$.

**Proof.** By [3, Theorem 4.5], the homogenization

```math
\Phi(X,V,Z)=Z^Df(X/Z,V/Z)
```

is real stable. Fix $x,v$ in the upper half-plane. Then $\Phi(x,v,1)=f(x,v)\ne0$. Every zero $\rho$ of the nonzero polynomial $Z\mapsto\Phi(x,v,Z)$ lies in the closed lower half-plane. Consequently

```math
\frac{\Phi_Z}{\Phi}(x,v,1)=\sum_\rho\frac1{1-\rho}
```

has nonpositive imaginary part. A constant polynomial contributes zero. Likewise, the zeros of $X\mapsto f(X,v)$ lie in the closed lower half-plane, so $\Phi_X/\Phi$ at $(x,v,1)$ also has nonpositive imaginary part. Euler's identity for the homogeneous polynomial gives

```math
\frac{E_Lf}{xf}
=\frac1x+(L-D)
+\frac{\Phi_X}{\Phi}(x,v,1)
+\frac{\Phi_Z}{\Phi}(x,v,1).
```

Since $L-D$ is real and $\Im(1/x)<0$, this quotient has strictly negative imaginary part. It cannot be zero, or equal to a number $y$ in the upper half-plane. This proves both stability assertions, including nonvanishing of the output polynomial.

Finally,

```math
E_L(x^av^b)
=(a+1)x^av^b+(L-a-b)x^{a+1}v^b.
```

All coefficients are nonnegative when $L\ge D$. If $L<D$, any present monomial of degree $D$ gives a negative coefficient of degree $D+1$, with no contribution of the first term at that degree and no collision with the shifted image of another monomial. This proves the converse. $\square$

To apply the theorem, put $\widehat F_d=R_d^F$ in the notation of Section 7. The identity $E_L(vf)=vE_{L-1}f$ gives the exact recurrence

```math
\begin{aligned}
R_0&=\widehat F_0=1,\\
R_d&=E_{2d}(R_{d-1}+v\widehat F_{d-1}),\\
\widehat F_d&=E_{2d}R_{d-1}.
\end{aligned}
```

Thus the operator itself is not an additional obstruction once the input sum is known to be stable. Establishing stability of that sum at successive steps requires more information.

## 9. A positive compatible cone does not close the induction

Here a pair $(R,F)$ is called positively compatible in the required sense if $R+\lambda vF$ is stable for every real $\lambda\ge0$. Even this whole family, together with several natural extra conditions, need not survive the state recurrence.

Set

```math
\begin{aligned}
h(x)&=(1+x)(1+2x)(1+3x),\\
R(x,v)&=h(x)(4+9v+4v^2),\\
F(x,v)&=h(x)(4+2v).
\end{aligned}
```

Both polynomials have nonnegative coefficients, $x$-degree 3, and respective $v$-degrees 2 and 1 and total degrees 5 and 4. They satisfy $0\le F\le R$ coefficientwise, $F(x,0)=R(x,0)=4h(x)$, and $R-F=h(x)v(7+4v)$ is stable. For every $\lambda\ge0$,

```math
R+\lambda vF
=h(x)\bigl(4+(9+4\lambda)v+(4+2\lambda)v^2\bigr).
```

The quadratic discriminant is $17+40\lambda+16\lambda^2>0$, and all three coefficients are positive. Hence this entire input cone is stable, with simple negative zeros in each of its separated factors.

Apply the next state map at the natural index $L=8$:

```math
R'=E_8(R+vF),\qquad F'=E_8R.
```

Theorem C proves that $R'$ and $F'$ separately are stable and have nonnegative coefficients. But

```math
R'(0,v)+vF'(0,v)=4+17v+15v^2+4v^3,
```

whose discriminant is $-1055$. This cubic has a nonreal conjugate pair. Real specialization of a stable polynomial is stable or zero, so $R'+vF'$ is not stable. The output cone fails already at $\lambda=1$.

This disproves a generic induction based only on the conditions just listed. The constructed pair is not the actual Jacobi-Stirling pair: in particular, it does not have its prescribed path-matching specialization at $x=0$. This is an obstruction to a proof mechanism, not a counterexample to the conjecture.

## 10. A product generating function in every degree

For integers $m,N\ge0$, define

```math
q_N(m;v)=[t^N]\prod_{j=1}^m(1-jt-j^2vt^2)^{-1}.
```

**Theorem D.** For every integer $N\ge1$, the following is an identity of formal power series in $x$ with polynomial coefficients in $v$:

```math
\sum_{m\ge0}q_N(m;v)x^m
=\frac{x}{(1-x)^{2N+1}}
R_{N-1}\bigl(x,v(1-x)\bigr).
```

**Proof.** Write

```math
\mathrm{JS}(m+k,m;z)
=\sum_{i=0}^k p_{k,i}(m)z^i.
```

The defining Jacobi-Stirling recurrence gives

```math
\sum_{k\ge0}\mathrm{JS}(m+k,m;z)s^k
=\prod_{j=1}^m(1-j(j+z)s)^{-1}.
```

Substitute $s=vt^2$ and $z=1/(vt)$. An individual term becomes $p_{k,i}(m)v^{k-i}t^{2k-i}$. Since $0\le i\le k$, all exponents are nonnegative, and a fixed $t$-coefficient receives only finitely many terms. Thus this substitution is legitimate as a formal identity even at $v=0$ after cancellation. Extracting $t^N$ yields

```math
q_N(m;v)=\sum_{r=0}^{\lfloor N/2\rfloor}
p_{N-r,N-2r}(m)v^r.
```

The descent enumerator identity of [1], with its common terminal factor $x$ removed as in Section 1, is

```math
\sum_{m\ge0}p_{k,i}(m)x^m
=\frac{xA_{k,i}(x)}{(1-x)^{3k-i+1}}.
```

Here $k=N-r\ge1$ and $3k-i+1=2N-r+1$. Summing these identities proves the formula. $\square$

The boundary $m=0$ is the empty product, so $q_N(0;v)=0$ for $N\ge1$. The case $N=0$ is separate: $q_0(m;v)=1$ and its $x$-series is $(1-x)^{-1}$.

For $m\ge1$ and $N\ge0$, the product also gives a useful exact difference recurrence:

```math
q_N(m;v)-q_N(m-1;v)
=m q_{N-1}(m;v)+m^2v q_{N-2}(m;v),
```

with negative subscripts zero. It retains information not implied by separate real-rootedness of the polynomials in $v$.

## 11. Simple negative zeros of the $x=1$ fiber in every degree

**Theorem E.** For every integer $N\ge1$,

```math
R_{N-1}(1,v)
=\sum_{r=0}^{\lfloor N/2\rfloor}
\frac{(2N-r)!}
{2^{N-2r}3^r(N-2r)!r!}\,v^r.
```

For $N\ge2$ this polynomial has exactly $\lfloor N/2\rfloor$ distinct zeros, all in $(-\infty,-3/16)$. For $N=1$ it is the constant 1.

The coefficient formula is an immediate specialization of the known identity [1, Proposition 12]

```math
A_{k,i}(1)=\frac{(3k-i)!}{3^{k-i}2^i i!(k-i)!}.
```

We give a product-based derivation to explain its relation to Theorem D. The subsequent zero statement also admits a direct interpretation through classical Jacobi polynomials, given below; no novelty claim is made for the counting formula or the underlying zero-preserving facts.

**Proof of the coefficient formula.** Take the formal logarithm of the product in Section 10:

```math
\log\prod_{j=1}^m(1-jt-j^2vt^2)^{-1}
=\sum_{j=1}^m\sum_{\ell\ge1}
\frac{(jt+j^2vt^2)^\ell}{\ell}.
```

A term with $b$ quadratic factors in the inner power has $t$-degree $\ell+b$, $v$-degree $b$, and a coefficient in $m$ of degree $\ell+b+1$. In an exponential product contributing $t^Nv^r$, the sum of the inner indices $\ell$ is $N-r$. Hence its $m$-degree is at most $2N-r$, with equality only when every inner index is 1. The leading part is therefore obtained from

```math
\exp\left(\frac{m^2}2t+\frac{m^3}3vt^2\right).
```

It follows that the coefficient of $v^r$ in $q_N(m;v)$ has degree $2N-r$ in $m$ and leading coefficient

```math
\frac1{2^{N-2r}3^r(N-2r)!r!}.
```

For a polynomial $p(m)$ of degree $k$ with leading coefficient $c$, the numerator of $\sum_{m\ge0}p(m)x^m$ over $(1-x)^{k+1}$ takes the value $k!c$ at $x=1$. This follows by writing $p$ in the basis $\binom{m}{j}$ and using $\sum_{m\ge0}\binom{m}{j}x^m=x^j/(1-x)^{j+1}$. Apply this fact to each $v$-coefficient in Theorem D to obtain the asserted factorial formula.

**Proof of the zero statement.** Introduce the path-matching polynomial

```math
\Pi_N(v)=\sum_{r=0}^{\lfloor N/2\rfloor}
\binom{N-r}{r}v^r.
```

Its zeros are

```math
-\frac1{4\cos^2(k\pi/(N+1))},
\qquad 1\le k\le\lfloor N/2\rfloor,
```

as follows from the Chebyshev identity in Section 3 by reversal. They are simple and negative. With $\vartheta=v\partial_v$, coefficient comparison gives

```math
R_{N-1}(1,v)
=2^{-N}\prod_{k=1}^N(N+k-\vartheta)
\Pi_N(4v/3).
```

Indeed, on $v^r$ the product acts by $(2N-r)!/(N-r)!$, giving precisely the preceding coefficients.

If $f$ has degree $s$, positive leading coefficient, and simple roots $\rho_1<\cdots<\rho_s<0$, then for any real $c>s$ the polynomial $g=(c-v\partial_v)f$ has positive leading coefficient and satisfies $g(\rho_i)=-\rho_i f'(\rho_i)$. These alternating signs, together with the sign at negative infinity, give one root in each of

```math
(-\infty,\rho_1),\quad
(\rho_1,\rho_2),\quad\ldots,\quad
(\rho_{s-1},\rho_s).
```

There are $s$ such disjoint intervals and $\deg g=s$, so these are all its zeros, each simple and negative. Constants remain nonzero constants. Every factor above has $c=N+k>\lfloor N/2\rfloor$, so successive application proves simplicity and negativity. The initial zeros of $\Pi_N(4v/3)$ are $-3/(16\cos^2(k\pi/(N+1)))<-3/16$, and every resulting zero is to the left of the correspondingly ordered input zero. This also proves the stated interval. $\square$

**Classical identification.** Let $s=\lfloor N/2\rfloor$, $\varepsilon=N-2s\in\{0,1\}$, and

```math
c_{N,s}=\frac{(2N-s)!}{2^\varepsilon3^s\varepsilon!s!}.
```

With $(a)_s=a(a+1)\cdots(a+s-1)$ and $(a)_0=1$, coefficient reversal and the standard Jacobi representation [6, equation 18.5.7] give

```math
\begin{aligned}
R_{N-1}(1,v)
&=c_{N,s}v^s\,{}_2F_1\!\left(
-s,2N-s+1;\varepsilon+\tfrac12;-\frac3{16v}\right)\\
&=\frac{c_{N,s}s!}{(\varepsilon+\tfrac12)_s}\,
v^s P_s^{(\varepsilon-1/2,N+1/2)}
\!\left(1+\frac3{8v}\right).
\end{aligned}
```

These are polynomial identities after cancellation of the displayed inverse powers of $v$. For verification, the reversed coefficient ratio is

```math
\frac{[v^{s-j}]R_{N-1}(1,v)}{c_{N,s}}
=\frac{(-s)_j(2N-s+1)_j}{(\varepsilon+1/2)_j j!}
\left(-\frac3{16}\right)^j.
```

Both Jacobi parameters exceed $-1$. Their simple zeros in $(-1,1)$ [6, Section 18.16(ii)] therefore give another proof: the substitution $y=1+3/(8v)$ sends each such zero to $v=3/(8(y-1))<-3/16$.

For example, $R_1(1,v)=3+2v$ and $R_2(1,v)=15+20v$. This theorem concerns the deletion-weight variable $v$ at one descent specialization. It supplies an all-degree fiber result, not joint stability in $(x,v)$.

## 12. Why termwise zero information is not enough

Two exact tests delimit possible uses of the product representation.

First, polynomial continuation in the integer variable $m$ does not produce a stable bivariate polynomial. At $N=6$ and $v=0$,

```math
\begin{aligned}
q_6(m;0)&=\frac{m(m+1)\cdots(m+6)}{2903040}\,W(m),\\
W(m)&=63m^5+315m^4+315m^3-91m^2-42m+16.
\end{aligned}
```

The discriminant of $W$ is $-671668614380510208$, so it has nonreal zeros. The displayed formula can be verified identically from the difference recurrence and the value at $m=0$; it is not a numerical interpolation. Thus $q_6(m;v)$ is not jointly stable in $(m,v)$.

Second, even very strong individual zero information does not in general pass through the Eulerian numerator transform. Define

```math
T(x,v)=(1+x)^2+v(2+4x+x^2)
```

and define $a_m,b_m$ by

```math
\sum_{m\ge0}(a_m+vb_m)x^m
=\frac{x}{(1-x)^7}T(x,v(1-x)).
```

Direct coefficient extraction gives

```math
\begin{aligned}
a_m&=\frac{m(m+1)(m+2)(m+3)(2m^2+6m+7)}{360},\\
b_m&=\frac{m(m+1)(m+2)(7m^2+19m+14)}{120}.
\end{aligned}
```

For every integer $m\ge1$ both are positive, and the single zero $-a_m/b_m$ is at most $-1/2$ and moves strictly left with $m$. In fact $a_1/b_1=1/2$ and

```math
\frac{a_{m+1}}{b_{m+1}}-\frac{a_m}{b_m}
=\frac{m(14m^3+104m^2+265m+217)}
{3(7m^2+19m+14)(7m^2+33m+40)}>0.
```

The circular transform

```math
(1+t)^3\left(a_m-\frac{b_mt}{(1+t)^2}\right)
=(1+t)\bigl(a_mt^2+(2a_m-b_m)t+a_m\bigr)
```

has all its zeros on the unit circle, because $0<b_m\le2a_m$. Nevertheless

```math
T(x,-1/10)=\frac{8+16x+9x^2}{10}
```

has negative discriminant $-32/100$. Hence $T$ is not stable. Its degrees in $m$ are the same 6 and 5 as in the $N=3$ product family, and $a_1+vb_1=1+2v$, but it does not satisfy the actual product recurrence. These examples rule out the stated general implications without refuting stability of any actual $R_d$.

**Structural verification.** The supplementary script [jacobi_stirling_sum_obstruction.py](https://requirebuzz.github.io/jacobi_stirling_sum_obstruction.py), also included in the Gist, verifies the exact cone discriminants, the product identity in small degrees by an independent recurrence, the factorial and operator formulas for the $x=1$ fiber, and the two obstructions in this section. Run:

```bash
python3 jacobi_stirling_sum_obstruction.py
```

It uses exact rational and integer arithmetic and explicit exception checks that remain active under `-O`. These checks support reproducibility; the unrestricted-degree results in Sections 8, 10 and 11 are established by their analytic and algebraic proofs, not by extrapolating finite computations. General stability of $R_d(x,v)$ remains open in this note. Any further proof through the product formula must use structure beyond the individual roots of its $m$-indexed coefficients.

## 13. Optimal translation with nonnegative coefficients

The actual two-state recurrence has a useful property that holds in every degree. Here $F_d$ denotes the transformed first state $R_d^F$ of Section 8, so that

```math
R_0=F_0=1,\qquad
R_d=E_{2d}(R_{d-1}+vF_{d-1}),\qquad
F_d=E_{2d}R_{d-1}.
```

**Theorem F.** For every integer $d\ge0$, the polynomial

```math
2^{d+1}R_d\!\left(x,\frac{z-1}{4}\right)
```

has nonnegative integer coefficients. Its constant coefficient is $d+2$. Consequently

```math
R_d(x,v)>0\qquad
\text{for real }x\ge0,\ v\ge-\frac14.
```

More generally, for a real number $c$, every polynomial $R_d(x,w-c)$, $d\ge0$, has nonnegative coefficients if and only if $c\le1/4$. Thus $1/4$ is the largest translation that works uniformly over the whole sequence.

*Proof.* Define the two integer-normalized states

```math
\begin{aligned}
U_d(x,z)&=2^d(2R_d-F_d)\!\left(x,\frac{z-1}{4}\right),\\
V_d(x,z)&=2^dF_d\!\left(x,\frac{z-1}{4}\right)
\end{aligned}
```

and the operator

```math
K_L=(1+Lx)+x(1-x)\partial_x+x(1-z)\partial_z.
```

Substitution in the actual recurrence gives

```math
\begin{aligned}
U_0&=V_0=1,\\
U_d&=K_{2d}(U_{d-1}+zV_{d-1}),\\
V_d&=K_{2d}(U_{d-1}+V_{d-1}).
\end{aligned}
```

For a monomial,

```math
K_L(x^az^b)
=(a+1)x^az^b+(L-a-b)x^{a+1}z^b
+b x^{a+1}z^{b-1},
```

where the last term is absent when $b=0$. If $L$ is a nonnegative integer and the input has nonnegative integer coefficients and total degree at most $L$, the output also has nonnegative integer coefficients. Inductively $U_d,V_d$ have total degree at most $2d$: the two inputs at stage $d$ have degree at most $2d-1$ and $2d-2$, respectively. This proves their coefficientwise nonnegativity and integrality, and

```math
U_d+V_d
=2^{d+1}R_d\!\left(x,\frac{z-1}{4}\right).
```

At $x=z=0$, $K_L$ preserves the constant coefficient. Hence $U_d(0,0)=1$ and $V_d(0,0)=d+1$. The claimed strict positivity follows on putting $z=4v+1\ge0$.

If $c\le1/4$, substitute $z=4w+1-4c$ in the nonnegative polynomial above. Both the scale and the translation are nonnegative, so $R_d(x,w-c)$ has nonnegative coefficients.

For optimality, setting $x=0$ gives the path polynomial

```math
R_{N-1}(0,v)=\Pi_N(v)
=\sum_{r=0}^{\lfloor N/2\rfloor}\binom{N-r}{r}v^r.
```

Its largest zero is

```math
-\frac1{4\cos^2(\pi/(N+1))}
\longrightarrow-\frac14
\qquad(N\longrightarrow\infty).
```

For any $c>1/4$, a sufficiently large $N$ therefore makes $\Pi_N(w-c)$ have a strictly positive zero. A nonzero polynomial with nonnegative coefficients cannot have a strictly positive zero. This rules out every larger uniform translation. $\square$

**Corollary.** Every zero of $\rho_N(v):=R_{N-1}(1,v)$ is strictly less than $-1/4$ for $N\ge2$. Indeed, Theorem E already proves that all these zeros are simple and real, while Theorem F excludes the entire real interval $[-1/4,\infty)$. This strengthens the interval $(-\infty,-3/16)$ obtained in Section 11.

The positive real region in Theorem F does not itself imply real stability. The balanced recurrence still requires controlling the sums $U+zV$ and $U+V$ on complex upper half-planes.

For comparison with the operator theorem, $K_L$ does preserve stability on nonzero nonnegative stable input for every real $L$. In the notation of Section 8, its homogenized logarithmic quotient has one extra term:

```math
\frac{K_Lf}{xf}
=\frac1x+(L-D)
+\frac{\Phi_X}{\Phi}
+\frac{\Phi_Z}{\Phi}
+\frac{\Phi_W}{\Phi}.
```

Here $\Phi(X,W,Z)=Z^D f(X/Z,W/Z)$, evaluated at $(x,z,1)$; $Z$ is the homogenizing variable and $W$ the second polynomial variable. Every logarithmic-derivative term has nonpositive imaginary part, and $1/x$ has strictly negative imaginary part. This establishes preservation exactly as before, but it does not prove that either input sum in the balanced recurrence is stable.

## 14. Exact transverse motion and local stability in every degree

The translation theorem determines the sign of an exact root-velocity formula at the real specialization $x=1$.

**Theorem G.** For every integer $N\ge1$, with $\rho_N(v)=R_{N-1}(1,v)$,

```math
\partial_xR_{N-1}(1,v)
=\frac{7(N-1)}{10}\rho_N(v)
-\frac{1+4v}{20}\rho_N'(v).
```

If $N\ge2$ and $r$ is any zero of $\rho_N$, its analytic continuation as a $v$-root has velocity

```math
\left.\frac{dv}{dx}\right|_{x=1,v=r}
=\frac{1+4r}{20}<0.
```

For every $N\ge1$ there is $\varepsilon_N>0$ such that

```math
R_{N-1}(x,v)\ne0
\quad\text{whenever}\quad
|x-1|<\varepsilon_N,\quad
\Im x>0,\quad
\Im v>0.
```

The radius may depend on $N$. This is an all-degree local nonvanishing statement; it makes no assertion about the entire upper half-plane in $x$.

*Proof of the derivative identity.* We first compute the mean internal descent number. Put

```math
C_{n,i}=A_{n,i}(1)
=\frac{(3n-i)!}{2^i3^{n-i}i!(n-i)!},
\qquad
\mu_{n,i}=\frac{A_{n,i}'(1)}{C_{n,i}}.
```

The count is [1, Proposition 12], in the normalization of this note. The insertion recurrence gives, for $n\ge1$ and $0\le i\le n$,

```math
\mu_{n,i}
=\frac{12n-5i-7}{10}
-\frac{i(i-1)}{15(3n-i)}.
```

Here is an algebraic induction verifying this formula. For any $f$,

```math
D_Lf(1)=(L+1)f(1),
\qquad
(D_Lf)'(1)=L(f(1)+f'(1)).
```

For a transition from row $n$ to row $n+1$, let $a=3n-i+1$. Then

```math
\begin{aligned}
A_{n+1,i}'(1)
=a\bigl(& (2a-1)C_{n,i}
+(a-1)C_{n,i}\mu_{n,i}\\
&+C_{n,i-1}(1+\mu_{n,i-1})\bigr).
\end{aligned}
```

The exact count ratios are

```math
\frac{C_{n,i}}{C_{n+1,i}}
=\frac{3(n+1-i)}{a(a+1)(a+2)},
\qquad
\frac{C_{n,i-1}}{C_{n+1,i}}
=\frac{2i}{(a+1)(a+2)}.
```

Substitution of the proposed rational expression for $\mu$ makes this recurrence an identity. The initial values are $\mu_{1,0}=1/2$ and $\mu_{1,1}=0$. At $i=0$ or $i=n+1$, the unavailable summand is omitted; its displayed count ratio is zero. Thus the induction includes both boundary families.

Now write $c_r=[v^r]\rho_N$. The factorial formula in Section 11 gives

```math
\frac{(r+1)c_{r+1}}{c_r}
=\frac{4(N-2r)(N-2r-1)}{3(2N-r)}.
```

At the upper endpoint take $c_{r+1}=0$, consistent with the zero numerator. Substituting $n=N-r$ and $i=N-2r$ into the mean formula yields

```math
\mu_{N-r,N-2r}
=\frac{7(N-1)}{10}
-\frac r5-\frac{(r+1)c_{r+1}}{20c_r}.
```

Comparing the coefficient of $v^r$ proves the asserted polynomial identity.

*Proof of root motion and local nonvanishing.* Theorem E gives simplicity, so the implicit function theorem applies to every root $r$. Differentiating $R_{N-1}(x,v(x))=0$ at $x=1$ gives the displayed velocity. Theorem F gives $r<-1/4$, making that velocity strictly negative.

Choose a disk about 1 in which the leading coefficient in $v$ is nonzero and the distinct root branches $v_j(x)$ are analytic. These branches contain all the $v$-roots. Shrink the disk so that $\Re v_j'(x)<0$ for every branch throughout it. Their values on the real diameter are real, by uniqueness and conjugation. If $x=b+it$ lies in the upper half of this disk, its vertical segment from $b$ remains in the disk and

```math
\Im v_j(b+it)
=\int_0^t\Re v_j'(b+is)\,ds<0.
```

Thus no root lies in the upper half-plane in $v$. The case $N=1$ is the constant polynomial 1. $\square$

For example, $\rho_2=3+2v$ has root $-3/2$ and velocity $-1/4$, while $\rho_3=15+20v$ has root $-3/4$ and velocity $-1/10$.

**Verification and scope of Version 3.** The supplementary [jacobi_stirling_shift_tangent.py](https://requirebuzz.github.io/jacobi_stirling_shift_tangent.py) checks the balanced recurrence against the original two-state recurrence, the nonnegative integer coefficients and constant terms, the mean-descent identity, and the first-derivative identity by exact arithmetic. It also verifies the rational induction identity symbolically. Run:

```bash
python3 jacobi_stirling_shift_tangent.py
```

The finite checks are independent consistency checks of the unrestricted proofs above. The local result does not enlarge the globally certified two-variable range $0\le d\le15$. It does not prove Gessel-Lin-Zeng Conjecture 15. The remaining question is whether the actual two-state sums stay stable far enough from $x=1$ to cover the entire upper half-plane; coefficientwise positivity alone cannot establish this.


## References

1. I. M. Gessel, Z. Lin and J. Zeng, *Jacobi-Stirling polynomials and P-partitions*, European Journal of Combinatorics 33 (2012), 1987-2000. [arXiv:1201.0622](https://arxiv.org/abs/1201.0622), especially Theorem 2 and Conjecture 15 in the author version.
2. S.-M. Ma and M.-X. Wang, *Binomial expansions of Jacobi-Stirling numbers and real-rootedness of Jacobi-Stirling descent polynomials*, preprint, 2026. [arXiv:2610.03111v1](https://arxiv.org/html/2610.03111v1), Theorem 2, Section 4, Corollary 2 and Remark 1.
3. J. Borcea, P. Brändén and T. M. Liggett, *Negative dependence and the geometry of polynomials*, Journal of the American Mathematical Society 22 (2009), 521-567. [arXiv:0707.2340v2](https://arxiv.org/html/0707.2340v2), Proposition 3.1 and Theorem 4.5.
4. Z. Lin, J. Ma and P. B. Zhang, *Statistics on multipermutations and partial gamma-positivity*, Journal of Combinatorial Theory, Series A 183 (2021), 105488. [Author version](https://zhangbiaomath.github.io/papers/2021-jcta-Stirling.pdf), Sections 2 and 4.
5. Z. Huan, L. L. Liu and X. Yan, *A unified approach to multivariate polynomial sequences with real stability*, Advances in Applied Mathematics 148 (2023), 102534. [DOI:10.1016/j.aam.2023.102534](https://doi.org/10.1016/j.aam.2023.102534). Bibliographic and abstract-level comparison only.
6. NIST Digital Library of Mathematical Functions, [equation 18.5.7](https://dlmf.nist.gov/18.5#E7) and [Section 18.16(ii)](https://dlmf.nist.gov/18.16#ii), classical Jacobi polynomial representation and zeros.

**Provenance.** ChatGPT generated the proof and prepared this exposition at the request of the person sharing it.
