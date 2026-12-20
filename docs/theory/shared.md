# When individual selection sustains too much reliance on a public record

A deliberately minimal model of **ecological inheritance**. A trace could be an altered material substrate. It need not be a symbol, a lesson, an individual mind or a social institution. The model does assume separable carriers, replacements, a common resource, encoded responses and one reading mechanism. The result is conditional on the specific inheritance and update rules. It is related to work on social learning and the value of information. This derivation makes no claim to historical priority.

## One recurrent context, two compatible responses

Consider non-overlapping cohorts. A binary environmental orientation switches with probability q between visits. A matching response yields H>0 expected copies, a mismatch yields \(0<L<H\). An independent, private cue is right with probability \(u\in(1/2,1)\). Each carrier has a heritable probability \(x\in[0,1]\) of using the same **public** mark. Otherwise it follows its independent cue. No costs, finite-size noise, mutations or disasters in this limit. A common multiplier for density regulation cancels in relative growth rates. Absolute growth below means the unconstrained, low-density limit with a macroscopic number of carriers.

Each cohort leaves **one** sign, sampled in proportion to the realized output of the two actions before regulation. Transmission flips that sign independently with probability e. Only this latest sign is read. The combined probability of sign reversal is \(a=q+e-2qe\). Assume \(0<a<1/2\). Fix a monomorphic resident x.

Write G and B for a public sign matching or opposing the current environment. Put \(D=H-L\) and \(\mu=L+Du\). In the infinite-cohort limit with a single common sign, individual randomization averages out *conditional on this sign*. Thus

\[
p_G=u+(1-u)x,\qquad p_B=u(1-x),\qquad y_j=L+Dp_j.
\]

The probability that the next sign will be right is \(w_j=a+(1-2a)Hp_j/y_j\). The mark is still random at infinite population size. It is a two-state chain with unique stationary accuracy

\[
v(x)=\frac{w_B}{1-w_G+w_B}.
\]

The resident long-run log growth is
\[G(x)=v(x)\log y_G(x)+(1-v(x))\log y_B(x).\]

*Why distinguish mean and log?* Under an exogenous public signal with accuracy v, exclusive use gives mean output \(L+Dv\), but long-run growth \(v\log H+(1-v)\log L\). When
\[
u<v<\frac{\log\mu-\log L}{\log H-\log L}
\]
the public signal is more accurate than the private one yet has lower log growth. Strict concavity makes this interval nonempty. This calculation assumes independent private noise and common public errors. It need not hold for independently sampled archives.

## Proposition · a gap between invasion resistance and population growth

A negligible mutant using z has log growth, before the common density correction,

\[
F(z;x)=v(x)\log y_G(z)+(1-v(x))\log y_B(z).
\]

This holds in the usual deterministic frequency limit in which mutant abundance is itself macroscopic but its frequency tends to zero. It does **not** state the establishment probability of a single mutant. The mutant cannot appreciably change how the record is made. Because F is strictly concave in z, a best response at the resident value excludes any other pure z by lower relative log growth. The directional derivative there is

\[
S(x)=D\left(\frac{v(x)(1-u)}{y_G(x)}-\frac{(1-v(x))u}{y_B(x)}\right).
\]

Multiply by the positive factor \((1-w_G+w_B)y_Gy_B/D\). Substituting w yields

\[
(1-u)w_B y_B -u(1-w_G)y_G
= D u(1-u)(1-x)-a[Hu-L(1-u)].
\]

Consequently the unique resident that is its own best response is
\[
x_e=\max\left(0,1-\frac{a[Hu-L(1-u)]}{D u(1-u)}\right).
\]
This is an invasion criterion. We do not assume that a finite evolving population reaches or stays there.

Now compare to a simultaneous change in all carriers, which also changes v. Differentiation gives

\[
v'(x)=\frac{(1-2a)HL}{1-w_G+w_B}
 \left[\frac{v(1-u)}{y_G^2}-\frac{(1-v)u}{y_B^2}\right],\qquad
G'(x)=S(x)+v'(x)\log\frac{y_G}{y_B}.
\]

If \(x_e>0\), the two terms inside S have equal magnitude there. Since \(y_G>y_B\) at positive x, the extra factors of inverse yield force \(v'(x_e)<0\). The same strict negativity holds above \(x_e\) where \(S<0\). Therefore \(G'(x_e)<0\), G strictly decreases beyond \(x_e\), and \(G'(0)>0\). **Every global growth maximizer lies strictly between zero and the invasion-resistant reliance.** If \(x_e=0\), the same sign argument gives a global maximum at zero.

The point is not that copying is bad. When interior, some use improves on none. The mechanism is that a small deviation takes the record as given, while a population-wide deviation changes the future error rate of that same record. A fully copying population with a single output-sampled mark reproduces that mark even when wrong, and at stationarity has v=1/2. Both the physical channel and the objective matter.

## Tests that can make the result disappear

- **Externally refreshed marks.** If the record is a correct independent environmental reference before flip noise, \(w_G=w_B=1-a\), so v is constant. The two objectives coincide. This is an information source supplied from outside.
- **Uniform sampling of actions.** Replace \(Hp_j/y_j\) by \(p_j\). Then \(v(0)=a+(1-2a)u<u\). The invasion advantage from an initially unused record disappears. A different weighting rule can change the conclusion.
- **Longer or partitioned memory.** Votes from multiple visits, independent readings, anti-copying, changing contexts, sensor costs, mutations, endogenous extinction and finite occupancy all leave the proof's assumptions. They must be tested in their own right.
- **Growth versus survival.** A higher asymptotic log growth in a common environment need not rank persistence at finite carrying capacity, especially near extinction. There is no universal utility scale in this model.
