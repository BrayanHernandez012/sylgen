# Mathematical definitions

This document defines the numerical calculations used in the DNA and RNA analysis reports. Sequence transformations, strand orientation and biological interpretation are covered in [biology.md](biology.md).

## 1. Sequence length and base counts

All counts refer to the sequence after gaps, line breaks and formatting spaces have been removed. Let the canonical alphabet be

$$
\mathcal{C}_{\mathrm{DNA}} = \{A,T,G,C\},
\qquad
\mathcal{C}_{\mathrm{RNA}} = \{A,U,G,C\},
$$

and let the set of IUPAC ambiguity codes be

$$
\mathcal{I} = \{R,Y,S,W,K,M,B,D,H,V,N\}.
$$

For any symbol $x$, let $n_x$ denote the number of occurrences of $x$ in the processed sequence. The sequence length $L$, the number of known bases $K$, and the number of ambiguous bases $Q$ are

$$
L = \sum_{b\in\mathcal{C}} n_b + \sum_{i\in\mathcal{I}} n_i,
\qquad
K = \sum_{b\in\mathcal{C}} n_b,
\qquad
Q = \sum_{i\in\mathcal{I}} n_i = L-K,
$$

where $\mathcal{C}$ is the DNA or RNA canonical alphabet, as appropriate. For RNA, the count of $U$ takes the place of the count of $T$.

## 2. Known and ambiguous base percentages

For a non-empty valid sequence, the known-base and ambiguous-base percentages are

$$
P_{\mathrm{known}} = 100\frac{K}{L},
\qquad
P_{\mathrm{ambiguous}} = 100\frac{Q}{L}.
$$

Since $K+Q=L$, their unrounded values sum to 100 per cent.

## 3. Percentages of individual canonical bases

Each canonical-base percentage uses the total number of known bases as its denominator. For every $b\in\mathcal{C}$,

$$
P_b =
\begin{cases}
100\dfrac{n_b}{K}, & K>0,\\[4pt]
0, & K=0.
\end{cases}
$$

Thus, the DNA report gives percentages for $A,T,G,C$; the RNA report gives percentages for $A,U,G,C$. Ambiguous positions do not enter this denominator. If $K>0$, the unrounded percentages of all canonical bases sum to 100 per cent.

## 4. Percentages of individual IUPAC ambiguity codes

Each ambiguity-code percentage uses the total sequence length as its denominator. For every $i\in\mathcal{I}$,

$$
P_i = 100\frac{n_i}{L}.
$$

This applies to all accepted IUPAC codes, including $S$ and $W$. Each code is counted separately. Since each position contains exactly one symbol, the sum of these percentages equals the ambiguous-base percentage:

$$
\sum_{i\in\mathcal{I}} P_i = P_{\mathrm{ambiguous}}.
$$

## 5. AT/GC and AU/GC content

When the sequence contains at least one canonical base, the weak code $W$ contributes to the AT group in DNA and to the AU group in RNA, and the strong code $S$ contributes to the GC group. Other ambiguity codes do not enter these two content calculations.

Let the denominator be

$$
D = K+n_W+n_S.
$$

For DNA, the AT and GC contents are

$$
P_{\mathrm{AT}} =
\begin{cases}
100\dfrac{n_A+n_T+n_W}{D}, & K>0,\\[4pt]
0, & K=0,
\end{cases}
\qquad
P_{\mathrm{GC}} =
\begin{cases}
100\dfrac{n_G+n_C+n_S}{D}, & K>0,\\[4pt]
0, & K=0.
\end{cases}
$$

For RNA, replace $n_T$ with $n_U$ and $P_{\mathrm{AT}}$ with $P_{\mathrm{AU}}$. Whenever $K>0$, the two unrounded contents sum to 100 per cent.

If $K=0$, there are no canonical bases, so both contents are defined as zero, including when the sequence contains $W$ and/or $S$ positions.

## 6. Display precision and empty sequences

The reports display percentages to two decimal places. Counts and percentage calculations are made before this display formatting is applied.

The analysis reports require a non-empty sequence after gaps have been removed. If $L=0$, the input is rejected and percentages are not calculated.
