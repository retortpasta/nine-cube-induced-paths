# A three-point certificate for the nine-cube snake

## Statement and source data

Let $s(9)$ count edges in a longest induced path of the binary nine-cube. We exclude 247 consecutive vertices of such a path by an integer certificate. Combined with the published 191-edge construction this gives $191\le s(9)\le245$. The [two-point argument](../research.md) introduces the five-face profiles, the exterior counts $y_i$, and the ordered-pair counts $D_a$. It also records the source of the earlier upper bound of 247 edges. This supplement adds counts of triples and positive semidefinite inequalities. A longer induced path always contains every shorter size as a consecutive segment. Throughout, assume $m=247$ vertices.

The only prior exterior-degree inequality used by the certificate is
$$
10y_8+4y_7-y_6\le2m+96 .
$$
This is the dimension-nine instance of [the pinned open-snake C3 theorem](https://github.com/daniel-munro/leaps-in-bounds/blob/bdd11ce0bd2181a7ffc3a79293c980c53c108b56/formal/LeapsInBounds/Proofs/HypercubeF1Cuts.lean). Its size hypothesis $m>28$ holds. For odd $m$, $\sum_d(-1)^dD_d=1$. In the level-$j$ Delsarte inequality, each character sum over $S$ is an odd integer. Consequently its square is at least one and the sum over characters is at least $\binom9j$.

## Triple counts

For an ordered triple $(x,y,z)$ of selected vertices write $(a,i,j)=(d(x,y),d(x,z),d(y,z))$. The number $T_{aij}$ of such ordered triples with these *specified distances* is invariant under permutations of the three indices, by relabeling the vertices. Store one variable for each sorted triple of positive distances. With a zero distance the count is $D_{\max(a,i,j)}$. Given $x,y$ at distance $a$, the number of possible third vertices in the entire cube is
$$
P_a(i,j)=\binom a{(a+i-j)/2}\binom{9-a}{(i+j-a)/2}.
$$
A nonintegral or out-of-range index makes the expression zero. This follows by choosing the changed coordinates among those on which $x,y$ disagree and then among those on which they agree. It gives $0\le T_{aij}\le P_a(i,j)D_a$ and $\sum_{i,j}T_{aij}=mD_a$. A further restriction is
$$
0\le 2D_a-\sum_j T_{a,1,j}\le 2\binom9a .
$$
The inner sum for fixed $x,y$ counts selected neighbors of $x$. Deficit one occurs only when $x$ is a path endpoint, and each of the two endpoints has at most $\binom9a$ possible partners at distance $a$.

The span of three vertices uses exactly $r=(a+i+j)/2$ directions, because each varying coordinate contributes two to the sum of their mutual distances. When $r\le5$, summing face profiles recovers $\binom{9-r}{5-r}T_{aij}$. For implementation the local count uses unordered triples whose sorted distances are $(a,i,j)$. To obtain the specified ordered count, multiply by 6 for three equal distances, by 2 for exactly two equal distances, and by 1 for three distinct distances.

## Additional path counts inside a face

A pattern spanning $1\le r\le5$ directions is contained in $\binom{9-r}{5-r}$ five-faces. Count each occurrence within a face with weight $210/\binom{9-r}{5-r}$. The respective weights are $3,6,14,42,210$. Across all faces every global occurrence of such a pattern has total weight 210.

For $t=4,5$ count undirected path segments of length $t$ with this weight. Their total is $210(m-t)$. We also mark one end $u$ of a $t$-edge segment and choose a selected vertex $v$ with $d(u,v)=d$, where $1\le t\le3$, $2\le d$ and $d+t\le5$. The union spans at most five directions. Write $W_{t,d}$ for its weighted total across all faces. For each ordered pair $u,v$, at most two length-$t$ segments start at $u$. Exactly one of those is lost if $u$ is within $t-1$ edges of one of the two ends of the full path, as $2t<m$. This gives
$$
0\le420D_d-W_{t,d}\le420t\binom9d .
$$
The selected vertex $v$ may lie on the segment.

## A positive semidefinite constraint with a short proof

Fix $0\le k\le4$. Take $k$ ordered, disjoint, ordered pairs of coordinate indices $(a_1,b_1),\ldots,(a_k,b_k)$. For a set of coordinates $I$ write
$$
h(I)=\prod_{\ell=1}^k\big({\bf1}_{a_\ell\in I}-{\bf1}_{b_\ell\in I}\big).
$$
For each base vertex $z$ and integer weights $w_k,\ldots,w_{9-k}$ form the square of
$$
\sum_{i=k}^{9-k} w_i\sum_{x\in S:\ d(z,x)=i} h(z\mathbin{\triangle} x),
$$
identifying bit strings with sets of coordinates so that $\triangle$ is symmetric difference. Sum over all $k$ disjoint pairs and over $z$ in either $S$ or its complement. Divide by $2^k$. Both results are nonnegative.

Here is the coefficient in the expanded square. For $I=z\triangle x$, $J=z\triangle y$, put $i=|I|$, $j=|J|$, $a=d(x,y)$, $t=(i+j-a)/2$. To contribute to $h(I)h(J)$, each coordinate pair must join the $11$ and $00$ cells in the two membership bits (positive), or join the $10$ and $01$ cells (negative). The order of the two coordinates contributes the same factor two per pair. With $(s)_h$ the falling factorial, the coefficient left after division is
$$
H_k(a,i,j)=\sum_{\ell=0}^k(-1)^{k-\ell}\binom k\ell
(t)_\ell(9-i-j+t)_\ell(i-t)_{k-\ell}(j-t)_{k-\ell}.
$$
The matrix with entries $\sum_a H_k(a,i,j)T_{aij}$ therefore has nonnegative quadratic form on every weight vector. The complement-base matrix has the same expression with $P_a(i,j)D_a-T_{aij}$. These identities are the only semidefinite facts needed by the certificate.

## Exact verification

The file [certificate.json](certificate.json) lists the row names and integer multipliers. For the square rows it stores $k$, the base class, and the concrete integer vector $w$. The [row generator](model.py) computes the coefficients of the negative square, so that every inequality has the form “left side at most right side”. All inequality multipliers are checked to be nonnegative.

The combined left side is bounded below using its minimum coefficient in each of four groups. The shell counts sum to $512-m$, the distance counts sum to $m^2$, and the face counts sum to 2016. The sum of the positive-distance triple variables with sorted indices is at most $m^3$, because each equals a count of certain ordered triples and those classes are disjoint. For each group with a negative minimum coefficient we use that minimum times the corresponding upper bound on the sum. A group with all coefficients nonnegative contributes a lower bound of zero. All face columns are checked by exhaustive enumeration of linear forests in $Q_5$.

[The verifier](verify.py) checks these bounds using integer arithmetic. Numerical optimization was used to discover the rational inequalities and their multipliers. The computation of the contradiction uses the displayed rules and the published shell bounds.

The minimum-coefficient bounds give a combined left side of at least $-12{,}912{,}276{,}968{,}297{,}976$, while its combined right side equals $-15{,}690{,}150{,}331{,}828{,}301$. These integer inequalities contradict each other.
