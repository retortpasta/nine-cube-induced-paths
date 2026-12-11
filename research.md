# An upper bound for the nine-dimensional snake

Yusuke Saito · 11 December 2026 · AI-assisted with OpenAI Codex · Unrefereed

**Theorem.** An induced path in the nine-dimensional binary cube has at most **245 edges**. Together with the published 191-edge construction this gives $191\le s(9)\le245$. The public certificate dated 10 December 2026 gives an upper bound of 247 edges. Our five-face proof below first excludes 248 vertices. The [three-point proof](three_point/README.md) then excludes 247 vertices, using 20,205 possible five-face profiles and 73 integer multipliers. [Record and references](https://leapsinbounds.org/constants/snake-in-the-box-9/) · [191-edge construction](https://arxiv.org/abs/2607.15270).

## Reducing the question to one size

The vertices of $Q_n$ are the length-$n$ binary words. Two words are adjacent when one bit differs. A snake is a simple path whose vertex set induces precisely its path edges. Every consecutive segment of a snake is another snake. For the first bound we rule out a snake on $m=248$ vertices, since a longer snake would have a consecutive segment of this size. In this first proof $S$ denotes such a hypothetical vertex set and $n=9$.

We use three families of nonnegative integer variables. Let $y_i$ count vertices outside $S$ with exactly $i$ neighbors in $S$. Let $D_d$ count **ordered** pairs of vertices of $S$ at Hamming distance $d$. Finally let $x_p$ count five-dimensional coordinate faces for which the intersection with $S$ has profile $p$ as defined below. We give an integer linear combination of valid equalities and inequalities with nonnegative coefficients on every variable and negative right side.

## The exterior and distance equations

The possible exterior degrees are $0,\ldots,8$. If an exterior vertex $v$ had all nine neighbors in $S$, any selected vertex at distance two from $v$ would already have two neighbors in the first shell. Hence it could have no further selected neighbors. The selected component containing a neighbor of $v$ could not leave the first two shells, which together contain just $9+36=45$ vertices. This contradicts connectedness and $m=248$.

Vertex counts, edges between the two sets and ordered pairs give
$$
\sum_i y_i=512-m,\qquad \sum_i i y_i=7m+2,\qquad
\sum_d D_d=m^2,\quad D_0=m,\quad D_1=2(m-1).
$$
The two parity classes in $S$ have equal size, so $\sum_d(-1)^d D_d=0$.

We use one prior combinatorial inequality. In dimension 9, when $m>28$, the sharp C3 bound reads
$$
10y_8+4y_7-y_6\le2m+96. \tag{1}
$$
The source proves the more general bound for open snakes in dimension at least nine. Its variables count exterior vertices by their number of neighbors in the snake, and its cardinality parameter counts vertices. See the theorem named <code>snake_c3_sharp</code> in the [pinned proof](https://github.com/daniel-munro/leaps-in-bounds/blob/bdd11ce0bd2181a7ffc3a79293c980c53c108b56/formal/LeapsInBounds/Proofs/HypercubeF1Cuts.lean). Equation (1) is an input to our proof.

For $1\le j\le9$ set
$$
K_j(d)=\sum_{a=0}^j(-1)^a\binom da\binom{9-d}{j-a}.
$$
A binomial coefficient outside its natural range is zero. We have the Delsarte inequalities $-\sum_d K_j(d)D_d\le0$. Indeed, for each set $J$ of $j$ coordinates, square $\sum_{u\in S}(-1)^{\sum_{a\in J}u_a}$. The sum of these nonnegative squares over $J$ equals $\sum_d K_j(d)D_d$ after expanding by ordered pairs.

## Profiles of five-dimensional faces

A coordinate five-face is obtained by freeing five coordinates and fixing the other four. There are $16\binom95=2016$ faces. Within any such face the selected vertices form a disjoint union of paths, including isolated vertices. This follows by restricting an induced path to a subset of vertices.

For a linear forest $F$ in $Q_5$ define the following 14 entries in order.

- $p_t$ for $0\le t\le3$ counts undirected contiguous subpaths of $t$ edges. In particular $p_0$ is the number of vertices. A component of $h$ vertices contributes $\max(0,h-t)$.
- $q_j$ for $0\le j\le5$ counts unselected face vertices having $j$ neighbors in $F$ within the face.
- $r_d$ for $2\le d\le5$ counts ordered pairs of vertices of $F$ at Hamming distance $d$.

Summing over profiles gives the face equations
$$
\begin{aligned}
\sum_p x_p &=2016,\\
\sum_p p_t x_p &=\binom{9-t}{5-t}(m-t),\\
\sum_p q_j x_p &=\sum_{i=0}^8\binom ij\binom{9-i}{5-j}y_i,\\
\sum_p r_d x_p &=\binom{9-d}{5-d}D_d.
\end{aligned}
$$

To prove the second line, the axes used by any subpath of length at most three are distinct. Immediate repetition revisits a vertex. An axis sequence $a,b,a$ makes the first and last vertices adjacent and creates a chord. Each subpath of $t$ edges therefore belongs to $\binom{9-t}{5-t}$ faces. For the third line, at an exterior vertex choose $j$ of its $i$ directions leading into $S$ and $5-j$ of the other $9-i$ directions. For the last line the containing face must include every coordinate on which the pair differs.

## Exhaustive enumeration and the integer contradiction

The program [faces.cpp](faces.cpp) considers two opposite $Q_4$ halves of a five-face. It lists every four-cube subset of maximum degree at most two. In the first half it keeps one representative under coordinate translations and permutations, all of which extend to symmetries of $Q_5$. In the other half it tries every eligible subset. A vertex of within-half degree two cannot occur at the same position as a selected vertex across the dividing coordinate. This condition is necessary and sufficient for the glued set to have maximum degree two. To remove cycles, the program traverses from every unvisited vertex of degree at most one. Any selected vertex left unvisited lies in a cycle component. The remaining cases give exactly **12,302 different profiles**. Families include the empty forest.

[weights.json](weights.json) gives multipliers for the displayed equations and inequalities, with zero for any omitted name. For the equations containing $q_j$ and $r_d$, the global sum is moved to the left with a minus sign. All inequalities are written with their left side at most their right side. In particular the Delsarte left sides have a leading minus sign. The verifier checks the sign of every inequality multiplier. It applies these multipliers to all possible columns separately. The minimum coefficient for the $y_i$, for the $D_d$, and for the $x_p$ is zero in each group. The resulting right side is **$-19,863,252$**. Every count on the left is nonnegative. This contradiction rules out 248 vertices and gives the intermediate upper bound of 246 edges.

The integer weights were obtained by rounding a numerical linear programming dual and compensating in the count equations. Only the final integer inequalities are used in verification. The [checker](verify.py) uses Python integers and invokes a C++20 compiler. Run <code>python3 -I -B verify.py</code> from the repository. No numerical optimizer is needed. In development a second program enumerated unordered pairs of four-cube halves and rejected components by their edge count. The two implementations gave identical files of 12,302 profiles.

## Lower bound and scope

The file [record.txt](record.txt) gives 191 coordinate flips starting from zero. It is the Orland et al. construction in the [public certificate](https://github.com/daniel-munro/leaps-in-bounds/blob/bdd11ce0bd2181a7ffc3a79293c980c53c108b56/certificates/snake-in-the-box/snake-in-the-box-9-lower-191.txt). The checker reconstructs all 192 distinct vertices and checks the Hamming distance of every pair. The maximum within the interval remains open. Both upper bounds use the cited sharp C3 inequality. The [three-point certificate](three_point/certificate.json) gives the stronger upper bound of 245 edges.
