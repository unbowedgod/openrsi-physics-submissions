# Proof of p_c^site(Z^2) >= 1403/2500 = 0.5612 by an invariant-cone certificate

**Theorem.** For independent nearest-neighbour site percolation on Z^2, p_c >= q* = 1403/2500 = 0.5612.

Kernel parameters (exact; also in `certificate.json`; d10 = d11 = dl10 = dl11 = 0, i.e. the pair rule below is used):

| sender (oriented) | oo | tt | to | ot | e |
|---|---|---|---|---|---|
| 10 | 1033203/50000000 | 2026411/20000000 | 15403493/100000000 | 7137/100000000 | 125913/20000000 |
| 11 | 2602311/50000000 | 2230797/25000000 | 8128273/50000000 | 209/100000000 | 531723/6250000 |

Minority retention (sender 01 / 11): after 1 published majority (w, h) = (59872033/100000000, 19941377/20000000);
after 2: (wb, hb) = (31124049/50000000, 99640109/100000000); after 0: (w0, h0) = (23301631/25000000, 45634433/50000000).

q* and all kernel parameters are the exact rationals in `certificate.json`; `check_exact.py` (Python standard
library, `fractions.Fraction` only) verifies every finite inequality used below. Sections 1 and 6 follow the
framework of van den Berg and Ermakov (1996) as used by Xu (Hexagon 2611.01212v1) and the Left-to-Solve
candidate (PR 241732); Sections 2-5 are written out here for the generalized publication kernel, and the
cone/interval certificate replaces their scalar invariants.

Notation. q = q*, p = 1 - q. S = Z^2 with nearest-neighbour adjacency, S* its matching lattice (eight neighbours).
e1 = (1,0), e2 = (0,1). Directions D = {+e1, +e2, -e1, -e2}; +e1, +e2 are positive.

## 1. The two-layer graph L and the reduction

Over each x in Z^2 put a column of two sites, upper and lower, each open independently with probability p.
The column state is s = (u, l) in {0,1}^2, written 00, 01, 10, 11 (upper bit first); the prior is
pi(s) = p^(u+l) q^(2-u-l). The graph L has the vertical edge inside each column, all nearest-neighbour edges
inside each layer, and an edge from the upper site over x to the lower site over x + e_i (i = 1, 2). For
neighbouring columns x and x + e_i the open sites are joined by an edge of L iff

    E(s_x, s_{x+e_i}) = u_x u_{x+e_i}  or  l_x l_{x+e_i}  or  u_x l_{x+e_i}     (a "natural connection").

The map phi(x1, x2, j) = (x1 - x2, x1 + x2 + j) (j = 1 upper, 0 lower) is a bijection from the sites of L onto
Z^2 and maps every edge of L to an edge of S* (in-layer edges to diagonal steps, column edges and the
upper-to-lower edges to vertical/horizontal steps); this is the embedding used by van den Berg and Ermakov and
checked in Xu's paper (the image is S* minus the vertical edges (a,b)-(a,b+1) with b - a odd). Hence an infinite
open cluster of L at density p gives one of S* at density p, so p >= p_c(S*).

Russo (Z. Wahrsch. 56 (1981) 229-237) proved p_c(S) + p_c(S*) = 1 for site percolation. So it suffices to show:

(*) if theta_S(q) > 0 then, with positive probability, L has an infinite open cluster at density p.

Indeed if q > p_c(S) then theta_S(q) > 0, so p >= p_c(S*) = 1 - p_c(S), i.e. q <= p_c(S), a contradiction;
hence q <= p_c(S).

## 2. The exploration

Pin the root column (over the origin O) to 11 (an event of probability p^2). Vertices of S receive a published
bit when they are assigned. O is assigned with bit 1. A vertex with published bit 1 that has not been expanded and
has at least one unassigned neighbour is eligible. Expansion of x assigns all currently unassigned neighbours of x
at once (its fresh children, a "batch") and publishes a vector y in {0,1}^batch. Eligible vertices are expanded in
breadth-first order: by depth in the discovery tree, then by the time their parent was expanded, then by the
sibling order below. A vertex never gets a second parent: each vertex is assigned once.

Arrival direction, slots, roles. A nonroot vertex x reached from its parent c by the step a = x - c in D has the
three slot directions D \ {-a}. The direction a is "straight", the other direction of the same sign as a is
"bend", and the remaining one (sign opposite to a) is "minority"; straight and bend are "majority". Siblings are
expanded in the order bend, straight, minority (root: +e1, +e2, -e1, -e2). The fresh slots of x are the slot
directions whose neighbour is still unassigned when x is expanded.

Oriented coordinates. For a vertex of positive arrival use (u, l); for negative arrival exchange the two layers.
In oriented coordinates of a sender x, the state 01 is "weak" and 10, 11 are "strong": a weak sender has a natural
majority connection exactly to children with oriented lower site open, a strong sender to every nonempty child
(direct check of E for the four directions).

Kernel. At the root, y is the vector of natural connections. At a nonroot sender x in state s with fresh slots F
and fresh children states t = (t_c), y is drawn from a kernel K(y | s, t) with y <= n(s, t) coordinatewise,
where n is the vector of natural connections, using randomness independent of everything else. The kernel used
here (exact definition: `check_exact.py`, class `Kern`; parameters in `certificate.json`):

1. If both majority slots are fresh, both naturally connect, and x is strong (oriented 10 or 11): publish only
   one of them with probabilities depending on the oriented states of the two children (whether each is 10 or
   not): (oo, oo), (tt, tt), (to, ot) / (ot, to); otherwise both.  [The Left-to-Solve kernel is the case
   oo = tt = d, to = d + delta, ot = d - delta.]
2. If exactly one majority slot is fresh, x is strong, that child naturally connects and its oriented state is
   not 10: publish it with probability 1 - e (e = e10 or e11 by the sender's oriented state).
3. If both majority slots and the minority slot are fresh and the minority child naturally connects with oriented
   (sender coordinates) state 01: keep it with a probability depending on the number of published majority
   successes (0, 1, 2) and on whether the sender is 01 or 11: (w0, h0), (w, h), (wb, hb).
   (A sender in oriented state 10 never reaches this rule: it has no natural connection to a minority child
   that is 01 in sender coordinates. `check_exact.py` uses the 11 parameters for every non-01 sender, which
   therefore only affects senders in state 11.)
4. All other natural bits are published as they are.

Every published 1 is a natural connection; only published bits (and positions) are used to choose the next
expansion. A published-1 child is later expanded unless it has no fresh neighbour then (an empty batch).

## 3. Factorization (likelihood on the discovery tree)

Lemma 1. Fix a finite public history H of positive probability. Conditionally on the column states, the
probability of H is a product, over the batches of H, of K(y_batch | s_parent, t_batch) (natural bits at the
root). Hence the conditional law of the column states given H is proportional to
prod_x pi(s_x) prod_batches K(y | s_parent, t_batch), and the states of unassigned vertices are independent of H
with their priors.

Proof. Replay H: the next batch (its vertex and its fresh set) is a function of the published bits and positions so
far, so choosing it adds no factor; given the states, the batch publication has probability K(y | s, t) because
the kernel uses fresh independent randomness. Multiply. Unassigned vertices do not occur. []

Each vertex occurs in exactly one batch as a child (or is the root) and in at most one batch as the parent, so
the factor graph is a tree (the discovery tree, with one factor per batch joining a parent and its fresh
children). Belief propagation is exact on it:

* Down-message of an assigned vertex x (its subtree's likelihood as a function of s_x):
  D_x(s) = sum_t prod_c pi(t_c) D_c^{y_c}(t_c) K(y | s, t), where D_c^1 = D_c for a published-1 child and
  D_c^0 = 1 for a published-0 child (never expanded); D_x = 1 if x is not expanded.
* Cavity of a vertex b with parent c (everything except b's subtree):
  P_b(s_b) = pi(s_b) sum_{s_c} P_c(s_c) sum_{t_sib} prod_sib pi(t_sib) D_sib^{y_sib}(t_sib) K(y_c | s_c, (s_b, t_sib)),
  where P_c is c's cavity (P_O = point mass at 11).
* When b is expanded, its children are unassigned, so (Lemma 1) the conditional law of b's published vector given
  H is sum_s P_b(s) nu_s(y) / sum_s P_b(s), with nu_s(y) = sum_t prod pi(t_c) K(y | s, t).

All of these are multilinear (linear in each message separately).

## 4. Geometry and order facts

Lemma 2 (missing neighbour; Xu, Lemma "Missing neighbor"). A minority child y of a nonroot vertex x never has a
fresh bend slot. Proof: let x = c + e (e in D) and y = x + f, where f has sign opposite to e and f != -e.
The arrival direction of y is f; its majority directions are f and the other direction g of the same sign as f.
The two directions of that sign are f and -e (since -e has sign opposite to e and -e != f), so g = -e. Hence the
bend neighbour of y is y - e = c + f, a neighbour of c. (Example: e = +e1, f = -e2, bend neighbour c - e2.) When c was expanded, all neighbours of c
were assigned (as children of c or earlier). Hence y's bend slot is never fresh. []
So a minority child has at most one fresh majority slot ("kind min"); other vertices ("kind maj"; children of
the root are also allowed every pattern) may have any subset of their three slots fresh.

Lemma 3 (order). When b (child of c) is expanded: (i) siblings of b later in the sibling order are not yet
expanded; (ii) earlier siblings have been expanded (or skipped), and none of their children has been expanded.
Proof: breadth-first order expands all vertices of depth k before any of depth k+1; among children of c the order
is bend, straight, minority. Children of b's siblings have depth depth(b)+1. []

## 5. Invariant cones and intervals (the certificate)

The certificate gives, for k in {maj, min}, a finite set G_k of nonnegative 3-vectors (oriented, on the nonempty
states 01, 10, 11) and an interval [vlo_k, vhi_k].

Claim A. Every down-message D_x of an assigned vertex of kind k, restricted to nonempty states and written in
x's oriented coordinates, lies in the cone C_k generated by G_k. (A published-1 vertex is nonempty, and a child in
state 00 never has a published 1, so only the nonempty components ever enter a published-1 message.)

Proof by induction on the height of x's subtree. Height 0: D_x = (1,1,1), which the checker verifies is in C_k.
Step: D_x is multilinear in the messages of its published-1 children, each in C_{k'} by induction, so D_x lies in
the cone generated by the images of generator tuples; the checker verifies every such image (for every arrival
direction, every allowed fresh pattern, every published vector) lies in C_k (exact 2D convex-hull membership). []

Claim B. Every cavity P_b of a nonroot vertex b that is not a root child is, in b's oriented coordinates,
proportional to (q, q v, p) on (01, 10, 11) with v in [vlo_k, vhi_k], k = kind(b); a root child has v = 1.

Proof by induction on depth. Root children: P_b = pi(s_b) 1[s_b nonempty] (the pinned root connects to every
nonempty column and its batch publishes natural bits), i.e. (q, q, p) up to a factor. Step: P_b is linear in P_c
(two endpoints of c's interval, or v = 1) and multilinear in the siblings' messages (cones C, or 1 for failures);
the checker computes every image vector and verifies that its 11/01 ratio is exactly p/q, its 00 entry is 0, and
v = (10 entry)/(01 entry) lies in [vlo, vhi]. Every true cavity is a nonnegative combination of image vectors with
this fixed 11/01 ratio, and the ratio 10/01 of such a combination lies between the extreme ratios. []

Claim C (domination at every expansion). For every history H and expanded vertex b, the law of b's published
vector stochastically dominates the product Bernoulli(q) law on b's fresh slots.

Proof. Since sum_s P_b(s)(nu_s(U) - beta_q(U)) is linear in P_b for each up-set U, it suffices to check it on a
set of vectors whose cone contains P_b. Using Lemma 3, P_b is a combination of the vectors obtained from: c's
cavity at an endpoint of its interval (or v = 1), earlier siblings' messages in the finite depth-1 set (expanded,
all children unexpanded), later siblings' message 1. The checker computes all of these exactly and verifies the
inequality for every allowed fresh pattern of b and every nontrivial up-set of {0,1}^F (1, 4 or 18 of them for
|F| = 1, 2, 3). Root children (v = 1) are checked the same way. At the root, the four bits are independent with
success probability 1 - q^2 >= q. Monotone (up-set) domination for all up-sets is equivalent to stochastic
domination (Strassen; for finite products the up-set inequalities are the criterion). []

## 6. From batch domination to (*)

This is the standard comparison argument (van den Berg-Ermakov 1996; written out in Xu, Lemma "Global domination",
and in the Left-to-Solve README); we restate it. For each history H, Claim C and Strassen's theorem give a joint
law Q_H of (Y, C) with Y distributed as the published batch given H, C ~ Bernoulli(q)^batch and C <= Y. Run the
exploration; after it publishes Y draw C from Q_H(. | Y) with fresh randomness; at the root draw an independent
Bernoulli(q) bit (<= the published 1). Start from an independent Bernoulli(q) reserve field on Z^2 and replace the
reserve on each batch by C. Given the past (public record and earlier comparison bits), the comparison kernels
used only public data and fresh randomness, so conditioning on earlier comparison bits does not change the law of
the next Y given H; averaging Q_H(C | Y) gives exactly Bernoulli(q)^batch, independent of the past, so each
replacement preserves the product law of the whole field; each coordinate changes at most once, so the limit field
xi is i.i.d. Bernoulli(q). If the exploration stops, every neighbour of every published 1 is assigned; a xi-open
path from the root stays in the published-1 set (each new vertex is assigned and xi <= published bit), so the
xi-cluster of the root is finite. Hence {root in infinite xi-cluster} implies infinitely many expansions; the
expanded columns are distinct, each joined to its parent by an open edge of L and internally connected, giving an
infinite open cluster of L through the root column. Unconditioning the pinned root costs the factor p^2:
P_p(root column in an infinite L-cluster) >= p^2 theta_S(q). This is (*). []

## 7. What is checked by machine and what is not

Machine-checked exactly (`check_exact.py`): Claims A, B, C on all generator images (10080 cone images, 6592
cavity images, 100884 up-set inequalities), the root step, and the parameter ranges (kernel probabilities in
[0,1]). Minimum domination margin 816953481469368904633488713873237933575164602519014173 /
10801187210079747432344077304134227495221859824218750000000 (about 7.56e-5), attained at a majority vertex with
two fresh majority slots for the event "at least one majority child published".

Not machine-checked: Sections 1-4 and 6 (written arguments above, following the published/preprint arguments of
van den Berg-Ermakov, Xu and the Left-to-Solve candidate), Russo's theorem and Strassen's theorem (cited, as used in
those works; we did not reopen the original papers). The embedding phi and Lemma 2 were re-derived here; the
abstraction of the real process by kinds/patterns/order was cross-checked by brute-force enumeration of exact
posteriors on simulated explorations of the actual lattice (`tools/bruteforce.py`, see check_output.txt).

How the certificate was found (not part of the proof): a float prototype of the same cone recursion
(`tools/cone.py`) reproduces Ashton's saturation value 0.556788090 for natural publication and confirms the
Left-to-Solve kernel at 0.560235; a reduced one-chain model (`tools/chain.py`) showed that thinning only the
double successes in which exactly one child is in oriented state 10 (keeping that child) is the useful lever;
Nelder-Mead over the 16 parameters in the full model then gave q = 0.5612 (0.5613 fails for this family).
The cones are produced by 15 outer (nested, hence invariant) iterations from the full simplex
(`tools/build_cert2.py`); rebuilding from `tools/p5612.json` reproduces `certificate.json` byte for byte.
