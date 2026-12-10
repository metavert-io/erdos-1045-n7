# The regular heptagon maximises the distance product at diameter 2

**Jon Radoff** — note, 30 November 2026; revised 8 December 2026 to credit prior work and 10 December 2026 to correct
the credits (computer-assisted; not refereed; not formalised)

## Abstract

For points z₁, …, zₙ in the plane with all pairwise distances at most 2, Erdős, Herzog and Piranian asked for the
maximum of Δ = ∏_{i≠j} |zᵢ − zⱼ| and whether the regular polygon attains it (Erdős Problem #1045). For even n ≥ 4 it
does not. For odd n it does for n ≤ 5 [IL, CDDHT]. Before this note, Liu [Li1] proved it for n = 7 and 9, and
Efe Eren [Er] for every odd n ≤ 15. We give an independent computer-assisted proof of the case n = 7:
Δ ≤ 7⁷ sec⁴²(π/14), with equality only for the regular heptagon. Its overall route differs from theirs, but it shares
ideas with each (§1, "Prior work on n = 7"). Known structure results reduce the problem to 18
possible diameter graphs.
Hand estimates (a Hadamard bound and a
Schur–Vandermonde bound) remove the graphs with a triangle or a vertex of degree at least 5, and a stability form of
Reinhardt's perimeter inequality bounds the sides and long diagonals from below. The graphs with a Hamiltonian
diameter path, which include the heptagon's own, are handled by a decomposition of log Δ into terms that each
depend on two neighbouring angles, which reduces this case to a two-variable tangent-plane inequality and a
three-variable "end lemma". The remaining graphs are handled by
determinant envelopes in three variables. The seven low-dimensional inequalities are certified by interval
branch-and-bound: 97,971 boxes, each checked in Arb ball arithmetic by two separately written verifiers, with exact
checks that the boxes tile each domain.

## 1. Statement

For z = (z₁, …, zₙ) ∈ ℂⁿ with |zᵢ − zⱼ| ≤ 2 for all i, j, let

  Δ(z) = ∏_{i≠j} |zᵢ − zⱼ| = ∏_{i<j} |zᵢ − zⱼ|².

**Theorem** (Liu [Li1, Theorem 1.3]; Efe Eren [Er, Theorem 1.1]). If n = 7, then Δ(z) ≤ K := 7⁷ sec⁴²(π/14)
(log K = 14.68782441492926…), with equality if and only if z₁, …, z₇ are the vertices of a regular heptagon of
diameter 2.

The regular heptagon of diameter 2 has circumradius sec(π/14), side a* = 4 sin(π/14), short diagonal
b* = 8 sin(π/14) cos(π/7) and long diagonal 2, so K = 4⁷ a*¹⁴ b*¹⁴, which is the value in the problem statement.

**Notation.** g = π/7; s(x) = 4 sin(x/2); q(x, y) = 3 − 2cos x − 2cos y + 2cos(x + y);
φ(x, y) = log s(x) + log s(y) + log(4 q(x, y)); λ = ∂ₓφ(g, g) = ∂ᵧφ(g, g) = 1.10855478763888056…
Then s(g) = a*, 4q(g, g) = b*², and log K = 7 log 4 + 7 φ(g, g).

**Prior work.** The problem is due to Erdős, Herzog and Piranian [EHP, p. 143]; Pommerenke [Po] proved
Δ ≤ 2^{O(n)} nⁿ. Danzer and Pommerenke [DP] determined the maximum for n ≤ 4 and showed that the regular polygon is not
optimal for any even n ≥ 4. This was found again in the problem's forum thread on 3 October 2025: Hu and Tang [HT] gave
counterexamples for n = 4 and 6, and Cambie [Ca] showed it for every even n ≥ 4; the problem page [E] credits them.
Sothanaphan [So] and then Cambie, Decadt, Dong, Hu and Tang [CDDHT] proved lim inf Δ_max/nⁿ > 1 along even n (constants
1.037 and 1.268). Ibragimov and Le [IL] proved the case n = 5, and the case n = 7 under an additional inequality on
the products of the sides (as summarised in [Li1, §1.1]). [CDDHT] also determined the maximum for n ≤ 5 and
conjectured that the regular polygon is optimal for every odd n; according to [Li1, §1.1], this conjecture goes back
to Danzer and Pommerenke [DP]. coleski [C] gives a proof of n = 6, presented as Lean-verified, and B. Hu
[Hu] claims a proof for every odd n ≥ 2^(10^8) and every even n ≥ 2^(10^120).

**Prior work on n = 7.** Ibragimov and Le [IL] proved the case n = 7 under an additional inequality on the products of
the sides (see above). The case was settled before this note was first released (30 November 2026). Liu [Li1]
determined the maximum for n = 6, 7, 8 and 9 and showed that the maximiser is unique in each case, by a
computer-assisted proof (certified branch-and-bound over strata indexed by spanning trees of the diameter graph); for
n = 7 the maximum is K, attained only by the regular heptagon. Efe Eren [Er] proved that the regular n-gon is the unique
maximiser for every odd n ≤ 15, with a proof by hand for n = 7. Liu [Li2] and Efe Eren [Er, Theorem C] also proved that
the regular n-gon is a nondegenerate strict local maximiser for every odd n, He [He] proved a quadratic local-maximality
estimate for every odd n ≥ 5, and Přibil [Pr] gives a computer-assisted proof for n = 17 that is conditional on results
of [Er]. We learned of these preprints on 8 December 2026. The proof below was found without knowledge of them, so it
is an independent confirmation of the case n = 7, not a new result. Its overall route differs from those of [Li1] and
[Er] (a case split over the 18 possible diameter graphs, hand bounds, and interval certificates in two and three
variables), but it shares ideas with each: like Liu's proof it splits into cases by the diameter graph (in [Li1] by
its spanning trees) and certifies the cases by interval branch-and-bound, and like Efe Eren's proof for n = 7 its main
step (§8) sums a tangent-plane inequality, with Reinhardt's perimeter theorem (in [Er] through the perimeter bound in
the summation, here through the bounds of Lemma 1).

## 2. Structure of a maximiser

A maximiser exists by compactness. Fix one, z; then Δ(z) ≥ K > 0, so its points are distinct. The following
facts are proved in §2 of Cambie–Decadt–Dong–Hu–Tang [CDDHT].

- (S1) Every point has a diametral partner, i.e. |zᵢ − zⱼ| = 2 for some j.
- (S2) Every zᵢ is an extreme point of the convex hull. So the seven points are the vertices of a strictly convex
  heptagon, and its diameter is 2.
- (S3) The diameter graph G, whose edges are the pairs at distance exactly 2, is connected.
- (S4) Any two diameters intersect [Datta]. With (S2), G is a straight-line thrackle. So, by Woodall's theorem, G is
  a caterpillar or an odd cycle with extra vertices each joined to a vertex of the cycle.
- (S5) G has at most 7 edges [Hopf–Pannwitz] and no even cycle.

For n = 7 these leave 18 graphs:
- C₇;
- C₅ with two pendant vertices, both at one cycle vertex, at adjacent cycle vertices, or at cycle vertices two apart;
- C₃ with four pendant vertices, in 4 distributions;
- the 10 caterpillars on seven vertices (the eleventh tree, the spider with three legs of length 2, is not a
  caterpillar).

Among the trees, T1 is the path on six vertices with a pendant at its second vertex (branch lengths 4, 1, 1). T2 has a
pendant at the third vertex (branch lengths 3, 2, 1). T4 and T5 have two vertices of degree 3, at distance 2 (T4) or
adjacent (T5).

**Case split.**
(i) If G contains a triangle, use §4.
(ii) If G has a vertex of degree ≥ 5, use §5.
(iii) If G has a vertex of degree 4, use §6. These graphs are three trees and C₅ with both pendants at one vertex.
(iv) Otherwise G is one of P₇, C₇, T1, T2, T4, T5, or C₅ with pendants at two distinct vertices. P₇, C₇ and C₅ with
pendants at adjacent vertices contain a Hamiltonian path (§8). T1, T2, T4 and T5 use §7. C₅ with pendants two apart
contains T4 as a spanning tree, so it also uses §7.

Each lemma below holds for every configuration whose diameter graph *contains* the tree it names (or has a vertex of the
degree it names), with all other distances at most 2. (S2) is used only where stated.

## 3. Reinhardt stability

Label the hull vertices cyclically. Let aᵢ, bᵢ, cᵢ (i = 1, …, 7) be the sides, the short diagonals (cyclic distance 2)
and the long diagonals (distance 3), so that Δ = ∏ aᵢ² bᵢ² cᵢ². Reinhardt [R, Satz 2] proved the following for n not
a power of 2. The convex n-gons of diameter d with largest perimeter are exactly the equilateral ones inscribed in a
Reuleaux polygon of width d with every Reuleaux vertex a polygon vertex. The regular heptagon is one of them, so
Σ aᵢ ≤ 7a*. We also have bᵢ ≤ aᵢ + aᵢ₊₁ and cᵢ ≤ 2, so by AM–GM ∏ aᵢ ≤ a*⁷ and ∏ bᵢ ≤ (2a*)⁷.

**Lemma 1.** If the points are in convex position (S2) and Δ ≥ K, then every long diagonal is at least 2cos⁷(π/7) = 0.96382566… and every side is at least
0.20868444….

*Proof.* K ≤ Δ ≤ 4⁶ cⱼ² a*¹⁴ (2a*)¹⁴, and b*/(2a*) = cos(π/7), so cⱼ ≥ 2cos⁷(π/7). For a side t = aⱼ, AM–GM on the
other six sides gives ∏_{i≠j} aᵢ ≤ ((7a* − t)/6)⁶. So K ≤ 4⁷ t² ((7a* − t)/6)¹² (2a*)¹⁴. With u = t/a*, this reads
2 log u + 12 log((7 − u)/6) ≥ 14 log cos(π/7). The left side increases on (0, 1), and its root is u* = 0.2344548…, so
t ≥ a*u* = 0.2086844…. ∎

## 4. A diameter triangle

**Lemma 2.** If G contains a triangle, then log Δ ≤ 13.830 < log K.

*Proof.* Put the triangle at Aⱼ = Rωʲ (R = 2/√3, ω = e^{2πi/3}). The other points B₁, …, B₄ lie in the Reuleaux
triangle L = ∩ⱼ D(Aⱼ, 2). Since ∏ⱼ (B − Aⱼ) = B³ − R³, we get Δ = 64 |det M|² with M_{ik} = Bᵢᵏ(Bᵢ³ − R³), k = 0, …, 3.
Hadamard's inequality on the columns gives |det M| ≤ ∏ₖ 2mₖ, where mₖ = max_L |zᵏ(z³ − R³)|. By the maximum modulus
principle, mₖ is attained on the three boundary arcs. Interval evaluation on 4,000 pieces of one arc (the others follow
by symmetry) gives mₖ ≤ 2.14360, 1.81198, 1.53167, 1.32260. So log Δ ≤ log(64 · 4⁴) + 2 Σ log mₖ ≤ 13.8298. ∎
(The same argument with three free points is used by coleski for n = 6 [C].)

## 5. A vertex of degree at least 5

**Lemma 3.** If some vertex has five diametral partners, then log Δ ≤ 14.1639 < log K.

*Proof.* Pairwise distances are at most 2, so the partners lie on the circle |z − v| = 2 inside an arc of angle at
most π/3. Write their angles as θ₀ + (π/6)xᵢ with xᵢ ∈ [−1, 1]. Then
|zᵢ − zⱼ| = 4 sin(|θᵢ − θⱼ|/2) ≤ (π/3)|xᵢ − xⱼ|. The maximum of ∏_{i<j}(xᵢ − xⱼ)² over [−1, 1]⁵ is 110592/7⁷, attained
at 0, ±√(3/7), ±1 (the Fekete points, zeros of (1 − x²)P₄′; Stieltjes, Schur [S]). The remaining 11 pairs have
squared distance at most 4. So log Δ ≤ 11 log 4 + 20 log(π/3) + log(110592/7⁷) = 14.16382…. ∎

## 6. A vertex of degree 4 (certificate `cert_deg4`)

Let v = 0 have partners 2, 2e^{it₂}, 2e^{it₃}, 2e^{it₄} with 0 ≤ t₂ ≤ t₃ ≤ t₄ ≤ π/3 (after a rotation). Let A be these
five points and p(w) = ∏_{a∈A}(w − a). The two remaining points w₁, w₂ lie in L_A = ∩_{a∈A} D(a, 2), and
Δ = Δ(A) |p(w₁)|² |p(w₂)|² |w₁ − w₂|².

**Envelope.** The determinant of [[p(w₁), (w₁ − c)p(w₁)], [p(w₂), (w₂ − c)p(w₂)]] is p(w₁)p(w₂)(w₂ − w₁). Scale its
columns by √α and 1/√α and apply Hadamard's inequality to the rows. For every α > 0 and c ∈ ℂ this gives

  Δ ≤ Δ(A) · f(w₁) f(w₂),  f(w) = |p(w)|² (α + |w − c|²/α).

f is subharmonic, so its maximum over L_A is attained on ∂L_A. That boundary is covered by the arcs
{a + 2e^{iψ}} ∩ L_A, a ∈ A.

**Lemma 4.** For every fan (t₂, t₃, t₄) there are α, c with log Δ(A) + 2 log max_{∂L_A} f < log K. So log Δ < log K
whenever G has a vertex of degree 4.

The certificate covers (t₂, t₃, t₄) ∈ [0, 1.0472]³ (1.0472 > π/3) with 1,319 boxes. Each box is either an "order" box,
on which t₂ ≤ t₃ ≤ t₄ fails, or an "env" box, which carries one witness (α, c) valid on the whole box. Numerically,
the optimised envelope never exceeds about 13.08.

## 7. Leaf peeling for T1, T2, T4, T5 (certificates `cert_peelmv_T*`)

Remove two leaves w₁, w₂ of the tree. The core that remains is a five-vertex tree with edges of length 2. It is
parametrised by three turning angles θ ∈ [−π/3, π/3]³:
- choose a root r and run a breadth-first search, visiting neighbours in increasing label order;
- the first edge r → c₁ points along +x;
- any other child c of r has direction θₖ;
- a child c of p ≠ r has direction dir(p) + π + θₖ. So θₖ is the signed angle from (parent(p) − p) to (c − p).

|θₖ| ≤ π/3 because both segments are diameters. Each removed leaf wⱼ lies on the arc
Γⱼ = {uⱼ + 2e^{iψ}} ∩ ∩_{a∈core} D(a, 2), where uⱼ is its neighbour in the tree. As in §6, Δ ≤ Δ(core) f(w₁) f(w₂),
here with c = u₁ + c_rel (a valid choice that depends on the configuration). Alternatively,
Δ ≤ 4 Δ(core) |p(w₁)|² |p(w₂)|².

The labels below are those of the code (`types.json`). T1 removes leaves 5 and 6 and has root 0. T2 removes 6 and 3,
root 1. T4 removes 2 and 3, root 1. T5 removes 2 and 3, root 1.

**Lemma 5 (signs).** In convex position, only one sign pattern s of (θ₁, θ₂, θ₃) and its mirror −s occur:
T1 (+,−,+), T2 (−,+,−), T4 (+,+,+), T5 (−,−,−).

*Proof.* By (S2) and (S4), any two disjoint tree edges cross, so their endpoints interleave in the cyclic order of the
hull. Seen from a hull vertex p, the other vertices appear in counter-clockwise angular order. So the sign of θₖ is
determined by the cyclic order: θₖ > 0 if and only if c comes after the reference vertex in the counter-clockwise
order seen from p. Enumerating all 720 cyclic orders with vertex 0 first leaves exactly the patterns s and −s
(`code/checks/enum_orders.py`). ∎

Reflection preserves Δ and negates every θₖ, so only the octant s is needed. For T4, swapping vertices 5 and 6 (the two
leaves at vertex 4) swaps θ₂ and θ₃, so only θ₂ ≤ θ₃ is needed.

**Lemma 6.** On the octant s of each tree, min(Hadamard bound, decoupled bound) < log K.

| tree | octant | boxes | maximum of the bound (numerical) |
|---|---|---|---|
| T1 | (+,−,+) | 11,747 | 12.68 |
| T2 | (−,+,−) | 32,135 | 13.89 |
| T4 | (+,+,+), θ₂ ≤ θ₃ | 24,420 (632 by symmetry) | 12.68 |
| T5 | (−,−,−) | 21,104 | 13.93 |

## 8. Graphs with a Hamiltonian diameter path (certificates `cert_tp2d`, `cert_end3d`)

Let p₀, …, p₆ be a diameter path. In convex position its six edges pairwise meet. Enumerating the cyclic orders shows
that every step goes three places around the hull, always in the same direction. So the closed path p₀ … p₆ p₀ is the
star polygon {7/3}, and the closing pair p₆p₀ is a long diagonal. Let c be its length; by Lemma 1,
c ∈ [0.96382, 2].

Let γⱼ ∈ (0, π) be the angle at pⱼ between its two star neighbours. All turns have the same sense, each exterior angle
is π − γⱼ, and the turning number is 3. Hence

  Σ_{j=0}^{6} γⱼ = π.

For j = 1, …, 5 we have γⱼ ≤ π/3, since two diameters meet at pⱼ. The side p₁p₆ is at most 2, which gives
cos γ₀ ≥ c/4. So γ₀ ≤ arccos(0.9638/4) < 1.33, and likewise γ₆. By Lemma 1, γ₁ and γ₅ are at least 2 arcsin(0.2086/4).

**Path identity.** Sort the 21 pairs by their distance along the path:
- path distance 1: the 6 diameters;
- path distance 2: 5 sides of length s(γⱼ) (apex pⱼ, j = 1, …, 5);
- path distance 3: 4 short diagonals of squared length 4q(γⱼ, γⱼ₊₁) (j = 1, …, 4);
- path distance 4: 3 short diagonals;
- path distance 5: 2 sides;
- path distance 6: the closing pair.

Hence

  log Δ = 6 log 4 + Σ_{j=1}^{4} φ(γⱼ, γⱼ₊₁) + U(c; γ₅, γ₆, γ₀, γ₁),

  U = log s(γ₁) + log s(γ₅) + log c² + log A(c, γ₆) + log A(c, γ₀) + log B(c, γ₆, γ₅) + log B(c, γ₀, γ₁) + log E(c, γ₆, γ₀),

where
- A(c, x) = (2 − c)² + 8c sin²(x/2) is the squared length of the sides p₅p₀ and p₁p₆;
- B(c, x, y) = (4 sin(y/2) − c)² + 8c sin(y/2)(1 − sin(x + y/2)) is the squared length of the short diagonals p₄p₀ and
  p₆p₂;
- E(c, x, x′) = (4 cos σ − c cos δ)² + c² sin² δ, with σ = (x + x′)/2 and δ = (x − x′)/2, is the squared length of
  p₅p₁.

(This identity agrees with direct computation to 3·10⁻¹⁴ on 2,000 random admissible configurations.)

**Lemma 7 (tangent plane).** φ(x, y) ≤ φ(g, g) + λ(x + y − 2g) on (0, π/3]², with equality only at (g, g).

**Lemma 8 (end lemma).** U ≤ log 4 + 3φ(g, g) + λ(γ₅ + 2γ₆ + 2γ₀ + γ₁ − 6g) on the domain above, with equality only
at c = 2, γ₅ = γ₆ = γ₀ = γ₁ = g.

*Proof of the theorem in this case.* Add Lemma 7 for j = 1, …, 4 to Lemma 8. Since Σγ = π:
log Δ ≤ 7 log 4 + 7φ(g, g) + λ(2Σγⱼ − 14g) = log K. Equality forces every γⱼ = g and c = 2, which is the regular
heptagon. ∎

**Certificate for Lemma 7** (4,352 boxes on [0, 1.0472]²). φ is symmetric, so boxes with x > y throughout are
covered by symmetry. On a value box, the strict inequality is checked over the whole box. A local box lies inside
B₀ = [g − 0.08, g + 0.08]². On B₀ we check −∇²φ ≻ 0 (91 sub-boxes), so φ is strictly concave there and lies below its
tangent plane at (g, g).

**Certificate for Lemma 8** (2,894 boxes in (c, γ₆, γ₀) ∈ [0.9638, 2] × [0, π/2]²). γ₅ appears only in log s(γ₅) and
B(c, γ₆, γ₅), and γ₁ only in log s(γ₁) and B(c, γ₀, γ₁). So both can be maximised out:

  H(c, x) = max { log s(y) + log B(c, x, y) − λy : y ∈ [2 arcsin(0.2086/4), π/3], B ≤ 4 }.

It suffices to show H(c, γ₆) + H(c, γ₀) + R < C₀ := log 4 + 3φ(g, g) − 6λg, where
R = log c² + log A(c, γ₆) + log A(c, γ₀) + log E(c, γ₆, γ₀) − 2λ(γ₆ + γ₀). The boxes are of four kinds:
- *symmetric*: γ₆ > γ₀ on the whole box (the reduced inequality is symmetric);
- *infeasible*: a side or diagonal constraint fails on the whole box;
- *value*: the inequality is checked on the whole box;
- *local*: c ≥ 1.8 and γ₆, γ₀ ∈ g ± 0.15. If γ₅ or γ₁ lies outside the window g ± 0.2, the value check is repeated
  with that window removed. If both lie inside it, ∂U/∂c > 0 holds on [1.8, 2] × (g ± 0.2) × (g ± 0.15)² × (g ± 0.2)
  (checked on 92 sub-boxes), so U(c, …) ≤ U(2, …). At c = 2, U = log 4 + φ(γ₅, γ₆) + φ(γ₆, γ₀) + φ(γ₀, γ₁), and Lemma 7
  applies three times.

## 9. Certificates and their verification

| lemma | certificate | domain | boxes |
|---|---|---|---|
| 7 tangent plane | `cert_tp2d` | [0, 1.0472]² | 4,352 |
| 8 end lemma | `cert_end3d` | [0.9638, 2] × [0, π/2]² | 2,894 |
| 4 degree 4 | `cert_deg4` | [0, 1.0472]³ | 1,319 |
| 6 peeling T1 | `cert_peelmv_T1` | [0, T] × [−T, 0] × [0, T] | 11,747 |
| 6 peeling T2 | `cert_peelmv_T2` | [−T, 0] × [0, T] × [−T, 0] | 32,135 |
| 6 peeling T4 | `cert_peelmv_T4` | [0, T]³ | 24,420 |
| 6 peeling T5 | `cert_peelmv_T5` | [−T, 0]³ | 21,104 |
| total | | | 97,971 |

(T = 1.0472 > π/3. Every needed configuration lies inside these domains: for instance γ₀, γ₆ < 1.33, below the
floating-point endpoint math.pi/2 (which is 6·10⁻¹⁷ below π/2), c ≥ 0.96382 > 0.9638, and sides ≥ 0.20868 > 0.2086.
The search certified the envelope boxes with a safety margin, bound < log K − 0.01; the verifiers check the
inequality the proof needs, bound < log K.)

The boxes were found by a branch-and-bound search in floating-point interval arithmetic with outward rounding
(`code/certify/`). Each box records its kind and, for the envelope lemmas, the witness (α, c). Every box was then
re-checked by two verifiers in Arb ball arithmetic (python-flint), written separately:

- `code/certify/verify_*.py` evaluates the same bounds as the search (natural interval extensions and mean-value
  forms). It localises the arcs independently and allows a box to be split up to 6 times.
- `code/verify_independent/` shares no code with the search. It uses its own closed forms for every distance, its own
  arc localisation (a candidate interval whose complement is proved infeasible by bisection, then adaptive pieces), and
  monotonicity and mean-value bounds. It proves the concavity of φ on B₀ and the monotonicity in c once, on the whole
  regions. It also checks that the boxes of every certificate tile the domain exactly: they must form a
  binary-subdivision tree, with no gaps and no overlaps.

Both verifiers report 0 failures on all 97,971 boxes. The hand constants (Lemmas 1–3), the path identity, Lemma 5 and
the completeness of the case split are checked by `code/checks/`. `reproduce.sh` checks the certificates' SHA-256
sums and runs everything; with `--regenerate` it also reruns the search and verifies the new certificates.

**What is trusted.** The structure results (S1)–(S5) from [CDDHT], Woodall's thrackle theorem, Hopf–Pannwitz,
Reinhardt's perimeter theorem, the Fekete/Schur discriminant maximum, the correctness of Arb (FLINT) and of
python-flint, and the Python interpreter. The proof has not been formalised in a proof assistant.

## 10. How this was made

Jon Radoff directed an AI agent pipeline that produced the argument, the code and this note. Claude Code (Anthropic)
adapted coleski's Hadamard argument for n = 6 [C] to prove Lemma 2, found the decomposition of §8 (the path identity,
Lemma 7 and Lemma 8), assembled the argument, wrote the search and the first verifier, and ran the computations. A
separate Claude Code instance audited the work, wrote the second verifier (`code/verify_independent/`) and drafted this
note. OpenAI's Codex and Google's Gemini proposed candidate lemmas, of which the proof uses five: Lemma 3 and the
envelope of §6 (Lemma 4), which both proposed, and Lemma 1 (Gemini's rounded constants 0.964 and 0.209 were slightly too
large and are corrected here), the leaf peeling of §7, and the structure that convex position forces (in §8 a diameter
path is the star {7/3}, with Σγⱼ = π; in §7 each tree has one sign octant, Lemma 5), which Gemini proposed. Later, after
the proof was complete, Codex and Gemini reviewed the argument and the code as blind adversarial referees. Jon Radoff is
responsible for the result. Please report errors as issues on the repository.

## References

- [CDDHT] S. Cambie, A. Decadt, Y. Dong, T. Hu, Q. Tang, *On the maximum product of distances of diameter 2 point
  sets*, arXiv:2603.07088 (2026).
- [C] coleski, *A Lean-verified proof of the six-point case of Erdős #1045*, GitHub repository coleski/erdos1045-n6
  (2026).
- [Ca] S. Cambie, post of 3 October 2025 in the discussion thread of Erdős Problem #1045,
  https://www.erdosproblems.com/forum/thread/1045.
- [DP] L. Danzer, Ch. Pommerenke, *Über die Diskriminante von Mengen gegebenen Durchmessers*, Monatsh. Math. 71 (1967),
  100–113, doi:10.1007/BF01298463.
- [Datta] B. Datta, *A discrete isoperimetric problem*, Geom. Dedicata 64 (1997), 55–68.
- [E] T. F. Bloom, *Erdős Problem #1045*, https://www.erdosproblems.com/1045.
- [EHP] P. Erdős, F. Herzog, G. Piranian, *Metric properties of polynomials*, J. Analyse Math. 6 (1958), 125–148.
- [Er] Efe Eren, *The regular polygon maximises the product of distances of n points of given diameter for odd
  n ≤ 15*, preprint, Zenodo (28 October 2026), doi:10.5281/zenodo.23730135.
- [He] Z. He, *Quadratic local maximality of the regular odd polygon for the fixed-diameter distance product*, preprint,
  Zenodo (3 December 2026), doi:10.5281/zenodo.24797805.
- [HP] H. Hopf, E. Pannwitz, Aufgabe 167, Jahresber. Deutsch. Math.-Verein. 43 (1934), 114.
- [Hu] B. Hu, *Eventual maximizers of the planar distance product*, manuscript (revised 22 September 2026) and Lean
  development, GitHub repository Rogerhu12/Erdos1045; proof claim on erdosproblems.com, 23 September 2026.
- [HT] T. Hu, Q. Tang, *Counterexamples for Problem #1045*, note, version 1.0 (3 October 2025), GitHub repository
  QuanyuTang/counterexamples-problem-1045.
- [IL] Z. Ibragimov, T. Le, *The n-diameter of planar sets of constant width*, Involve 5 (2012), no. 3, 327–338,
  doi:10.2140/involve.2012.5.327.
- [Li1] D. Z. Liu, *Exact values and uniqueness for the Erdős–Herzog–Piranian distance product at n = 6, 7, 8 and 9*,
  preprint, Zenodo, version 1 (10 October 2026), doi:10.5281/zenodo.23288140; version 2 (17 October 2026),
  doi:10.5281/zenodo.23433568.
- [Li2] D. Z. Liu, *Strict local maxima of the Erdős–Herzog–Piranian distance product: the regular polygons and the
  Danzer–Pommerenke configurations*, preprint, Zenodo (11 October 2026), doi:10.5281/zenodo.23290303.
- [Po] Ch. Pommerenke, *On metric properties of complex polynomials*, Michigan Math. J. 8 (1961), 97–115.
- [Pr] T. Přibil, *The regular 17-gon maximises the product of distances of 17 points of diameter 2: a computer-assisted
  proof conditional on Efe Eren's window reduction*, preprint, Zenodo (29 November 2026), doi:10.5281/zenodo.24664002.
- [R] K. Reinhardt, *Extremale Polygone gegebenen Durchmessers*, Jahresber. Deutsch. Math.-Verein. 31 (1922), 251–270.
- [S] I. Schur, *Über die Verteilung der Wurzeln bei gewissen algebraischen Gleichungen mit ganzzahligen
  Koeffizienten*, Math. Z. 1 (1918), 377–402; T. J. Stieltjes, Sur quelques théorèmes d'algèbre, C. R. Acad. Sci.
  Paris 100 (1885).
- [So] N. Sothanaphan, *An improved lower bound to Erdős' problem concerning products of distances for fixed
  diameter*, arXiv:2512.14251 (2025).
- [W] D. R. Woodall, *Thrackles and deadlock*, in: Combinatorial Mathematics and its Applications (D. J. A. Welsh,
  ed.), Academic Press (1971), 335–347.
- Arb: F. Johansson, *Arb: efficient arbitrary-precision midpoint-radius interval arithmetic*, IEEE Trans. Comput. 66
  (2017), 1281–1292; now part of FLINT.
