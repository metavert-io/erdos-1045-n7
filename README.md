# Erdős Problem #1045 for seven points

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24693810.svg)](https://doi.org/10.5281/zenodo.24693810)

**Claim.** For any seven points z₁, …, z₇ in the plane with |zᵢ − zⱼ| ≤ 2 for all i, j,

  ∏_{i≠j} |zᵢ − zⱼ| ≤ 7⁷ sec⁴²(π/14) ≈ 2.392 × 10⁶,

with equality only for the vertices of a regular heptagon of diameter 2.

This is the case n = 7 of [Erdős Problem #1045](https://www.erdosproblems.com/1045), a problem of Erdős, Herzog and
Piranian (1958): "What is the maximum of ∏_{i≠j}|zᵢ − zⱼ| over n points with all distances at most 2? Is it attained by
the regular polygon?" For every even n ≥ 4 the answer to the second question is no. Danzer and Pommerenke proved this in
1967, and it was found again in 2025 by Hu and Tang (n = 4, 6) and by Cambie (all even n ≥ 4), whom the problem page
credits. For odd n it was known for n ≤ 5 (n = 5: Ibragimov and Le, 2012; Cambie–Decadt–Dong–Hu–Tang, 2026) and claimed for all odd n ≥ 2^(10^8)
(Boyang Hu, 2026). In October 2026, before this repository's first release, Dylan Z. Liu proved it for n = 7 and 9, and
Efe Eren for every odd n ≤ 15 (see [Prior work](#prior-work)). The proof here is an independent confirmation of the case
n = 7.

Status: a computer-assisted proof. It has **not** been refereed and has **not** been formalised in a proof assistant.
The full argument is in [`note/erdos1045-n7.md`](note/erdos1045-n7.md).

## Prior work

The case n = 7 was settled before this repository was first released on 30 November 2026:

* **Dylan Z. Liu**, *Exact values and uniqueness for the Erdős–Herzog–Piranian distance product at n = 6, 7, 8 and
  9*, preprint, Zenodo, deposited 10 October 2026 ([10.5281/zenodo.23288140](https://doi.org/10.5281/zenodo.23288140))
  and revised 17 October 2026 ([10.5281/zenodo.23433568](https://doi.org/10.5281/zenodo.23433568)). It proves that for
  n = 7 the maximum of ∏_{i≠j}|zᵢ − zⱼ|/7⁷ is cos(π/14)⁻⁴², attained only by the regular heptagon. The proof is
  computer-assisted (certified branch-and-bound over strata indexed by spanning trees of the diameter graph), and the
  preprint also settles n = 6, 8 and 9.
* **Efe Eren**, *The regular polygon maximises the product of distances of n points of given diameter for odd
  n ≤ 15*, preprint, Zenodo, 28 October 2026 ([10.5281/zenodo.23730135](https://doi.org/10.5281/zenodo.23730135)). It
  proves that the regular n-gon is the unique maximiser for every odd n ≤ 15, with a proof by hand for n = 7. It cites
  Liu's preprints and says that its proofs are independent of them and use different methods.

Earlier, Ibragimov and Le (Involve 5, 2012) proved the case n = 7 under an additional inequality on the products of the
sides, as summarised in §1.1 of Liu's preprint.

We learned of Liu's and Efe Eren's preprints on 8 December 2026. The proof in this repository was found without
knowledge of them, so it confirms the case n = 7 independently; it is not a new result. Its overall route differs from
both (a case split over the 18 possible diameter graphs, hand bounds, and interval certificates in two and three
variables), but it shares ideas with each: like Liu's proof it splits into cases by the diameter graph (Liu by its
spanning trees) and certifies the cases by interval branch-and-bound, and like Efe Eren's proof for n = 7 its main step
sums a tangent-plane inequality, with Reinhardt's perimeter theorem.

Related work on the same problem: Liu ([10.5281/zenodo.23290303](https://doi.org/10.5281/zenodo.23290303), 11 October
2026) proves that the regular n-gon is a nondegenerate strict local maximiser for every odd n, as does Theorem C of
Efe Eren's preprint. Zixuan He ([10.5281/zenodo.24797805](https://doi.org/10.5281/zenodo.24797805), 3 December 2026)
proves a quadratic local-maximality estimate for every odd n ≥ 5. Teodor Přibil
([10.5281/zenodo.24664002](https://doi.org/10.5281/zenodo.24664002), 29 November 2026) gives a computer-assisted proof
for n = 17 that is conditional on results of Efe Eren's preprint.

## The proof in six lines

1. *Structure* (Cambie et al.): a maximiser is in convex position, and its diameter graph is connected and is a
   caterpillar or an odd cycle with pendant vertices. That leaves 18 graphs.
2. *Triangle:* a Hadamard bound gives log Δ ≤ 13.83 < 14.688 = log of the heptagon's value.
3. *A vertex of degree ≥ 5:* chords on an arc of angle π/3 and Schur's discriminant bound give log Δ ≤ 14.164.
4. *A vertex of degree 4, and the trees T1, T2, T4, T5:* weighted 2×2 Hadamard bounds on three-parameter families,
   certified by interval branch-and-bound.
5. *A Hamiltonian diameter path (this includes the heptagon):* log Δ splits into terms that each depend on two
   neighbouring angles of the star {7/3}. A two-variable tangent-plane inequality and a three-variable end lemma
   (with constants from Reinhardt's perimeter theorem) finish the case.
6. *Certificates:* 97,971 boxes in 2–3 dimensions. Each box is checked in Arb ball arithmetic by two separately
   written verifiers, and an exact check confirms that the boxes tile each domain.

## Reproducing

Requirements: Python ≥ 3.10 with python-flint (tested 0.9.0), NumPy, SciPy and NetworkX. Without `PYTHON`, the script
creates a virtual environment in `.venv-repro` and installs these.

```
./reproduce.sh                 # verification only (about 5 minutes on a 2026 desktop)
./reproduce.sh --regenerate    # also reruns the certificate search, then verifies the new certificates
PYTHON=/path/to/python JOBS=8 ./reproduce.sh
```

The script does the following:
1. checks the SHA-256 sums of the certificates (`certificates/SHA256SUMS`, compressed and uncompressed);
2. runs both verifiers on every box and the exact tiling checks;
3. runs the checks of the hand steps.

It ends with `REPRODUCTION OK`, and its exit status is non-zero if any check fails. Every process runs under `nice`.

## What is trusted

* The structure results of Cambie–Decadt–Dong–Hu–Tang (arXiv:2603.07088, §2): every point has a diametral partner,
  convex position, a connected diameter graph, pairwise intersecting diameters (after Datta), and no even cycle.
* Woodall's theorem on straight-line thrackles (1971) and Hopf–Pannwitz (1934).
* Reinhardt's perimeter theorem for polygons of given diameter (1922, Satz 2).
* The maximum of the discriminant on [−1, 1] (Stieltjes, Schur).
* Arb/FLINT ball arithmetic, through python-flint, and the Python interpreter.

## Layout

| folder | what |
|---|---|
| `note/` | the mathematical note (Markdown) |
| `certificates/` | the seven certificates (gzipped JSON) and their SHA-256 sums |
| `code/certify/` | the search that produced the certificates (floating-point intervals with outward rounding) and a first Arb verifier (`verify_*.py`) |
| `code/verify_independent/` | a second Arb verifier, written separately: own formulas, own arc localisation, exact tiling check |
| `code/checks/` | the hand steps in Arb (Reinhardt constants, Hadamard, Schur), the path identity, the sign patterns and the case split |
| `reproduce.sh` | runs everything |

## Other prior work and credit

* Erdős, Herzog and Piranian (J. Analyse Math. 6, 1958): the problem. Pommerenke (Michigan Math. J. 8, 1961):
  Δ ≤ 2^(O(n)) nⁿ.
* Danzer and Pommerenke (Monatsh. Math. 71, 1967): the maximum for n ≤ 4, and the regular polygon is not optimal for
  any even n ≥ 4.
* Ibragimov and Le (Involve 5, 2012), as summarised in §1.1 of Liu's preprint: the case n = 5, and the case
  n = 7 under an additional inequality on the products of the sides.
* Hu and Tang (note, 3 October 2025): counterexamples for n = 4, 6. Cambie (forum post, 3 October 2025): the regular
  polygon is not optimal for any even n ≥ 4. Both appeared in the problem's forum thread without reference to
  Danzer–Pommerenke, and the problem page credits them.
* Sothanaphan (arXiv:2512.14251): the first constant-factor lower bound for even n, lim inf Δ_max/nⁿ > 1.037.
* Cambie, Decadt, Dong, Hu and Tang (arXiv:2603.07088): n ≤ 5, the structure results used here, larger even-n lower
  bounds (≈ 1.268, and ≈ 1.304 for 6 | n), and the conjecture that the regular polygon is optimal for odd n.
* coleski (2026): a proof of n = 6, presented as Lean-verified, at the configuration Tang had conjectured; its
  Hadamard argument for diameter triangles is adapted here.
* Boyang Hu (2026): a claimed proof for all odd n ≥ 2^(10^8) (and all even n ≥ 2^(10^120)), with a Lean development.
* Dylan Z. Liu, Efe Eren, Zixuan He and Teodor Přibil (Zenodo, October to December 2026): see
  [Prior work](#prior-work) above.
* The Plasma record of the problem.

References are in the note.

## How this was made

Jon Radoff directed an AI agent pipeline that produced the argument, the code and the note. Claude Code (Anthropic)
adapted coleski's Hadamard argument for diameter triangles to n = 7, found the decomposition of the path family into
local terms (with its tangent-plane inequality and end lemma), assembled the argument, wrote the certificate search and
the first verifier, and ran the computations. A separate Claude Code instance audited the work, wrote the second
verifier, which shares no code with the search, and drafted the note. OpenAI's Codex and Google's Gemini proposed
candidate lemmas, of which the proof uses five: the bound for a vertex of degree ≥ 5 and the degree-4 envelope, which
both proposed, and the Reinhardt stability bounds (with corrected constants), leaf peeling and the structure that convex
position forces (a diameter path is the star {7/3}, with angles summing to π, and the trees T1, T2, T4 and T5 each have
one sign octant), which Gemini proposed. Later, after the proof was complete, Codex and Gemini reviewed the argument and
code as blind adversarial referees. Jon Radoff is responsible for the result. Please report errors as issues on this
repository.

## How to cite

Jon Radoff, *Erdős Problem #1045 for seven points: a computer-assisted proof*, v1.0.2 (2026), Zenodo,
doi:[10.5281/zenodo.24693810](https://doi.org/10.5281/zenodo.24693810) (all versions; v1.0.0:
[10.5281/zenodo.24693811](https://doi.org/10.5281/zenodo.24693811); v1.0.1:
[10.5281/zenodo.24989459](https://doi.org/10.5281/zenodo.24989459)). See also `CITATION.cff`. The case n = 7 was proved
earlier by Dylan Z. Liu and by Efe Eren; please cite their preprints as well (see [Prior work](#prior-work)).

## Licences

Code and data (including the certificates) are under the MIT License, © 2026 Metavert LLC (`LICENSE`). The note is © 2026 Jon Radoff under CC BY 4.0 (`LICENSE-note.md`).

## Citation

Jon Radoff, *The regular heptagon maximises the distance product at diameter 2: Erdős Problem #1045 for n = 7*,
2026. Code and data: DOI [10.5281/zenodo.24693810](https://doi.org/10.5281/zenodo.24693810) (all versions).
