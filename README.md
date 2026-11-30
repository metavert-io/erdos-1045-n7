# Erdős Problem #1045 for seven points

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24693811.svg)](https://doi.org/10.5281/zenodo.24693811)

**Claim.** For any seven points z₁, …, z₇ in the plane with |zᵢ − zⱼ| ≤ 2 for all i, j,

  ∏_{i≠j} |zᵢ − zⱼ| ≤ 7⁷ sec⁴²(π/14) ≈ 2.392 × 10⁶,

with equality only for the vertices of a regular heptagon of diameter 2.

This is the case n = 7 of [Erdős Problem #1045](https://www.erdosproblems.com/1045), a problem of Erdős, Herzog and
Piranian (1958): "What is the maximum of ∏_{i≠j}|zᵢ − zⱼ| over n points with all distances at most 2? Is it attained by
the regular polygon?" For every even n ≥ 4 the answer to the second question is no. Danzer and Pommerenke proved this in
1967, and it was found again in 2025 by Hu and Tang (n = 4, 6) and by Cambie (all even n ≥ 4), whom the problem page
credits. For odd n it was known for n ≤ 5 (Cambie–Decadt–Dong–Hu–Tang, 2026) and claimed for all odd n ≥ 2^(10^8)
(Boyang Hu, 2026). n = 7 is the first open odd case.

Status: a computer-assisted proof. It has **not** been refereed and has **not** been formalised in a proof assistant.
The full argument is in [`note/erdos1045-n7.md`](note/erdos1045-n7.md).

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

## Prior work and credit

* Erdős, Herzog and Piranian (J. Analyse Math. 6, 1958): the problem. Pommerenke (Michigan Math. J. 8, 1961):
  Δ ≤ 2^(O(n)) nⁿ.
* Danzer and Pommerenke (Monatsh. Math. 71, 1967): the maximum for n ≤ 4, and the regular polygon is not optimal for
  any even n ≥ 4.
* Hu and Tang (note, 3 October 2025): counterexamples for n = 4, 6. Cambie (forum post, 3 October 2025): the regular
  polygon is not optimal for any even n ≥ 4. Both appeared in the problem's forum thread without reference to
  Danzer–Pommerenke, and the problem page credits them.
* Sothanaphan (arXiv:2512.14251): the first constant-factor lower bound for even n, lim inf Δ_max/nⁿ > 1.037.
* Cambie, Decadt, Dong, Hu and Tang (arXiv:2603.07088): n ≤ 5, the structure results used here, larger even-n lower
  bounds (≈ 1.268, and ≈ 1.304 for 6 | n), and the conjecture that the regular polygon is optimal for odd n.
* coleski (2026): a proof of n = 6, presented as Lean-verified, at the configuration Tang had conjectured; its
  Hadamard argument for diameter triangles is adapted here.
* Boyang Hu (2026): a claimed proof for all odd n ≥ 2^(10^8) (and all even n ≥ 2^(10^120)), with a Lean development.
* The Plasma record of the problem.

References are in the note.

## How this was made

Jon Radoff directed an AI agent pipeline that produced the argument, the code and the note. Claude Code (Anthropic)
did the mathematics and the computations, and a separate agent instance audited them and wrote the second verifier.
OpenAI's Codex and Google's Gemini reviewed the argument and code as blind adversarial referees. Jon Radoff is
responsible for the result. Please report errors as issues on this repository.

## How to cite

Jon Radoff, *Erdős Problem #1045 for seven points: a computer-assisted proof*, v1.0.0 (2026), Zenodo,
doi:[10.5281/zenodo.24693811](https://doi.org/10.5281/zenodo.24693811) (all versions:
[10.5281/zenodo.24693810](https://doi.org/10.5281/zenodo.24693810)). See also `CITATION.cff`.

## Licences

Code and data (including the certificates) are under the MIT License, © 2026 Metavert LLC (`LICENSE`). The note is © 2026 Jon Radoff under CC BY 4.0 (`LICENSE-note.md`).

## Citation

Jon Radoff, *The regular heptagon maximises the distance product at diameter 2: Erdős Problem #1045 for n = 7*,
2026. Code and data: DOI [10.5281/zenodo.24693811](https://doi.org/10.5281/zenodo.24693811).
