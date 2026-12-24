# Rates for random lonely runners

Author: Vico Bonfioli (GitHub: ElVec1o). Version 1.0.0 (2026-12-24). Not peer reviewed; no human expert has read this paper.
Licence: code Apache-2.0, paper and text CC-BY-4.0 (see `LICENSE.md`).
Version DOI (1.0.0): 10.5281/zenodo.25606018; concept DOI (all versions): 10.5281/zenodo.25606017.

## What this is

A paper of 13 pages, `paper/paper.pdf` (source `paper/paper.tex`), with the Rust programs and result tables of its numerical section in `code/`.
It touches the Lonely Runner Conjecture only through quantities of the kind ML(V) for random speed sets V; it does not prove the conjecture,
and nothing here bears on its truth.

## Abstract

For a finite set V of positive integers let ML(V) = max_t min_{v in V} ||tv||, where ||x|| is the distance from x to the nearest integer. Let V be a uniformly random n-element subset of {1,...,N}, n fixed. Czerwinski showed that ML(V) -> 1/2 in probability. We give rates. For 1 <= c <= n-1 and delta in (1/(c+2), 1/(c+1)) we show that P(ML(V) < delta) has exact order N^{-c}, and that N^c P(ML(V) < delta) converges, for every delta not in E_c, to a finite sum of lattice densities of rational subspaces. Here E_c is the set of values of ML on proper closed subtori of codimension c; the set E_c cap (0, delta_0] is finite for every delta_0 < 1/(c+1), but E_c itself is infinite and accumulates at 1/(c+1) (for c = 1, E_1 cap (1/3, 1/2) = {(L-1)/(2L) : L >= 5 odd}). It is explicit only for c = 1; for c >= 2 we do not compute it. The proof assumes the Lonely Runner Conjecture for at most c speeds, so it is unconditional for c <= 6, that is, for c <= min(6, n-1): for delta in (1/(min(n,7)+1), 1/2) off the points 1/j, 3 <= j <= min(n,7). For c = 1 the limit is explicit; for example it is n^2(n-1)/4 on (1/3, 2/5). At the boundary points we show P(ML(V) < 1/3) is of order N^{-1} for n >= 3, with N P -> 9/8 for n = 3, and P(ML(V) < 1/4) is of order N^{-2} for n >= 4. For the integer distance graph with n >= 3 random distances the probability of chromatic number at least 4 has order 1/N. Finally E[1/2 - ML(V)] is of order N^{-1/(n-1)} for n >= 3, with tail P(1/2 - ML(V) > s) <= C_n s^{-(n-1)}/N, and the same holds for the covering radius of the associated orbit. The reduction of codimension follows from a lemma of Giri and Kravitz, and the bounds for c = 1 are implicit in earlier work, as explained below; the contribution is the quantitative assembly of these ingredients. The paper has not been peer reviewed; its proofs were produced by AI and are not machine-checked.

(The abstract above is the plain-text rendering of the abstract of `paper/paper.tex`.)

## What is proved (on paper; the proofs are AI-produced and not machine-checked)

Dependence on the Lonely Runner Conjecture (LRC) for fewer speeds, as stated in the paper; LRC(s) is the assertion for s speeds:

- Staircase theorem (exact order N^{-c} of P(ML(V) < delta) for delta in (1/(c+2), 1/(c+1)); finiteness of E_c below 1/(c+1); convergence of N^c P to Lambda_c off E_c): assumes LRC(s) for s <= c. Unconditional for c <= 6 (Barajas-Serra), with c <= n-1.
- Constants theorem: (a) the formula for Lambda_1 as a sum of densities, (b) Lambda_1(n, delta) = n^2(n-1)/4 on (1/3, 2/5) and the stated values on (2/5, 3/7) for n = 2, 3, (c) Lambda_1(n, 1/2 - s) of order s^{-(n-1)}: unconditional. (d) the formula for Lambda_{n-1}(n, delta) as a finite sum over primitive n-subsets: assumes LRC(s) for s <= n-1.
- Corners 1/3 and 1/4: (a) the order 1/N at 1/3 for n >= 3 and the limit 9/8 for n = 3 are unconditional; (b) the order N^{-2} at 1/4 for n >= 4 and liminf >= 4 for n = 4 use LRC(2) (classical).
- Distance-graph corollary: order 1/N for chromatic number at least 4 (n >= 3) and the limit 9/(8N) for n = 3 are unconditional; the bounds for chromatic number at least k+1 come from the staircase theorem.
- Deterministic sandwich theorem and typical-gap theorem (tail bound, expectations of order N^{-1/(n-1)}, fixed-s limit): unconditional.
- A co-rank lemma (a proper subtorus of codimension e has ML at least 1/(e+2), given LRC for at most e+1 speeds). The paper credits it to Lemma 3.3 of Giri and Kravitz and gives a different, lattice-theoretic proof for completeness.

E_c is the set of values of ML on proper closed subtori of codimension c. It is infinite and accumulates at 1/(c+1); it is explicit only for c = 1.

## What is computed (not proved)

Rust programs (single files, no external crates) in `code/`: `testsa.rs` (Monte Carlo runs and exact enumerations for the constants, corners, gap statistics and a tested family), `rr2.rs` (an independent exact integer and rational recomputation made by the second referee pass) and `ml_standard.rs` (the exact ML routine). Results are in `code/results_testsa/` and `code/results_rr2/`; `code/README.md` gives the commands and says which table or statement each file supports. The numerical section of the paper reports exact counts for n = 3, 4, a list of 36 primitive triples with ML < 8/25 and largest entry at most 400, a refuted conjecture on an arithmetic-progression family, and the places where the numerics deviate from the prediction (n = 4, delta = 0.30; n = 4, delta = 1/3; n = 3, delta = 0.30).

## What is conjectured or open

A convergence in law of the rescaled gap (a conjecture in the paper); the observation that {1,2,3} is the only primitive triple with ML < 2/7 (computed up to largest entry 400, not proved); and the open problems of the paper's last section (uniform lower tail; the constants Lambda_c for 2 <= c < n-1; exact corner constants; the limit law; formalisation) and its question on P(ML(V) < 1/j) for j >= 5.

## Limitations

- Not peer reviewed; no human expert has read the paper.
- The proofs, code and text were produced by Anthropic's Claude models under the direction of the author, Vico Bonfioli, who takes responsibility for the contents. No AI system is an author.
- The proofs are not machine-checked and nothing is formalised in Lean.
- Three AI referee passes were made, all of the same model family as the authoring models, so they are not independent in the sense of a human referee.
- The bibliographic data were checked only in part; some page ranges, volumes and theorem numbers are taken from secondary sources, and several cited sources were not opened (listed in the related-work subsection of the paper).
- No priority is claimed. The paper states that the ingredients are known and that it offers their quantitative assembly.

## Related work credited in the paper

Czerwinski, "Random runners are very lonely" (convergence of ML to 1/2 in probability, and the colouring bound); Giri and Kravitz (Lemma 3.3, the co-rank lemma, and the spectrum results); Kravitz (barely lonely and very lonely runners); Beck and Everett (lonely runner relations); Alon (random Cayley graphs) and Tung (sparse random Cayley graphs); Aliev and Henk, Aliev, Henk and Hinrichs (Frobenius numbers) and Marklof (their limit law); Barajas and Serra (the case of seven runners) and Rosenfeld (eight runners); Bohman, Holzman and Kleitman; Henze and Malikiosis; Perarnau and Serra; Jain and Kravitz; Malikiosis, Santos and Schymura. Full references are in the paper.

## Structure

- `paper/paper.tex`, `paper/paper.pdf`: the paper (13 pages; recompiled with latexmk from the shipped source, no warnings, no overfull or underfull boxes, no undefined references).
- `code/`: Rust sources, result tables and `code/README.md`.
- `CHANGES.txt`, `SHA256SUMS`, `CITATION.cff`, `.zenodo.json`, `LICENSE.md`.
