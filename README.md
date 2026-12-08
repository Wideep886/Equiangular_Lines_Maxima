# Extremal equiangular lines in fixed dimension and at a prescribed angle

Valjakas Djaljapayan, Zhen-Qi Liao, and Wei-Hsuan Yu

Department of Mathematics, National Central University

[v2 manuscript](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf) · [Theoretical supplement](paper/companions/EQL_2_supplement.pdf) · [Run the checks](verification/) · [v1 archive](#version-1)

This repository contains the v2 manuscript and its verification materials. The [arXiv v1](https://arxiv.org/abs/2611.34855v1) manuscript and its original verification materials are archived below.

## Results in v2

- **Maxima in dimensions 18–20.** The manuscript gives $N(18)=57$, $N(19)=72$, and $N(20)=90$ through common marked-lattice reductions and dimension-specific bounds. Every 57-line system in dimension 18 has full span and cosine $1/5$. The values were announced in [arXiv v1](https://arxiv.org/abs/2611.34855v1).
- **Classification of ninety-line systems.** The manuscript gives 24,577 isometry classes: 24,576 hyperoval classes from $\mathrm{PG}(2,4)$ with generated-lattice minimum four and one Leech class with minimum five. It also counts 172,141,200 ninety-line sections of the fixed 276-line system and identifies their containing sections and ternary annihilators.
- **Lattice minimum shells.** The maxima in dimensions 16, 19 and 20 are 40, 72 and 90. The value in dimension 16 refutes Martinet’s prediction of 38, and the symplectic construction extends to every odd prime. In dimension 18 the manuscript proves $56\le N_{\min}(18)\le57$ and gives short-vector obstructions for [specific equality cases](verification/companions.md#lattice-minima).
- **Prescribed cosines.** The manuscript gives the eventual maximum at every rational cosine. For even $q\ge6$, $N_{1/q}(d)=d+1$ exactly when $d\ge q$ and $d\equiv q\pmod4$. At $1/4$ it gives $N_{1/4}(d)=d$ for $d\ge129$. It counts the exceptional cosines in the open Hoffman interval and proves an eventual formula for quadratic parameters just beyond its endpoint.
- **Prescribed number fields.** Among fields of degree at least two, those admitting a primitive cosine of positive excess in the nonintegral spectral branch are exactly the totally real fields that embed in $\mathbb Q_2$. The construction realizes eventual excess on either chosen even residue class modulo four. A cubic example shows that requiring regular graph components can restrict the attaining dimensions further. Appendix A treats the two-distance analogue for odd primes.

The authors collaborated with OpenAI’s GPT-6, as described in the manuscript’s AI use declaration.

## Verification guide

The table links the manuscript in [paper/](paper/) to the checks in [verification/](verification/). The [proof and input inventory](verification/companions.md) explains the scope of the proofs and computations described in [§10](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=40).

| Paper | What to check | Where to start |
| --- | --- | --- |
| [§2 · Theorem 2.11](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=7) | Root-system case proofs, five ternary and seventeen octacode markings with endpoint counts, and the local terminal ranks | [Supplement and case inventory](verification/companions.md#marked-niemeier-sections) · [Shell checker](verification/check_marked_shell_ledger.py) · [Endpoint ledger](verification/expected/marked_shell_ledger.csv) · [Local rank checker](verification/check_companion_local_ranks.py) |
| [§3 · Proposition 3.2](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=9) | Reconstruct the 57 lines, verify rank 18 and cosine $1/5$, and check the lattice minimum of this construction | [Construction checker](verification/dimension-18/check_centered_witness.py) · [Output](verification/dimension-18/expected.txt) |
| [§4 · Proposition 4.5](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=11) | Check the Golay designs, cell capacities, and target-73 inequalities in the binary branch. Regenerate Asche’s 72 lines separately | [Binary checker](verification/check_binary19_bounds.py) · [Output](verification/expected/binary19_bounds.txt) · [Asche replay](verification/README.md#archived-replays) |
| [§5 · Theorem 5.1](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=12) | Replay the 1,885 scalar profiles and 37 small-model alternatives, the binary Golay checks, and the Leech incidence calculation | [Dimension 20 checker](arxiv_v1/dimension-20/reproduction/audit/referee/replay.py) · [Expected transcripts](arxiv_v1/dimension-20/reproduction/audit/referee/expected/) |
| [§5 · Lemma 5.5](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=16), [Proposition 5.6](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=17) | Enumerate $2^{23}$ evaluation words, check minimum-weight lifts, and verify the nested Leech sections | [Evaluation code checker](verification/check_leech_evaluation_code.py) · [Output](verification/expected/leech_evaluation_code.txt) · [Section checker](arxiv_v1/combined-reproduction/check_leech_sections.py) |
| [§6.1 · Theorem 6.1](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=18) | Enumerate all 720 affine actions and reproduce the count of 24,576 hyperoval classes | [Orbit checker](verification/check_hyperoval_orbits.py) · [Output](verification/expected/hyperoval_orbits.txt) |
| [§§6.2–6.4](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=20) | Check the small-host slices, the 15,400 Higman–Sims block pairs at one minimum word, and the ternary Gram matrix | [Slice checker](verification/check_extremizer_slices.py) · [Evaluation code and design checker](verification/check_leech_evaluation_code.py) · [Design output](verification/expected/leech_evaluation_code.txt) |
| [§6.5 · Theorem 6.12](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=25) | Trace the minimum-shell bounds and check squared-norm-four membership in six specified nonad subroot sections | [Minimum-shell proof inventory](verification/companions.md#lattice-minima) · [Nonad checker](verification/check_nonad57_membership.py) · [Output](verification/expected/nonad57_membership.txt) |
| [§6.6 · Proposition 6.13](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=26) | Check the 28 graph records for the stated spectrum, the 26 short-vector certificates, and the two complete minimum-shell enumerations | [Lattice checker](verification/verify_srg40_lattices.py) · [Input and instructions](verification/README.md#dimension-16-lattice-certificates) · [Output](verification/expected/srg40_lattices.txt) |
| [§6.6 · Tight-subframe obstruction](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=26) | Replay the 227 tight cores and verify square-four integer combinations for all 15,120 compatible triples at the exceptional core | [Catalogue checker](verification/check_tight_core_catalogue.py) · [Input and instructions](verification/README.md#tight-subframe-catalogue) · [Output](verification/expected/tight_core_catalogue.txt) |
| [§7.3](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=30), [§7.4 · Theorem 7.5](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=31) | Check the six core graphs, all 545 admissible orders through 2,183 at cosine $1/6$, and the local witnesses at $1/4$ | [Rational cosine checker](verification/check_rational_cosines.py) · [Output](verification/expected/rational_cosines.txt) |
| [§8 · Open Hoffman interval](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=33) | Verify the switching-classification input for the open interval count | [Proof and inputs](verification/companions.md#prescribed-angles) · [Catalogue checker](verification/check_path_classification_inputs.py) · [Output](verification/expected/path_classification_inputs.txt) |
| [§8.2 · Quadratic parameters](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=35) | Check the conjugate bound and quadratic polynomial cases near the Hoffman endpoint | [Supplement §11](paper/companions/EQL_2_supplement.pdf#page=20) |
| [§9.4](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=39) and [Appendix A](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf#page=41) | Check the quadratic interpolation and cubic resolvent identities, including the order restrictions for regular-component realizations | [Number-field checker](verification/check_number_field_examples.py) · [Output](verification/expected/number_field_examples.txt) · [Supplement §12](paper/companions/EQL_2_supplement.pdf#page=21) · [Cubic checker](verification/check_cubic_regular_components.py) · [Output](verification/expected/cubic_regular_components.txt) |

## Version 1

[arXiv:2611.34855v1](https://arxiv.org/abs/2611.34855v1) · [Archived manuscript PDF](arxiv_v1/paper/2611.34855v1.pdf) · [Original README](arxiv_v1/README.md) · [Original repository tree](https://github.com/Wideep886/Equiangular_Lines_Maxima/tree/9277bb18595757c7383cacf313936b57060ef834)

[Dimension 18](arxiv_v1/dimension-18/) · [Dimension 19](arxiv_v1/dimension-19/) · [Dimension 20](arxiv_v1/dimension-20/) · [Combined replay](arxiv_v1/combined-reproduction/)

The [arxiv_v1/](arxiv_v1/) archive preserves the three individual manuscripts, their verification files, the combined replay, and the published v1 PDF. Run commands from the archived guides inside `arxiv_v1/`. Commit-specific links printed in the combined v1 paper continue to point to their original revisions. For older individual PDFs that use paths such as `main/dimension-18/`, use the archived dimension links above or the original repository tree.

## Citation and permissions

For v2, cite Valjakas Djaljapayan, Zhen-Qi Liao, and Wei-Hsuan Yu, *Extremal equiangular lines in fixed dimension and at a prescribed angle*, version 2, 8 December 2026. [v2 manuscript](paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf)

The [arXiv v1 record](https://arxiv.org/abs/2611.34855v1) gives the combined v1 citation. The [archived BibTeX entries](arxiv_v1/citation.bib) cover the individual v1 manuscripts.

The archived combined v1 PDF is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), as indicated on its [arXiv record](https://arxiv.org/abs/2611.34855v1). For other manuscripts and verification materials, follow their applicable terms and preserve the attribution given in the source guides.

The archived dimension-18 checkpoint includes a graph6 copy of the 28 strongly regular graphs with parameters $(40,12,2,4)$ classified by Edward Spence. Brendan McKay distributes the graph6 file and states the applicable data terms on his catalogue page. [Graph data](https://users.cecs.anu.edu.au/~bdm/data/sr401224.g6) · [Catalogue data terms](https://users.cecs.anu.edu.au/~bdm/data/)
