# Theoretical support and proof inputs

The [consolidated theoretical supplement](../paper/companions/EQL_2_supplement.pdf) accompanies the [v2 manuscript](../paper/Extremal_equiangular_lines_in_fixed_dimension_and_at_a_prescribed_angle_v2.pdf). It includes the supporting arguments and the relevant case-proof pages from the 29 November 2026 theoretical companion. The appended pages retain their original equation numbers, labels, references and printed page numbers. The PDF outline links directly to each retained appendix.

## Marked Niemeier sections

For Theorem 2.11 and the nonbinary parts of §§3–4, use the supplemental arguments and retained Appendices A–L. Appendices M–N cover the binary Golay inputs and the Leech evaluation lattice.

- The supplement gives the shared coordinate convention, normalized frame identity and replacement proofs of B.4 and B.13. Its strict capacity proofs for [B.36](../paper/companions/EQL_2_supplement.pdf#page=5) and [B.39](../paper/companions/EQL_2_supplement.pdf#page=8) exclude 57 axes in those two marked octacode models by local rank and compatibility arguments.
- The [marked-shell ledger](expected/marked_shell_ledger.csv) maps the five $A_2^{12}$ and seventeen $A_3^8$ cases with an $A_2$ mark to the archive and gives their signed endpoint counts. [Shell checker](check_marked_shell_ledger.py)
- The [local rank checker](check_companion_local_ranks.py) uses the pairing condition alone. The [marked-section replay](replay_companion_cases.py) checks the archived types 8 and 10 under the v1 common-height hypothesis. The unrestricted binary necessary-condition test leaves candidate planes, so that replay supplies a separate check with the v1 hypothesis.
- The [v1 dimension-19 replay](../arxiv_v1/dimension-19/reproduction/) supplies a separate finite proof route for excluding 73 lines. Its seven analytic $A_2^{12}$ cases use the v1 ternary argument. The v1 [dimension-18 replay](../arxiv_v1/dimension-18/reproduction/) proves the terminal bounds used in the v1 manuscript.

For the unrestricted maxima the complete archived replays supply a separate route from the marked-case presentation. The endpoint ledger verifies the covered signed counts, and the case proofs supply the rank and compatibility reductions.

## Dimension twenty and the ninety-line classification

The supplement gives the finite inputs and the scope of the equality calculations. The [archived dimension-20 replay](../arxiv_v1/dimension-20/reproduction/audit/referee/replay.py) covers the scalar profiles, small rooted models, binary Golay design and Leech incidence calculation. The [slice checker](check_extremizer_slices.py) reconstructs the 24 and 13 small-model equality alternatives. The [evaluation code checker](check_leech_evaluation_code.py) checks all $2^{23}$ words and the minimum lifts and computes the design and ternary Gram data at one anchor. The [hyperoval checker](check_hyperoval_orbits.py) evaluates all 720 affine actions. The proofs of the equivalences and transitivity arguments are in the main manuscript.

## Lattice minima

- Theorem 6.12 gives $56\le N_{\min}(18)\le57$. To settle the endpoint by the short-vector method, the integer span of every 57-line system would need to contain a vector of squared norm four. The supplement proves the lower bound on the norm and gives such vectors for the $A_9^2D_6$ equality case, the $A_2^{12}$ nonad model and the $A_5^4D_4$ three-triality model $R_b$. The [nonad checker](check_nonad57_membership.py) certifies every maximum selection in the six subroot sections in the nonad reduction. The other possible equality shapes, including $H_r,H_u$ and the additional $A_5^4D_4$ cases, still need arguments.
- The [Proposition 6.13 checker](verify_srg40_lattices.py) verifies the data for the 28 graph records, including the 26 short sums and the two exact minimum-shell enumerations. Its [input instructions](README.md#dimension-16-lattice-certificates) identify the external graph catalogue.
- The supplement proves the square-four obstruction for a 39-line system containing a 36-line tight frame. A [reconstructed catalogue checker](check_tight_core_catalogue.py) verifies the 227 cores, 7,560 exceptional compatible pairs and 15,120 compatible triples from Spence’s pinned catalogue. Its [input instructions](README.md#tight-subframe-catalogue) identify the source.

## Prescribed angles

- The [rational cosine checker](check_rational_cosines.py) verifies the six cores and all 545 small admissible orders in §7.3 and the three local witnesses at $1/4$.
- Section 8's open-interval count follows from the published switching classification through the coronal calculation in the supplement. The [catalogue checker](check_path_classification_inputs.py) verifies all 63,673 records and the order-28 exception in the [pinned source bundle](https://arxiv.org/src/2603.02469v1). The upstream enumeration was also rerun, with all 24 output catalogues matching byte for byte.
- The supplement supplies the negative eigenvalue estimate used in Proposition 8.2 and [the proof of eventual equality](../paper/companions/EQL_2_supplement.pdf#page=20) for quadratic parameters just above the Hoffman endpoint. Section 8.2 proves the quadratic congruence restriction and the exact finite value at $1/\sqrt{101}$ in dimension 51.
- The general number-field and odd-prime results have their proofs in the main manuscript. The [number-field checker](check_number_field_examples.py) verifies the polynomial and interpolation identities in §9.4 and Appendix A. The [cubic checker](check_cubic_regular_components.py) verifies the resolvent identities and order residues in the supplement's cubic construction.
