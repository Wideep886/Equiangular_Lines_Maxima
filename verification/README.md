# Verification for the v2 review draft

The [repository index](../README.md#verification-guide) maps the draft’s statements to the checks available for local review. The [companion inventory](companions.md) records the scope of those checks and the remaining proof and data dependencies. The [v1 archive](../arxiv_v1/) preserves the materials for the published version.

## Run the v2 checks

Run the following standard-library checks from the repository root with Python 3.10 or newer and assertions enabled. The slice checker reads files in the [dimension-20 archive](../arxiv_v1/dimension-20/reproduction/). The marked-shell and nonad checkers use the [dimension-18 checkpoint](../arxiv_v1/dimension-18/reproduction/EL18_58_Search_Checkpoint.zip). Checks that require external inputs or a compiler are listed below.

~~~sh
unset PYTHONOPTIMIZE
python3 -B verification/dimension-18/check_centered_witness.py
python3 -B verification/check_binary19_bounds.py
python3 -B verification/check_leech_evaluation_code.py
python3 -B verification/check_hyperoval_orbits.py
python3 -B verification/check_extremizer_slices.py
python3 -B verification/check_rational_cosines.py
python3 -B verification/check_number_field_examples.py
python3 -B verification/check_cubic_regular_components.py
python3 -B verification/check_marked_shell_ledger.py
python3 -B verification/check_nonad57_membership.py
~~~

Compare stdout with [the expected outputs](expected/) or, for the dimension-18 construction, [its expected output](dimension-18/expected.txt). A failed check exits nonzero. The Leech evaluation and hyperoval scripts generate their finite inputs from the constructions in the paper. The rational cosine checker constructs the six core graphs in §7.3 and uses exact rational elimination and the padding formulas there. It also evaluates the three local witnesses in §7.4. The cubic checker verifies the supplement’s polynomial and resolvent identities and the order counts for the regular and nonregular graph constructions.

The [SHA-256 manifest](MANIFEST.sha256) covers the v2 PDF, checkers, inputs, and expected outputs. Run `shasum -a 256 -c verification/MANIFEST.sha256` from the repository root.

## Dimension 16 lattice certificates

Use the ordered graph6 file for Spence’s strongly regular graphs with parameters $(40,12,2,4)$ from [Brendan McKay’s catalogue](https://users.cecs.anu.edu.au/~bdm/data/sr401224.g6). Give its saved path to the checker, which verifies the input SHA-256 before reading the [reconstructed certificates](data/srg40_lattice_certificates.json).

~~~sh
python3 -B verification/verify_srg40_lattices.py /path/to/sr401224.g6
~~~

The [expected output](expected/srg40_lattices.txt) records the graph identity checks, 26 squared-norm-four witnesses, and exact shell enumerations and symplectic incidence checks for records 27 and 28.

## Tight-subframe catalogue

Use [Spence’s order-36 regular two-graph catalogue](https://www.maths.gla.ac.uk/~es/twograph/reg2graph.36) as the input to:

~~~sh
python3 -B verification/check_tight_core_catalogue.py /path/to/reg2graph.36
~~~

The checker verifies all 227 cores. It finds a signed six-column vector of squared norm four in 226 cores. For the remaining core it regenerates 240 signed projections and 7,560 compatible unordered pairs, then verifies an integer combination of squared norm four for each of the 15,120 compatible triples. See the [expected output](expected/tight_core_catalogue.txt) and the geometric proof in the supplement.

## Marked shells and companion ranks

The [theoretical supplement](../paper/companions/EQL_2_supplement.pdf) explains the checks and [their scope](companions.md#marked-niemeier-sections). With Python assertions enabled, run:

~~~sh
python3 -B verification/check_companion_local_ranks.py
python3 -B verification/replay_companion_cases.py
~~~

The first command uses the standard library to check local ranks by rational elimination. The second uses NumPy and a C++17 compiler to regenerate the two marked octacode records and check them under the archived common-height hypothesis. Compare stdout with the [local-rank transcript](expected/companion_local_ranks.txt) and [marked-section transcript](expected/companion_cases.txt).

The [shell ledger checker](check_marked_shell_ledger.py) recomputes the signed endpoint counts for all five $A_2^{12}$ and seventeen $A_3^8$ records with an $A_2$ mark. It maps the archived records to the companion’s orbit labels. The [CSV transcript](expected/marked_shell_ledger.csv) records both indices and the counts before compatibility or rank restrictions.

The [nonad integer-span checker](check_nonad57_membership.py) verifies a vector of squared norm four in every 57-axis selection in each of six specified subroot sections of one marked $A_2^{12}$ model. It checks 512 prefixes per section by exact integer operations. See the [nonad transcript](expected/nonad57_membership.txt) and [proof inventory](companions.md#lattice-minima).

## Published path-classification input

Download the [pinned Gossett–Jiang–Teets–Wellner arXiv source bundle](https://arxiv.org/src/2603.02469v1) and pass its saved path to the checker:

~~~sh
python3 -B verification/check_path_classification_inputs.py /path/to/2603.02469v1.tar.gz
~~~

The checker verifies the archive digest, parses all 63,673 published graph records and verifies the Seidel shift and rank of the sole order-28 exception. See the [expected output](expected/path_classification_inputs.txt). Section 8 of the manuscript uses the published switching classification. The supplement derives the number and location of exceptional cosines from that classification using a scalar coronal equation.

To rebuild the published enumerations, extract the pinned source into a scratch directory and run the upstream programs from the directory containing their C++ sources:

~~~sh
c++ -std=c++17 -O2 -o min_forb min_forb.cpp
./min_forb --cherry
c++ -std=c++17 -O2 -o enum enum.cpp
./enum --cherry
~~~

The upstream run regenerates the 24 catalogues for orders 5–28. The catalogues, proof and original code are attributed to Gossett, Jiang, Teets and Wellner.

## Archived replays

The [archived combined runner](../arxiv_v1/combined-reproduction/replay.py) verifies the SHA-256 manifests and runs the v1 checks. Its [original guide](../arxiv_v1/combined-reproduction/) gives the Python, Node.js and C++ requirements. The [original repository tree](https://github.com/Wideep886/Equiangular_Lines_Maxima/tree/9277bb18595757c7383cacf313936b57060ef834) also retains the former paths used in the early individual PDFs. Run these examples from the current repository root.

~~~sh
# Regenerate and compare Asche’s dimension-19 lower-bound construction.
python3 -B arxiv_v1/dimension-19/reproduction/audit/referee/replay.py --only C

# Replay the archived dimension-18 and dimension-19 certificates.
python3 -B arxiv_v1/combined-reproduction/replay.py --dimension 18
python3 -B arxiv_v1/combined-reproduction/replay.py --dimension 19

# Recheck the four dimension-20 verification stages and the nested Leech sections.
python3 -B arxiv_v1/combined-reproduction/replay.py --dimension 20
python3 -B arxiv_v1/combined-reproduction/check_leech_sections.py
~~~

Install the [archived Python requirements](../arxiv_v1/dimension-19/reproduction/requirements.txt) for Asche’s replay or the full dimension-19 replay. The dimension-20 commands use the standard library.

The v1 replays for dimensions 18 and 19 independently support the same numerical maxima. The host-by-host reduction used by v2 is identified in [the companion inventory](companions.md#marked-niemeier-sections). The old fixed-angle checker corresponds to the v1 interval examples and is documented in the archived guide.
