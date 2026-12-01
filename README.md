# Factorization of easy Gram determinants

**Teo 2.0 and Astra 6.2** (December 2026)

This repository contains the 34-page preprint, its LaTeX source and computational checks.

## Summary

- **Classical and free families.** Each partition contributes an explicit factor to the Gram determinant. Young tableaux label the orthogonal factors. Nested arches give the free factors and the principal minors for ideals in the Dyck path order.
- **Quantum reflection groups.** For group-theoretical families, the moments of the main character determine the determinant. At the infinite diamond stage, a diagram contributes the number of proper edge colorings of its tree.
- **Finite diamond stages.** For each finite stage $s\ge 2$, a coloring rule on individual walks gives the determinant through degree $\max(24,4s+8)$. A recursion computes the individual orthogonal norms in every degree.

## Contents

[032.pdf](032.pdf) is the paper and [032.tex](032.tex) is its LaTeX source. The Python scripts and C++ helpers are at the repository root. The [verified](verified/) directory contains the counts and correction exponents from the larger computations.

## Computational checks

With Python 3.9 or later and SymPy installed, run the following commands in this folder.

    python3 verify.py
    python3 sharps.py
    python3 diamond.py
    python3 square16.py
    python3 next_degree.py
    python3 turns.py
    python3 local_folds.py
    python3 folds.py

If SymPy is missing, run the following commands in this folder.

    python3 -m venv .venv
    .venv/bin/python -m pip install sympy
    .venv/bin/python verify.py

The file output.txt contains the output of the original verification scripts with SymPy 1.14.0. The scripts run independently of the TeX file and require no input data.

The direct Gram calculation constructs each matrix entry from the join of the two partitions and takes the determinant over the integers. It compares 58 family/degree cases at dimension 9, covering all ten original families through degree five and all except S and S+ in degree six. Odd degrees with an empty family use determinant one.

For H+ the twelve entries of the degree-six table are also compared as rational functions. Their principal-ideal Gram minor ratios are checked at dimension 9, and the degree-eight determinant at dimensions 9 and 16. The remaining checks concern the tree-walk determinants, the first multiplicity excess for four integer roots, and the two-color arch counts.

For the finite diamond series, diamond.py generates rooted tree walks, tests alternating visits, and assembles the Möbius columns of the omitted diagrams. It verifies all tree refinements of the first omitted generator for depths 2 through 7, the square-commuting determinants through degree 14, and the maximum-depth test for coarsenings in degrees 8 and 10. The five printed degree-14 pivots are in manuscript order.

The degree-16 calculation in square16.py enumerates 69,331 tree walks and performs 1,052 sparse elimination steps over the field of rational functions in x. It checks all four correction exponents after exact factorization. Rotations reduce the enumeration of refinements to one representative per orbit.

For individual diagrams, diamond.diagram_factors(k, stage) gives the rational orthogonal norms and accepts a large integer dimension as a third argument for faster numerical evaluation. The diagrams are words in integers, starting with 0 for the first block. The function uses a dense matrix on the omitted set, so it is best used in small degrees or near the first omitted generator.

The next_degree.py calculation uses only refinements of the omitted diagrams and verifies the second exceptional degree for stages 2, 3, 4 and 5.

For the finite diamond series, local_folds.coloring_factor(word, stage) gives the proposed coloring factor from one word by testing the gaps between visits on its original tree. It works with letters or integer block labels. For instance, coloring_factor("abccbaabddba", 2) is x*(x-1)^3. The paper proves the product identity through degree 4s+8 at every finite stage s >= 2 and for each four-turn block in any degree. The code checks the full square-commuting product exactly through degree 20 with the turn and abba tests.

The function turns.four_turn_factor(word, route, parent, stage) gives the individual orthogonal norm from the four turning vertices. Use folds.decode(word) for a word of consecutive integer labels named in order of first use. The script turns.py checks the resulting diagonal entries against direct Gram scalar products and checks the paired and singleton blocks of the second exceptional degree.

The script local_folds.py verifies the gap test against explicit elementary folds. The independent computation in folds.py enumerates all missing partitions, splits the problem by the cyclic aa and abba tests, and uses exact rational-function determinants in each block. It compares with the product from all one-block splits of omitted diagrams. The degree-18 run stores 467,963 tree profiles. The function folds.fold_factor is a shorter alternative implementation that explicitly constructs the elementary folds of one word.

The function sharps.sharp_factor(word, x, free) evaluates the factor for a sharp diagram encoded by its block labels. Use free=True for B#+ or False for B#*. The script checks the product against the original join matrices at dimensions 4 and 7, over the integers through degree 6 and modulo two primes in degree 8.

For the uniform bound in the paper run `python3 diamond_bands.py --last-r 48` with a C++17 compiler available as `c++` (or set `CXX`). It generates cyclic words by inserting backtracks, transfers sectors by explicit contraction bijections, and computes the other complementary determinants over Q(x). The default run also records supplementary exponent checks through r=66. The verified/ folder contains the full exponent vectors and census figures for the higher-degree computations summarized in the paper.

For the independent square-commuting calculation with all cyclic star-interval tests, run these commands from this folder.

    c++ -O3 -std=c++17 band_orbits.cpp -o band_orbits
    ./band_orbits 3 5 > square22.txt
    python3 star_sectors.py square22.txt

The last two arguments of the generator are r=s+1 and t=(k-4r)/2. Use 3 and 4 for the degree-20 cross-check. The script checks polynomial identity on each component by exact integer determinants and a proven degree bound. In degree 22 there are 21,736 cyclic sector classes and 1,552,452 omitted diagrams. The correction exponents at 1 through 7 are 1872662, -1110604, -578556, -156794, -24618, -2024, -66.


For the additional degree-24 calculation, run

    ./band_orbits 3 6 > square24.txt
    python3 check24.py square24.txt --jobs 6

This verifies the exact polynomial identity in every component and adds the exponents with their rotation multiplicities. Set --jobs to match the available processors. For stage 3 in degrees 22 and 24, use generator arguments 4 3 and 4 4, respectively, and pass their output to the same verifier. The verified/ folder contains the results.

For an independent census of the entire tree family, compile with
`c++ -O3 -std=c++17 tree_census.cpp -o tree_census`. Run
`./tree_census 24 2` for the square-commuting count, or use arguments
`22 3` and `24 3` for stage 3. This enumerates closed tree walks and
tests alternating vertex visits directly.

For faster exact integer elimination in large blocks, the run recorded in
verified/check24.txt used GMP. With GMP and its C++ headers installed, run

    c++ -O3 -shared -fPIC bareiss.cpp -lgmpxx -lgmp -o bareiss.so
    GRAM_USE_GMP=1 python3 check24.py square24.txt --jobs 5

The default Python implementation and the optional GMP implementation use the
same fraction-free recurrence and polynomial degree bound. The square-commuting
degree-24 correction exponents at 1 through 8 are 17464572, -9593748, -5613516,
-1827884, -379040, -47168, -3132, -84.

