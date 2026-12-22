# Choice numbers of balanced complete multipartite graphs through eight rows

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25509542.svg)](https://doi.org/10.5281/zenodo.25509542)

For the calculations in the manuscript, cite [version 1.0.0 on Zenodo](https://doi.org/10.5281/zenodo.25509542). The [all-versions DOI](https://doi.org/10.5281/zenodo.25509541) points to the latest archived release.

Computational supplement for *The choice number of balanced complete multipartite graphs with parts of size at most eight*.

The primary calculation supports Theorem 2.3(a), Appendix B and Table 4. The programs check finite claims. The proof of the transfer theorem and the eventual quantifier on the number of parts are analytic. These computations do not establish an onset for the eventual formula or classify all nine-row instances.

## Reproduce the results

Use a fresh copy on Linux with Python 3.10 or newer, GNU Make, GNU coreutils, Bash, GNU C++17 with OpenMP, and SymPy. The full graph enumeration also requires nauty. Keep assertions enabled in Python and C++. Run the following from the repository root.

    python3 -m pip install -r requirements.txt
    make check
    OMP_NUM_THREADS=4 make basis
    OMP_NUM_THREADS=4 make replication

The first target verifies the repository manifest and checks the saved outputs, designs and constructions. The second regenerates the primary enumeration in both orders. The third reruns a separate implementation in both orders. See the subdirectory instructions for the two clutter searches.

| Directory | What the calculation establishes |
| --- | --- |
| 01_basis_enumeration | Exact primal and dual checks, extremal configurations and the next-value bound through eight rows. Includes the residue constructions. |
| 02_genbg_check | Independent check of the minimum and equality configurations by incidence graphs. Includes the eight-by-eight case. |
| 03_labeled_clutters | Additional check of the minimum and equality configurations, excluding eight rows on eight points. |
| 04_basis_replication | Separate implementation of the basis method with exact witness checks, plus arithmetic checks for the exceptional designs and critical slopes. |

## Expected counts

| Rows | Primary basis visits | Visits below the preceding bound |
| ---: | ---: | ---: |
| 3 | 1 | 1 |
| 4 | 3 | 1 |
| 5 | 25 | 1 |
| 6 | 503 | 1 |
| 7 | 35,584 | 2 |
| 8 | 9,871,478 | 2 |
| Total | 9,907,594 | 8 |

A visit records a tight basis and an extension. A family may occur more than once. The graph enumeration counts vertices separately within each generated clutter, so its totals differ. The two clutter programs certify strict inequality above the minimum or identify equality. The stronger gap to the next distinct value is checked by the basis programs. Reversing the cardinality order tests the same algorithm.

## Provenance

The graph enumeration in 02 is reused from the computational supplement to *Choice Numbers of Complete Multipartite Graphs and Set-Cover Integrality Gaps*. Its source files, driver and 56 result files are included to permit offline inspection. The basis implementation in 01 also draws on prior material as recorded in its README. Directory 04 contains an additional AI-assisted implementation written from the mathematical description of Appendix B. It shares the basis method with 01. The two programs use different mask orders and output conventions.

The SHA256SUMS file covers all files shipped in this snapshot except the top-level manifest itself. After a full graph replay use a clean working copy for the manifest check because the replay rewrites diagnostic logs.
