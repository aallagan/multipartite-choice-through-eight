# Independent verification of the finite classification through eight rows

This separate implementation follows the basis search described in Appendix B. The other directories contain the primary search and both additional clutter checks.

## Reproduce

Tested with GNU C++ 14.2.0 on Linux and Python 3.12.16. No external Python packages are required. GNU OpenMP is optional. Omit -fopenmp for serial execution. Do not disable assertions. From the unpacked directory run

```sh
g++ -O3 -std=c++17 -fopenmp -ftrapv verify.cpp -o verify
./verify 2> run1.txt
./verify reverse 2> run2.txt
python3 arithmetic.py > run3.txt
grep '^s,n=' run1.txt > counts1.txt
grep '^s,n=' run2.txt > counts2.txt
diff counts1.txt counts2.txt
diff arithmetic.txt run3.txt
```

Both C++ executions must finish normally with the line `Total 9907594`. The flags request trapping of signed arithmetic overflow and keep assertion checks active. Each run verifies the search on its own. The two runs share code and vary the order of basis cardinalities. Lines beginning with `low` may arrive in different orders due to parallelism. The raw rows use incidence masks in decimal, with point zero at the least significant bit. For the same cardinality the search gives priority to the largest mask. The cardinality ordering may change the selected representatives.

## What is tested

- Each square basis uses independent, incomparable rows of sizes 2 through s minus 1. Equal columns in a prefix form ordered cells. A least tuple must minimize each row inside those cells. Any smaller permutation of a prefix would also improve the full tuple. The recursive tie search compares all possible tied orders. Exact elimination prunes dependent rows and infeasible coordinate ranges.
- Each accepted square basis is checked against its positive solution X/q. Extensions use a separate increasing sequence of rows, regardless of where those rows rank against the basis. Extra rows may be tight or slack. A visit counts a basis with an extension. It need not represent a unique isomorphism class.
- The program lists minimal hitting sets by deleting supersets in increasing numerical order. It solves the packing LP for X by integral scaled simplex pivots, checks exact division, reconstructs the two witnesses, and verifies both systems of inequalities and equality of objectives. The reported value is the primal numerator divided by the product of both denominators. Every value below the comparison bound is checked for its exact value and its design up to permutation. Rows one and two and the reductions before enumeration require the paper's arguments.
- The Python script checks the two exceptional designs, exchange, margins, witness families and critical-slope arithmetic. Testing two parameter values in an affine family verifies the coefficients for each row when combined with the constant row increments in the manuscript. It does not prove the asymptotic coloring theorem. The critical-slope checks use the proposed formula, so they test implications of that formula.
- Reference logs are ascending.txt, descending.txt and arithmetic.txt. To check the supplied files run `sha256sum -c SHA256SUMS` before modifying them.
