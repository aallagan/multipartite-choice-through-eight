# Basis enumeration for the choice number of balanced complete multipartite graphs with parts of size at most eight

Run from this directory with Linux, GNU g++ (C++17, OpenMP), Python 3.10 or later without -O, and the standard shell tools sha256sum, diff, sed, grep and cut. No extra Python packages are required.

    OMP_NUM_THREADS=4 sh reproduce.sh
    OMP_NUM_THREADS=4 sh reproduce.sh both

The first command verifies the manifest, compiles the enumerator, compares its output to eight.txt, verifies the eight equality records against the designs in the manuscript, and checks all lower bound constructions. The second also generates and runs the reversed row-size ordering. Counts, exceptional visits and the second values and their multiplicities must agree, although representative records can differ. This is an alternate ordering of the same algorithm. Neither command performs an exhaustive nine-row calculation.

The enumerator bases.cpp and the files check.py and eight.txt come from the earlier computational supplement at revision b0462cda290769750e3c51bb4f48df93f7928167. All required code is included here. No repository access is needed. The optional nine-row mode in the inherited source is outside this paper.

In each header s is the support size and n the number of rows. Visits are counted with multiplicity over bases and extensions. The field equal counts visits at the minimum n/(2(n-1)). The field next gives the next distinct value among these visits, with 2/1 and zero multiplicity used as a sentinel. R lists row masks with the first point at bit zero. X gives capacity numerators followed by their common denominator. Indented lines give all equality records. Timing output to stderr is informational.

For every visit the program checks primal and dual witnesses against the original instance using integers before comparing the value. The files store statistics and equality records. Individual witnesses for all visits are regenerated in memory. The mathematical reduction and correctness argument appear in Appendix B. The computations do not verify the analytic transfer argument or determine its onset. The script constructions.py tests the nine-row residue bases, all increments, and the larger pair coverings. Its signed offset for the ten-type construction is used only together with a positive multiple of the slope vector.
