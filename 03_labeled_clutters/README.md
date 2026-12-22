# Labeled clutter cross-check

From this directory run the following to identify every saved exception, verify completeness of the saved file list and compare the tallies.

    python3 check_saved.py

This checks the archived flags only. An empty file records zero exceptions. The cases (8,3) and (8,4) have no admissible clutters since eight exceeds the maximum antichain size on either ground set. The case (8,8) is excluded. The remaining cases with seven points have two partitions, recorded as a and b. Labelings can produce multiple records for the same design.

For a fresh run use GNU C with signed 128-bit integers. The last argument names an output file that will be overwritten. Write to a temporary directory. For example, regenerate the five-row five-point case with

    work=$(mktemp -d)
    gcc -O3 -std=gnu11 indep.c -lm -o "$work/indep"
    "$work/indep" 5 5 0 1 "$work/flags_5_5.txt"
    python3 ident.py "$work/flags_5_5.txt"

Use arguments n s 0 1 for each unsplit case. For seven points use n 7 0 2 and n 7 1 2, respectively. To regenerate all cases in a temporary directory and compare the exceptions, run

    bash reproduce.sh

The full labeled search can be expensive. The first field of an exception is diagnostic. Comparisons use the exact fields that follow. The filter certifies a strict improvement over the minimum for each unflagged vertex. The bound on the second value is checked separately in the basis search.
