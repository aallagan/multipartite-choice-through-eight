# Incidence graph cross-check through eight rows

These data accompany the companion paper on set-cover integrality gaps. Counts here are per generated clutter. The basis visits in Table 4 of the present paper use a different convention. The files in results contain one summary and one file of exceptions per job. An empty flags file means every positive feasible vertex received a strict certificate.

## Check the saved output

Use Python 3.10 or later with SymPy installed. Run the following from this directory.

    python3 verify.py

The checker tests the exact exceptional configurations, their incidence matrices, packing weights, exchanges, outside slacks, budgets, and the extra colors in the eight-point construction. It also checks the three nonuniform designs for nine through eleven rows and compares all flags with the classified configurations under point permutations. It ignores diagnostic floating-point values. This quick check cannot establish exhaustiveness or recheck the individual strict certificates.

## Regenerate the enumeration

Use a fresh copy of the directory. Install GCC with signed 128-bit integers, Bash, Python with SymPy and nauty genbg. The recorded computation used genbg from nauty 2.8.8. To regenerate every log and every strict test, run

    GENBG=/absolute/path/to/genbg bash replay.sh

The script overwrites results in the working copy. It launches eight residue jobs for the largest case, and runs smaller cases in the foreground. It needs no graph database. The final line on success is "All checks passed." Job partitions may depend on the generator version. Compare totals by row count.

Each graph6 input is bipartite with the points first. The filter takes all square row bases, checks the exact solve and deduplicates primitive rational vectors. The simplex output supplies candidate integers only. The deciding inequality is evaluated in integer arithmetic. Every record that fails this test goes to the flags file. The Python verifier requires that every such record be an exact classified tie and that each expected class occur once. A failed proposal at a strict vertex therefore stops verification. The archived logs summarize strict checks. Replay regenerates the witnesses in memory.

The filter is the supplied gfilter_strict.c. The replay driver and the separate tie and design verifier accompany this revision. The generator itself is an external dependency.
