# Code and results for "Rates for random lonely runners"

All programs are single-file Rust, no external crates. Build (release):

    rustc -O testsa.rs -o testsa      # needs ml_standard.rs in the same folder (module mls)
    rustc -O rr2.rs -o rr2

Both were rebuilt from these files before archiving (rr2 `stab` and `controls` reproduce the stored output).

## testsa.rs (numerical checks of Section 8; uses ml_standard.rs for the exact ML)
Only change against the working copy: the output directory constant `OUT` was set to the relative path `results_testsa/` (it pointed to an absolute path on the author's machine). Create the folder `results_testsa/` before running. The first comment line and three section-marker comments, which carried internal job labels, were replaced by plain comments. Environment: `THREADS` (default 3), `SAMPLES` (for `req2`).

Commands (as run, in this order; each job was started through a memory-ceiling wrapper that is not part of this archive):

    testsa req3a        # arithmetic-progression family, j=3..6, all coprime pairs a,b<=80
    testsa req3b        # primitive triples u1<u2<u3<=400 with ML<8/25 (36 triples)
    testsa b            # exact enumeration of all triples, N=100,200,300
    testsa req2         # gap statistics (sandwich inequalities), 10^4 samples per cell
    SAMPLES=100000 testsa req2   # the 10^5 supplement
    testsa c            # n=4: Monte Carlo and orbit structure of the bad sets at N=200 (req1_C_*)
    testsa c2           # n=4: exhaustive counts of 4-subsets with ML<1/4, N=50,100,150,200,300,400
    testsa a 2,3        # Monte Carlo rows for n=2,3 (10^6 samples, N=250..4000)
    testsa a 4          # Monte Carlo rows for n=4
    testsa chk49        # re-check of the delta=0.49 rows against the standard ML
    testsa xcheck       # cross-check of the fast ML against ml_standard on random sets

Results: `results_testsa/` (tsv/txt files as written by the programs). Mapping to the paper: Table 2 rows n=3 <- `req1_B.tsv`; n=2 and n=4 (0.35) rows <- `req1_A_n23.tsv`, `req1_A_n4.tsv`; n=4, 1/4 row <- `req1_C_exhaustive_counts.tsv`; orbits at N=200 <- `req1_C_groups_N200.txt` (bad sets in `req1_C_bad4_N200.tsv`); family j=3..6 <- `req3_A_*.tsv`; the 36 primitive triples <- `req3_B_list.tsv`; gap statistics <- `req2_*.tsv`.

## rr2.rs (independent recomputation by the second referee pass; exact integer/rational arithmetic)
Commands (arguments for the first group were inferred from the stored output headers; the others are recorded in a run script of the author that is not part of this archive):

    rr2 lam n Lmax M        # Lambda_1(n,.) as Ehrhart leading coefficients, M=60; n=2,3,4 -> lam2/lam3/lam4.out
    rr2 n2sum               # Lambda_1(2,0.49), exact rational -> n2sum.out
    rr2 cnt n Lset N...     # exact count of n-subsets of [N] with a relation |k|_1 in Lset
                            #   cnt 3 3 100 300 600 1000; cnt 3 3,5 100 300 600 1000; cnt 4 3 50 100 150
    rr2 tri 100 300 600 1000        # triples with a relation |k|_1=3, ML<1/3 evaluated exactly
    rr2 mlfull 3 100 13 50 3 10 1 3 7 20 41 100    # exhaustive exact ML, thresholds p q ...
    rr2 mlfull 3 200 ...; rr2 mlfull 3 300 ...; rr2 mlfull 4 50|100|150 ...
    rr2 prim3 400 8 25      # primitive triples with ML<8/25, u3<=400
    rr2 stab                # the 24 coordinate placements of {a,b,a+b,2a+b}: stabiliser has order 1
    rr2 controls            # control sets {1,2,3}=1/4, {1,2,3,4}=1/5, {1,3,4,7}=1/5, {1,3,4,5}=2/9, ...

Results: `results_rr2/*.out`.
