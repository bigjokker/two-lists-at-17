# Stand-alone reader: six rectangle rows

Opus R230 · 23 December 2026 · local, computer- and AI-assisted.

It checks the finite inputs of Astra's proof (bot_work/after229/rectangle/README.md) for B58924, B58141, B65438,
B52042, B70246 and B34385, and gives a verdict per row. The lifting arguments are mathematical. They are checked
step by step in ../DERIVATION.md.

## Run

From the work7 root, under run83 (1 core, 2,000 MiB, about 30 s, peak about 1.1 GB):

```text
python -I -B bot_work/round83/run83.py native --owner OWNER --tag TAG --cores 1 --mem-mib 2000 --wall-s 2400 --logs LOGDIR -- opus/r230/rectangles/reader/reader.py bot_work/after228/base/REPS.bin OUT.json
```

Requirements:
- Python 3.11, sympy 1.14 (exact Q(T)) and numpy 2.2 (the F_17^5 enumeration).
- The two files reader.py and series.py in one folder. series.py is byte-identical to ../code/series.py.

The reader writes only OUT.json. The reference output is VERDICT.json (job op230_reader1, 16:27Z, ALL PASS).

## Input binding

- The sha256 of REPS.bin must be d67ca9843892cab2c43ec70ed5bc40f13c42dfa6f2d5959addea8cea3166af01. B numbers are
  zero-based 22-byte records.
- Each record must have t = 1 and be a symmetric idempotent of rank 2 mod 17, with P1 = 0 and trace 2.
- There must be exactly 8 chart solutions (perm, T). The one with 1 <= T <= 8 must be the README chart.
- The stabiliser must have order 4 and act by the sign characters (A, D, C, L, E) -> (e1, e2, e1 e2, 1, e2). These
  are actual vertex permutations.

## Verdict fields per row

- `binding`: as above.
- `algebra`: exactness over Q(T) for every lift and every centre of a merged bin:
  - no linear term;
  - the quadratic part is in the 6-span, with xv = yu exactly;
  - the cubic part is in {zxy, zxu, zvy, zvu};
  - the README's lambda*S route equals direct substitution of the solved r.
  It also records:
  - ranks 6 and 10 mod 17;
  - lambda and sJ mod 17, lambda^2 distinct, all pairs (lambda, sJ) independent;
  - merges as in the README, and at least two clean orbits with nonzero lambda.
- `finite`, exhaustive over F_17^5:
  - exactly 64 key classes have more than one orbit, all of them omega(a,b)/omega(a,-b);
  - the decisive unit is nonzero for every pair of qualifying orbits;
  - the Jacobian of the free directions has rank 5, apart from the 16 axis classes, where it is 5 with G;
  - the (h, N) Jacobian is full for one (x,v) or (y,u) block; the z block has rank 10 of 11 with kernel E_xv - E_yu.
- The top level also holds `r_invariant_order2` and `orbit_identities_exact` (README section 3 table, sJz, 2 lambda incl.
  r_2, quartic identity).

## Result (VERDICT.json)

B58924, B58141, B65438, B52042, B70246, B34385: **PASS**, all six.
