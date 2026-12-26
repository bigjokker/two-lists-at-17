# Two lists of values determine a plane at the prime 17

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25643683.svg)](https://doi.org/10.5281/zenodo.25643683)

**bigjokker · Computer-assisted research preprint · Version 1.0.0 · 25 December 2026**

[Read the paper](paper/plane17.pdf) · [Check the results](VERIFY.md) · [TeX source](paper/plane17.tex) ·
[Where the parts come from](SOURCES.md) · [Licenses](LICENSE.md) · [Cite this edition](CITATION.cff)

In the hyperplane x0 + ... + x5 = 0 of six coordinates with the standard dot product, a plane on which the form is
nondegenerate is recorded by its orthogonal projector P. Keep two lists, with multiplicities and without labels:

- the six numbers P_ii, and
- separately, the fifteen numbers P_ii + P_jj + 2 P_ij for i < j.

**Theorem.** Over the 17-adic field, two plane projectors with the same two lists are conjugate by a permutation of the
six coordinates. The same holds over the rationals (and over any field that embeds into the 17-adic field). If P has
rational entries and P' is a plane projector over any field of characteristic zero with the same two lists, then P' has
rational entries and is a permutation of P.

**Where it stops.** The statement is false over the reals (the paper gives an explicit pair). In the rational transfer the
entries of P must be rational; it is not enough that each list be stable under the Galois group. Nothing is claimed for
one merged list, for other primes, other dimensions, or lattices.

## How the proof goes

Both projectors are scaled by one power of 17 read off the lists and reduced modulo 17. The residue is one of 70,330
residue rows (`data/REPS.bin`), and the lists select the same row for both. Each row is then decided:

| Rows | Number | Argument |
|---|---:|---|
| trivial stabilizer | 64,525 | a linear rank test (rank 21) |
| symmetric | 5,547 | the full invariant algebra of the stabilizer |
| short tests | 24 | quadratic and cubic separation on a slice |
| rank one at the boundary with nontrivial stabilizer | 216 | hand lemmas |
| exceptional | 18 | local descent with finite certificates |

`data/rows.tsv.gz` names, for every row, the section of the paper that proves its route, the programs that check its
finite input and the record that holds its decision.

## A first test in seconds

Run `python -I -B reader/examples.py` from this folder. It compares two rational planes and the pentagon and heptagon
examples from Appendix S. It checks each projector, compares the two lists separately and tries every permutation.
For the rational example 16 of 720 permutations work. Neither real pair admits a permutation. In the heptagon
example even the two list polynomials have rational coefficients.

## Checking the proof

From the extracted folder, with Python 3.11 and assertions enabled:

```sh
python -I -B reader/reader.py verify
python -I -B reader/reader.py row B34387
python -I -B run/full.py "../plane17 check" --only "Q.*" "T1.*"
```

The first command checks the files and follows the complete row index. The second shows a worked row, its proof
location and the command that runs its checks. The third independently checks the census, exclusions modulo 289,
damaged-input controls and the 20 charts for the 18 exceptional rows. Supply a fresh output directory each time.

For the full 86-step run see [the verification guide](VERIFY.md). Read Section 3 for the proof outline and
Appendix A to match claims to checks. The programs establish the finite inputs. The deductions from those inputs
are written proofs.

## Status

The programs use MIT. The paper, guides and data use CC BY 4.0. AI systems assisted with the research, proofs,
programs, testing and writing. Review has been internal. There is no independent human referee report.
