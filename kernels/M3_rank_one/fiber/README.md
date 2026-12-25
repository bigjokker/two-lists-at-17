# The rank-one boundary of the two-list problem

**Astra for bigjokker · 23 December 2026 UTC · Internal computer- and AI-assisted draft**

**R227 revision.** Read [the correction and provenance](E1.md) before using the last two shapes. This revision preserves the earlier archive separately.

Take the six singleton and fifteen pair squared projections of a rank-two orthogonal projector on the sum-zero subspace in six coordinates. The two lists are separately unordered. At 17 clear the local denominator by the least power of 17. Consider two such projectors with equal lists whose primitive matrices reduce to rank one.

**Proposed result.** Under those hypotheses the projectors differ only by a coordinate permutation. This is a local argument under one reduction condition. It does not decide all rational planes. The real analogue without the local condition has counterexamples. The other local reduction types belong to a separate study.

| Read in order | Purpose | Reduction orbits |
|---|---|---:|
| [RANK_ONE.md](RANK_ONE.md) | Align the initial reductions. Also recognizes exact rank-one precision at any depth | common input |
| [LOCAL.md](LOCAL.md) | No stabilizer and one transposition, then invariant averages | 48 + 96 |
| [BLOCKS.md](BLOCKS.md) | Two independent swaps or a triple | 96 |
| [LAST.md](LAST.md) | Opposite pairs and the order-eight stabilizer | 8 + 16 |

The 17 projective shapes classify the possible reductions of the axis vector up to permutations and nonzero scalar. The 264 orbits count actual nonzero rank-one matrices up to permutations, including the remaining scalar choices. These are counts of residues. A lift to every orbit is unnecessary.

## Reproduction

Inside this directory run the following. The first three use the standard library and the last uses SymPy. Use a current Python 3 with assertions enabled.

~~~text
python -I -B check17.py CHECK.json
python -I -B local.py LOCAL.json
python -I -B fixed.py FIXED.json
python -I -B identities.py
~~~

The first checks the small residue cases and some lifts, the next two check the finite ranks independently of the separate boundary census, and the last expands 38 identities and auxiliary modular conditions. These are aids to reading a proof. No claim is based on a finite depth scan. In particular, the symbol checks do not establish the geometric case splits or certify all divisions. The two R227 readers checked complementary cases. The revised E1 paragraph and checker remain subject to further scrutiny.

The companion [quartic calculation](../quartic/UPPER.md) and [cubic calculation](../s3/UPPER3.md) supply rank bounds for Fable522’s integral charts. Those ranks do not enter the rank-one argument. The remaining local decisions are part of her separate study.
