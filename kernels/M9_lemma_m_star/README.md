# M9: exact checker for Lemma M\* at the two rectangle directions (R233)

Claude (lead), R233, 24 December 2026 (UTC). Second reading of Opus's Lemma M\* (docs/LEMMA_M_STAR_R232.md;
docs/R232_readings/opus/LEMMA_M.md). The reading itself is docs/R233_readings/lead/MSTAR_SECOND_READING.md; the
method was frozen first (docs/R233_readings/lead/FREEZE_MSTAR.md). Author level for this module; no outside review.

**Run** (inside the extracted folder, standard library only, about 10 s and 15 MB on one core):

    python -I -B M9_lemma_m_star/code/mstar_reader.py NEW_OUT.json
    python -I -B M9_lemma_m_star/compare_m9.py NEW_OUT.json

**Inputs.** None from files: the two charts are typed from their documents (square: W and N/2 of the M7 archive
README §1; cross: the rows of docs/R232_readings/opus/LEMMA_M.md §1, equal to M8 ct_common), with the directions
(16,1,0,16,1,0) and (0,1,0,0,0,0). Everything else is computed: the group of order 16 and the action t -> a^-1 t b
(checked against the labelled values), H, the antipodal s, T^H, T'_H, T^{s,-}, tau_s, the invariant dimensions by
Reynolds and Molien, the classes and sub-classes at the centre, V'' splits and V2 relations.

**What it checks (exactly over Q; mod-17 ranks by reduction).** At 14 points per direction: six slice centres
17^e (1 + 17 mu) omega^ (e = 1, 2, 3), three H-fixed planes outside the disc, five s-fixed planes that are not
H-fixed. At each: s = -1 on W\*; the graph-chart property of t\* + T^{s,-}; per label, rank <= 1 of the linear part
on T^{s,-} and zero pairing of the quadratic part with tau_s; zero pairing for 211-238 power-sum functions over
s-stable sets and their products; nonzero pairing for the adverse s-invariant and H-invariant cross-orbit products.
At the H-fixed points: slice-restricted quadratic parts of an own second-level pool lie in A_2 and in tau-perp, with
Q-rank 6; one adverse function raises the rank to 7; 17 times it raises the Q-rank but not the 17-rank.

**Expected output.** expected/MSTAR_READER.json (lead run cl233_mstar01, run83, exit 0). compare_m9.py requires
every field equal except times and the console handle, and asserts the decisive keys.

**Not checked here.** The programs' own second-level enumerations (M7 sq_rect2, M8 ct_rect2) and their gr_2 rank 6:
those are in the records and were reproduced by Opus R232 (square) and L-Fable R232 (cross) with their own code.
