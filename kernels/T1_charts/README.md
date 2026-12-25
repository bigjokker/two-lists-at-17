# charts: the eighteen exceptional rows and their charts

`python -I -B charts.py PACKAGE_ROOT` reads only `data/REPS.bin` under the package root and checks, for every chart
that a deciding module uses for one of the eighteen exceptional rows (twenty charts: two rows have two), that the
chart's centre plane has a 17-integral projector which reduces to the stored row under the stated vertex map, that the
chart covers the residue disc (five rows independent mod 17, unit Gram determinants), and that the stabiliser of the
stored row fixes the centre plane exactly and equals its stabiliser. Expected output: `expected/charts.txt`.

`python -I -B charts.py PACKAGE_ROOT --controls` damages one byte of each of the eighteen rows in memory; every damaged
row must be rejected. Expected output: `expected/charts_controls.txt`.

Standard library only, Python 3.11, writes nothing. Two charts are relabellings of the stored numbering: the triangle
with three zero vectors (chart vertex i goes to stored vertex (3,4,5,0,1,2)[i]) and the numbered hexagon
((0,1,4,3,5,2)[i]). The S3 and hexagon module does not read the stored rows itself; this check supplies that binding.
