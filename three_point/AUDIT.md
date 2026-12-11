# Independent enumeration and matrix checks

The second implementation generates the five-cube faces through their parity bipartition. It takes one even subset from each orbit under even translations and coordinate permutations, then tries every eligible odd subset. A degree test and a disjoint-set cycle test recognize linear forests. Each length-three segment is identified by its middle edge. To count longer segments, the program walks from each start in each available direction and keeps one of the two endpoint orders. The marked segment counts retain both orders. The coordinate span of a proposed configuration is the union of the coordinates on which any member differs from the start vertex.

Both face implementations produce 20,205 different profiles with 32 integer entries each. Run these commands from this directory.

~~~sh
c++ -std=c++20 -O3 faces.cpp -o /tmp/snake-three-faces
c++ -std=c++20 -O3 audit.cpp -o /tmp/snake-three-audit
/tmp/snake-three-faces > /tmp/snake-three-faces.txt
/tmp/snake-three-audit > /tmp/snake-three-audit.txt
cmp /tmp/snake-three-faces.txt /tmp/snake-three-audit.txt
wc -l /tmp/snake-three-audit.txt
sha256sum /tmp/snake-three-audit.txt
~~~

The identical files have SHA-256 digest `4c6d035519783a9b85609c8e4459ea1c55001c2cd7e6f0c57b626e5bd318e076`.

For the positive semidefinite constraints, fix an ordered vertex pair at each distance and scan all 512 possible base vertices. For each resulting pair of distances, the checker calculates the kernel from the product of the signed coordinate indicators themselves. It recursively chooses the coordinate pairs in order, excluding used coordinates. Reversing the two coordinates in one pair changes the sign of each of the two factors, leaving their product unchanged. Counting only increasing coordinate pairs accounts exactly for division by the normalization factor. This computes the kernel in 620 feasible choices of distances and order. The comparison below checks every nonzero coefficient in the two matrices, for bases inside and outside the selected set.

~~~sh
/tmp/snake-three-audit --kernels > /tmp/snake-three-kernels.txt
python3 -B - <<'PY'
from pathlib import Path
from model import sos_entries

expected = []
for k in range(5):
    for complement in range(2):
        for i, j, coefficients in sos_entries(k, complement):
            for variable, value in sorted(coefficients.items()):
                if value:
                    expected.append(f"{k} {complement} {i} {j} {variable} {value}")
actual = Path("/tmp/snake-three-kernels.txt").read_text().splitlines()
if actual != expected:
    raise RuntimeError("matrix coefficient disagreement")
print(f"{len(actual)} matrix coefficients agree")
PY
~~~
