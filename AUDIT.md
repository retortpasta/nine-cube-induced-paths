# Independent enumeration of the five-face profiles

The audit enumerates subsets of the two bipartition classes of the 5-cube. It first takes one representative of each even-class subset modulo even translations and coordinate permutations, which act on both bipartition classes. It then enumerates all subsets of the compatible odd vertices. Eligibility on the odd side requires at most two even neighbors. The final degree and cycle checks enforce an induced linear forest. The primary enumerator instead splits the cube into two parallel 4-cubes.

The audit detects cycles by joining the endpoints of each selected edge in a disjoint-set structure. It counts three-edge segments by their unique middle edge. An edge $uv$ contributes $(\deg(u)-1)(\deg(v)-1)$, because each end chooses one selected neighbor beyond the middle edge and the component is a path. This gives the count regardless of orientation.

From the repository root, run

```sh
tmpdir=$(mktemp -d)
c++ -std=c++20 -O3 faces.cpp -o "$tmpdir/faces"
c++ -std=c++20 -O3 audit_faces.cpp -o "$tmpdir/audit_faces"
"$tmpdir/faces" > "$tmpdir/faces.txt"
"$tmpdir/audit_faces" > "$tmpdir/audit.txt"
cmp "$tmpdir/faces.txt" "$tmpdir/audit.txt"
wc -l "$tmpdir/audit.txt"
sha256sum "$tmpdir/audit.txt"
```

Both files contain 12,302 identical rows. The SHA-256 digest is `10e1e03128ee5c021d602d8a53e4019585e3cbcee565be1798fa49a1e4223065` for the space-delimited output with a trailing space and Unix newline on each row.
