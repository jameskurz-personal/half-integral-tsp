"""Check the listed quasi-atoms directly, separately from the matching laws."""
import json
from collections import Counter
from pathlib import Path

selected = Path("class8.txt").read_text().split()
assert len(selected) == len(set(selected)) == 1670
unprocessed = set(selected)
counts = Counter()
for line in Path("quot12.txt").read_text().splitlines():
    key, *fields = line.split()
    if key not in unprocessed:
        continue
    unprocessed.remove(key)
    n, blobs, order, m, *ends = map(int, fields)
    assert n + 2*blobs == order <= 12 and n - blobs >= 4
    counts[blobs] += 1
    assert len(ends) == 2*m
    deg = Counter(ends)
    assert deg == {i: 6 if i < blobs else 4 for i in range(n)}
    edges = list(zip(ends[::2], ends[1::2]))
    assert all(0 <= a < b < n for a,b in edges)
    assert all(a < blobs or k == 1 for (a,b),k in Counter(edges).items())
    for mask in range(1, 1 << (n-1)):
        cut = sum(((mask >> a) ^ (mask >> b)) & 1 for a,b in edges)
        single = mask == (1 << (n-1))-1 or (mask & (mask-1) == 0 and mask >= 1 << blobs)
        assert cut >= (4 if single else 6), (key,mask)
assert not unprocessed and counts == {1:1383, 2:287}
types = [t for t in json.loads(Path("types.json").read_text())["hard"] if t[2] != "Q3"]
assert len(types) == 13
print("All cuts checked on 1,670 nodes. 13 types after excluding Q3.")
