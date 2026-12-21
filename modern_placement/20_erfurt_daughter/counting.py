"""Count the exact maximum distribution on each side of the observed score."""
from itertools import permutations
from math import factorial
from stage import check


def exact(records,threshold):
    groups = {}
    for r in records:
        groups.setdefault(r['group'],set()).add(r['left'])
    total,below,at_most = 1,1,1
    for group,names in groups.items():
        people = sorted(names)
        lookup = {(r['left'],r['right']):float(r['best']) if r['best']!='NA' else -1.
                  for r in records if r['group']==group}
        check(len(lookup)==len(people)**2,'pairing matrix')
        # Each right-hand label appears once across all left-hand people.
        # Only rows capable of reaching the threshold can affect this count.
        equal = []
        greater = []
        for i,a in enumerate(people):
            for j,b in enumerate(people):
                if lookup[a,b]==threshold:
                    equal.append((i,j))
                if lookup[a,b]>threshold:
                    greater.append((i,j))
        n = factorial(len(people))
        lo = le = 0
        if not (equal or greater):
            lo = le = n
        else:
            for perm in permutations(range(len(people))):
                if any(perm[i]==j for i,j in greater):
                    continue
                le += 1
                if not any(perm[i]==j for i,j in equal):
                    lo += 1
        total *= n
        below *= lo
        at_most *= le
    return dict(total=total,below=below,ties=at_most-below,above=total-at_most,
                exact_tail=round((total-below)/total,9))
