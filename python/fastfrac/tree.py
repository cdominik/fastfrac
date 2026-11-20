# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Merge-tree helpers: hierarchy levels, cluster lookup, navigation.

Every node of a cluster-cluster merge tree owns a contiguous index range of the
final monomer array. "Level L" = the clusters that exist after L merge rounds
(level 0 = the initial subclusters; a cluster carried over unchanged counts at
every level until it merges)."""
import numpy as np


class Hierarchy:
    def __init__(self, run):
        t = run.tree
        self.run = run
        self.n_nodes = len(t)
        self.start = t[:, 1].astype(np.int64) - 1
        self.count = t[:, 2].astype(np.int64)
        self.child_a = t[:, 3].astype(np.int64) - 1          # -1: leaf
        self.child_b = t[:, 4].astype(np.int64) - 1
        self.round = t[:, 5].astype(int)
        self.parent = np.full(self.n_nodes, -1, dtype=np.int64)
        inner = np.nonzero(self.child_a >= 0)[0]
        self.parent[self.child_a[inner]] = inner
        two = inner[self.child_b[inner] >= 0]           # child_b = -1: grown by single monomers
        self.parent[self.child_b[two]] = two
        self.max_level = int(self.round.max())
        self._cache = {}

    def nodes_at(self, level):
        """Node indices (0-based) of the clusters at this level, sorted by start index."""
        if level in self._cache:
            return self._cache[level]
        r, p = self.round, self.parent
        prnd = np.where(p >= 0, r[np.maximum(p, 0)], 10 ** 9)
        act = np.nonzero((r <= level) & (prnd > level))[0]
        act = act[np.argsort(self.start[act])]
        self._cache[level] = act
        return act

    def groups(self, level):
        """Group index per monomer (position in nodes_at(level), by start), and the nodes."""
        act = self.nodes_at(level)               # sorted by start, together they tile 0..N-1
        g = np.repeat(np.arange(len(act), dtype=np.int64), self.count[act])
        return g, act

    def node_of(self, monomer, level):
        """The cluster at this level that contains the monomer (0-based node index)."""
        act = self.nodes_at(level)
        i = np.searchsorted(self.start[act], monomer, side='right') - 1
        return int(act[i])

    def node_slice(self, k):
        return slice(int(self.start[k]), int(self.start[k] + self.count[k]))

    def info(self, k):
        t = self.run.tree[k]
        cols = self.run.tree_columns
        d = {c: t[i] for i, c in enumerate(cols)}
        d['index'] = k
        d['parent'] = int(self.parent[k])
        d['children'] = (int(self.child_a[k]), int(self.child_b[k])) if self.child_a[k] >= 0 else None
        d['grown_by_monomers'] = bool(self.child_a[k] >= 0 and self.child_b[k] < 0)
        return d

    def subtree(self, k):
        """Tree rows of node k and all its descendants, renumbered so the cluster
        stands alone (ids 1.., start relative to the cluster, k becomes the root)."""
        t = self.run.tree
        keep, stack = [], [k]
        while stack:
            j = stack.pop()
            keep.append(j)
            if self.child_a[j] >= 0:
                stack.append(int(self.child_a[j]))
            if self.child_b[j] >= 0:
                stack.append(int(self.child_b[j]))
        keep = np.array(sorted(keep))                    # children before parents, root last
        new = {int(j): i + 1 for i, j in enumerate(keep)}
        sub = t[keep].copy()
        s0 = self.start[k]
        sub[:, 0] = np.arange(1, len(keep) + 1)
        sub[:, 1] = sub[:, 1] - s0
        for col in (3, 4):
            sub[:, col] = [new.get(int(v) - 1, 0) if v > 0 else 0 for v in sub[:, col]]

        return sub
