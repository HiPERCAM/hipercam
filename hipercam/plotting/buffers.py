"""
Growable column storage for time-series data, used by the backends to hold
light-curve points without repeated list -> array conversions.
"""

import numpy as np

__all__ = ("SeriesData",)


class SeriesData:
    """Columns t, f, fe (float64) and symb (int16) that can be appended to
    efficiently, trimmed at the start, and viewed as numpy arrays. Also
    tracks whether t is monotonically non-decreasing, which allows faster
    range look-ups, and how many points have been trimmed from the start
    (ntrimmed: local index i is point ntrimmed + i of all appended)."""

    def __init__(self, capacity=1024):
        self._n = 0
        self._t = np.empty(capacity)
        self._f = np.empty(capacity)
        self._fe = np.empty(capacity)
        self._s = np.empty(capacity, dtype=np.int16)
        self.monotonic = True
        self.ntrimmed = 0

    def __len__(self):
        return self._n

    @property
    def t(self):
        return self._t[: self._n]

    @property
    def f(self):
        return self._f[: self._n]

    @property
    def fe(self):
        return self._fe[: self._n]

    @property
    def symb(self):
        return self._s[: self._n]

    def _grow(self, need):
        cap = len(self._t)
        if need <= cap:
            return
        while cap < need:
            cap *= 2
        for name in ("_t", "_f", "_fe", "_s"):
            old = getattr(self, name)
            new = np.empty(cap, dtype=old.dtype)
            new[: self._n] = old[: self._n]
            setattr(self, name, new)

    def append(self, t, f, fe, symb):
        t = np.atleast_1d(np.asarray(t, dtype=float))
        m = len(t)
        if m == 0:
            return
        f = np.broadcast_to(np.asarray(f, dtype=float), (m,))
        fe = np.broadcast_to(np.asarray(fe, dtype=float), (m,))
        symb = np.broadcast_to(np.asarray(symb), (m,))
        if self.monotonic and (
            (self._n and t[0] < self._t[self._n - 1]) or (m > 1 and np.any(np.diff(t) < 0))
        ):
            self.monotonic = False
        self._grow(self._n + m)
        sl = slice(self._n, self._n + m)
        self._t[sl] = t
        self._f[sl] = f
        self._fe[sl] = fe
        self._s[sl] = symb
        self._n += m

    def clear(self):
        self._n = 0
        self.monotonic = True
        self.ntrimmed = 0

    def set(self, t, f, fe, symb):
        self.clear()
        self.append(t, f, fe, symb)

    def trim(self, tmin):
        """Removes points with t < tmin."""
        if self._n == 0:
            return
        if self.monotonic:
            k = int(np.searchsorted(self.t, tmin, side="left"))
            if k == 0:
                return
            n = self._n - k
            for name in ("_t", "_f", "_fe", "_s"):
                arr = getattr(self, name)
                arr[:n] = arr[k : self._n]
            self._n = n
            self.ntrimmed += k
        else:
            keep = self.t >= tmin
            if keep.all():
                return
            n = int(keep.sum())
            for name in ("_t", "_f", "_fe", "_s"):
                arr = getattr(self, name)
                arr[:n] = arr[: self._n][keep]
            self.ntrimmed += self._n - n
            self._n = n
            self.monotonic = bool(n < 2 or np.all(np.diff(self.t) >= 0))

    def visible_slice(self, x1, x2):
        """Index slice covering x1 <= t <= x2 (with one point margin) if t is
        monotonic, otherwise the whole range."""
        if not self.monotonic or self._n == 0:
            return slice(0, self._n)
        t = self.t
        i1 = max(0, int(np.searchsorted(t, x1, side="left")) - 1)
        i2 = min(self._n, int(np.searchsorted(t, x2, side="right")) + 1)
        return slice(i1, i2)
