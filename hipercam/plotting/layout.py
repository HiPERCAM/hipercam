"""
Panel layout helpers shared by all backends.
"""

__all__ = ("grid_shape", "grid_position")


def grid_shape(n, nx):
    """Number of panels (nx, ny) needed to show n panels nx across."""
    nx = max(1, int(nx))
    ny = n // nx if n % nx == 0 else n // nx + 1
    return nx, max(1, ny)


def grid_position(index, nx):
    """(column, row) of panel number 'index' (0-based), filling rows first
    from the top-left, as PGPLOT's pgsubp does. Both are 0-based with row 0
    at the top."""
    return index % nx, index // nx
