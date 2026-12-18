"""Generators for common dot-array topologies.

Dots are ordered row-major; that order is the tensor-product order. Positions
are in nm with ``spacing`` between nearest neighbours. ``material="GaAs"`` (any id
from ``qdraw.materials.available()``) sets every dot's g from that material and
records it on the device; otherwise dots get ``g``.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence

from .device import Coupling, Device, Dot


def _dots(positions: Mapping[str, tuple[float, float]], g) -> list[Dot]:
    return [Dot(id=k, position=p, g=g) for k, p in positions.items()]


def from_edges(
    positions: Mapping[str, tuple[float, float]],
    edges: Sequence[tuple[str, str]],
    J: float | Sequence[float] = 0.0,
    *,
    g: float = 2.0,
    magnetic_field=(0.0, 0.0, 0.0),
    material: str | None = None,
    name: str = "custom",
) -> Device:
    """Arbitrary graph from dot positions and an edge list (J scalar or one per edge)."""
    js = [float(J)] * len(edges) if isinstance(J, (int, float)) else [float(x) for x in J]
    if len(js) != len(edges):
        raise ValueError("need one J per edge")
    couplings = [Coupling(dots=e, J=j) for e, j in zip(edges, js)]
    device = Device(_dots(positions, g), couplings, magnetic_field, name)
    if material is not None:
        from .materials import apply
        apply(device, material)                    # g of every dot from the material
    return device


def chain(
    n: int,
    J: float = 0.0,
    *,
    spacing: float = 100.0,
    periodic: bool = False,
    g: float = 2.0,
    magnetic_field=(0.0, 0.0, 0.0),
    material: str | None = None,
) -> Device:
    """Linear chain d0 - d1 - ... - d(n-1), optionally closed into a ring."""
    if n < 1:
        raise ValueError("n must be >= 1")
    pos = {f"d{k}": (k * spacing, 0.0) for k in range(n)}
    edges = [(f"d{k}", f"d{k + 1}") for k in range(n - 1)]
    if periodic and n > 2:
        edges.append((f"d{n - 1}", "d0"))
    return from_edges(pos, edges, J, g=g, magnetic_field=magnetic_field, material=material,
                      name=f"{'ring' if periodic else 'chain'}-{n}")


def square(
    rows: int,
    cols: int,
    J: float = 0.0,
    *,
    spacing: float = 100.0,
    periodic: bool = False,
    g: float = 2.0,
    magnetic_field=(0.0, 0.0, 0.0),
    material: str | None = None,
) -> Device:
    """Square lattice with dots d{r}_{c}."""
    pos = {f"d{r}_{c}": (c * spacing, r * spacing) for r in range(rows) for c in range(cols)}
    edges = []
    for r in range(rows):
        for c in range(cols):
            if c + 1 < cols or (periodic and cols > 2):
                edges.append((f"d{r}_{c}", f"d{r}_{(c + 1) % cols}"))
            if r + 1 < rows or (periodic and rows > 2):
                edges.append((f"d{r}_{c}", f"d{(r + 1) % rows}_{c}"))
    return from_edges(pos, edges, J, g=g, magnetic_field=magnetic_field, material=material,
                      name=f"square-{rows}x{cols}")


def ladder(
    n_rungs: int,
    J_leg: float = 0.0,
    J_rung: float = 0.0,
    *,
    spacing: float = 100.0,
    g: float = 2.0,
    magnetic_field=(0.0, 0.0, 0.0),
    material: str | None = None,
) -> Device:
    """Two-leg ladder: legs along x (J_leg), rungs along y (J_rung)."""
    dev = square(2, n_rungs, 0.0, spacing=spacing, g=g, magnetic_field=magnetic_field, material=material)
    for c in dev.couplings:
        (ra, _), (rb, _) = (d[1:].split("_") for d in c.dots)
        c.J = J_rung if ra != rb else J_leg
    dev.name = f"ladder-{n_rungs}"
    return dev


def triangular(
    rows: int,
    cols: int,
    J: float = 0.0,
    *,
    spacing: float = 100.0,
    g: float = 2.0,
    magnetic_field=(0.0, 0.0, 0.0),
    material: str | None = None,
) -> Device:
    """Triangular lattice; odd rows are shifted by half a spacing."""
    h = spacing * math.sqrt(3) / 2
    pos = {f"d{r}_{c}": ((c + 0.5 * (r % 2)) * spacing, r * h)
           for r in range(rows) for c in range(cols)}
    edges = []
    for r in range(rows):
        for c in range(cols):
            if c + 1 < cols:
                edges.append((f"d{r}_{c}", f"d{r}_{c + 1}"))
            if r + 1 < rows:
                for cc in ((c - 1, c) if r % 2 == 0 else (c, c + 1)):
                    if 0 <= cc < cols:
                        edges.append((f"d{r}_{c}", f"d{r + 1}_{cc}"))
    return from_edges(pos, edges, J, g=g, magnetic_field=magnetic_field, material=material,
                      name=f"triangular-{rows}x{cols}")


def set_field_gradient(device: Device, gradient, *, axis: str = "x") -> Device:
    """Set each dot's local field to ``gradient * (position - centroid)`` along ``axis``.

    ``gradient`` is a 3-vector in T/nm (e.g. (0, 0, 1e-4) for a 0.1 mT/nm
    micromagnet gradient of B_z). Returns the same device for chaining.
    """
    k = {"x": 0, "y": 1}[axis]
    coords = [d.position[k] for d in device.dots]
    centre = sum(coords) / len(coords)
    gx, gy, gz = (float(v) for v in gradient)
    for d, x in zip(device.dots, coords):
        d.local_field = (gx * (x - centre), gy * (x - centre), gz * (x - centre))
    return device
