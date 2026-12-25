"""
Unrolled 2D Tonnetz lattice geometry (universal cover Z^2).

Because the 12-tone Tonnetz is a torus, plotting it on a fixed 12-node rectangle
causes progressions to wrap around with messy lines. Instead, we lift every P/L/R
path onto the infinite triangular plane Z^2 where each rewrite step is an exact
geometric reflection across the shared edge:

    v_new = v_keep_1 + v_keep_2 - v_old
"""

import math

from theory import RewriteStep, Triad

GridPoint = tuple
SQRT3_OVER_2 = math.sqrt(3.0) / 2.0


def grid_pc(u, v):
    """
    Map integer lattice coordinate (u, v) to a pitch class in Z_12.
      (+1,  0) -> +7 semitones (perfect fifth)
      ( 0, +1) -> +4 semitones (major third)
      (+1, -1) -> +3 semitones (minor third)
    """
    return (7 * u + 4 * v) % 12


def grid_to_xy(u, v):
    """Convert triangular lattice coordinates (u, v) to Euclidean (x, y)."""
    return (u + 0.5 * v, SQRT3_OVER_2 * v)


class LatticeTriangle:
    """A triad placed at three concrete vertices on the unrolled Z^2 Tonnetz."""

    def __init__(self, triad, vertices, is_waypoint=True):
        self.triad = triad
        self.vertices = vertices
        self.is_waypoint = is_waypoint

    @property
    def xy_vertices(self):
        return [grid_to_xy(u, v) for (u, v) in self.vertices]

    @property
    def centroid(self):
        pts = self.xy_vertices
        return (sum(p[0] for p in pts) / 3.0, sum(p[1] for p in pts) / 3.0)

    def __setattr__(self, name, value):
        if hasattr(self, name):
            raise AttributeError("LatticeTriangle instances are immutable")
        object.__setattr__(self, name, value)

    def __eq__(self, other):
        return isinstance(other, LatticeTriangle) and (
            self.triad,
            self.vertices,
            self.is_waypoint,
        ) == (
            other.triad,
            other.vertices,
            other.is_waypoint,
        )

    def __hash__(self):
        return hash((self.triad, self.vertices, self.is_waypoint))


def initial_triangle(triad):
    """
    Place the starting triad near the origin (0, 0).
      - Major triads point UP:   (u, v), (u+1, v), (u, v+1)
      - Minor triads point DOWN: (u, v), (u+1, v), (u+1, v-1)
    """
    # Find the lattice point closest to the origin with pitch class == triad.root
    candidates = [
        (u, v)
        for u in range(-6, 7)
        for v in range(-2, 3)
        if grid_pc(u, v) == triad.root
    ]
    u0, v0 = min(candidates, key=lambda p: p[0] ** 2 + p[1] ** 2)

    if triad.quality == "M":
        verts = ((u0, v0), (u0 + 1, v0), (u0, v0 + 1))
    else:
        verts = ((u0, v0), (u0 + 1, v0), (u0 + 1, v0 - 1))

    return LatticeTriangle(triad=triad, vertices=verts, is_waypoint=True)


def lift_path(start, steps):
    """
    Lift a sequence of P/L/R rewrite steps onto Z^2 as edge-adjacent triangle flips.
    """
    triangles = [initial_triangle(start)]

    for step in steps:
        prev = triangles[-1]
        # Find the unique vertex whose pitch class is moving, and reflect it across the other two
        moving = [v for v in prev.vertices if grid_pc(*v) == step.moved_from]
        fixed = [v for v in prev.vertices if grid_pc(*v) != step.moved_from]
        if len(moving) != 1 or len(fixed) != 2:
            raise RuntimeError(f"Geometry mismatch at step {step.describe()}")

        old_v = moving[0]
        f1, f2 = fixed
        new_v = (f1[0] + f2[0] - old_v[0], f1[1] + f2[1] - old_v[1])

        if grid_pc(*new_v) != step.moved_to:
            raise RuntimeError(
                f"Reflection pitch mismatch: got pc {grid_pc(*new_v)}, expected {step.moved_to}"
            )

        triangles.append(
            LatticeTriangle(
                triad=step.target,
                vertices=(f1, f2, new_v),
                is_waypoint=step.is_waypoint,
            )
        )

    return triangles


def local_lattice_window(triangles, pad=1):
    """
    Build the background Tonnetz nodes and edges tightly framing `triangles`.
    """
    us = [u for tri in triangles for (u, _) in tri.vertices]
    vs = [v for tri in triangles for (_, v) in tri.vertices]
    u_min, u_max = min(us) - pad, max(us) + pad
    v_min, v_max = min(vs) - pad, max(vs) + pad

    nodes = [
        (u, v) for u in range(u_min, u_max + 1) for v in range(v_min, v_max + 1)
    ]
    node_set = set(nodes)
    edges = []
    # Three edge directions of the triangular Tonnetz: fifth, major third, minor third
    for u, v in nodes:
        for du, dv in ((1, 0), (0, 1), (1, -1)):
            nbr = (u + du, v + dv)
            if nbr in node_set:
                edges.append(((u, v), nbr))

    return nodes, edges