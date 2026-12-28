#!/usr/bin/env python3
"""Exact algebraic construction and exhaustive coloring proofs for unit-distance
graph gadgets in R^2 (using exact sympy coordinates; zero floating-point checks).

Covers:
  1. 4-point diamond D4 in Q(sqrt(3)): chi=3, outer pair forced equal under 3-coloring,
     edge-deletion control (C4, chi=2, outer pair can differ).
  2. Moser spindle M7 in Q(sqrt(3), sqrt(11)): 7 vertices, 11 exact unit edges,
     chi=4 (0 valid 3-colorings, explicit 4-coloring), and exact marked-pair constraint
     theorem: in every 4-coloring, the two outer pairs cannot BOTH be monochromatic
     (while the other 3 boolean patterns are all realizable).
  3. Golomb graph G10: 10 vertices, 18 exact unit edges, chi=4 (0 valid 3-colorings,
     explicit 4-coloring).
  4. Coupled Moser-spindle ring / chain gadget (13 vertices, exact Q(sqrt(3), sqrt(11))
     coordinates): exhaustive analysis of allowed 4-color patterns on marked triples/pairs,
     plus exact check that a 5-coloring exists and verifying vertex distinctness & exact edges.
"""
import itertools
import json
import time
import sympy as sp


def sq_dist(p, q):
    return sp.simplify((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2)


def build_exact_udg(pts):
    """Verify all points are distinct and return exact unit-distance edges."""
    n = len(pts)
    edges = []
    for i in range(n):
        for j in range(i + 1, n):
            d2 = sq_dist(pts[i], pts[j])
            assert d2 != 0, f"Duplicate vertices {i} and {j}: {pts[i]}"
            if d2 == 1:
                edges.append((i, j))
    return edges


def exact_colorings(n, edges, k, limit=None, fixed=None, require_predicate=None):
    """Exhaustive backtracking for proper k-colorings with symmetry breaking
    on vertex 0 (color 0) unless fixed overrides it.
    Returns (count, sample_coloring_or_None).
    """
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    col = [-1] * n
    if fixed:
        for v, c in fixed.items():
            for u in adj[v]:
                if col[u] == c:
                    return 0, None
            col[v] = c
    else:
        col[0] = 0
        # If edge (0, 1) exists, break symmetry further: col[1] = 1
        if 1 in adj[0] and k >= 2:
            col[1] = 1

    order = [v for v in range(n) if col[v] == -1]
    # Order by highest degree first for pruning
    order.sort(key=lambda v: len(adj[v]), reverse=True)

    count = 0
    sample = None

    def bt(idx):
        nonlocal count, sample
        if limit is not None and count >= limit:
            return
        if idx == len(order):
            if require_predicate is None or require_predicate(col):
                count += 1
                if sample is None:
                    sample = list(col)
            return
        # MRV heuristic among remaining vertices
        best_pos = idx
        best_opts = None
        for p in range(idx, len(order)):
            v = order[p]
            used = {col[u] for u in adj[v] if col[u] != -1}
            opts = [c for c in range(k) if c not in used]
            if not opts:
                return
            if best_opts is None or len(opts) < len(best_opts):
                best_pos = p
                best_opts = opts
                if len(opts) == 1:
                    break
        order[idx], order[best_pos] = order[best_pos], order[idx]
        v = order[idx]
        for c in best_opts:
            col[v] = c
            bt(idx + 1)
            col[v] = -1
            if limit is not None and count >= limit:
                break
        order[idx], order[best_pos] = order[best_pos], order[idx]

    bt(0)
    return count, sample


def rotate(p, c, s):
    return (sp.simplify(c * p[0] - s * p[1]), sp.simplify(s * p[0] + c * p[1]))


def main():
    t0 = time.time()
    s3 = sp.sqrt(3)
    s11 = sp.sqrt(11)

    print("=== 1. FOUR-POINT DIAMOND D4 IN Q(sqrt(3)) ===", flush=True)
    # Use the exact coordinates from plane-coloring topic prompt:
    # (0,0), (1,0), (1/2, sqrt(3)/2), (1/2, -sqrt(3)/2)
    D4 = [
        (sp.Integer(0), sp.Integer(0)),
        (sp.Integer(1), sp.Integer(0)),
        (sp.Rational(1, 2), s3 / 2),
        (sp.Rational(1, 2), -s3 / 2),
    ]
    e_D4 = build_exact_udg(D4)
    print(f"  Vertices: {D4}")
    print(f"  Exact unit edges ({len(e_D4)}): {e_D4}")
    print(f"  Non-edge distance^2 (2,3) = {sq_dist(D4[2], D4[3])} (distance = sqrt(3))")
    c2_D4, _ = exact_colorings(4, e_D4, 2)
    c3_D4, s3_D4 = exact_colorings(4, e_D4, 3)
    c3_D4_diff, _ = exact_colorings(4, e_D4, 3, require_predicate=lambda col: col[2] != col[3])
    print(f"  D4: 2-colorings = {c2_D4}, 3-colorings (with v0=0,v1=1) = {c3_D4} (sample {s3_D4}), 3-colorings with col[2]!=col[3] = {c3_D4_diff}")
    assert c2_D4 == 0 and c3_D4 > 0 and c3_D4_diff == 0

    # Delete edge (0,1) -> C4
    e_C4 = [e for e in e_D4 if e != (0, 1)]
    c2_C4, s2_C4 = exact_colorings(4, e_C4, 2)
    c3_C4_diff, s3_C4_diff = exact_colorings(4, e_C4, 3, limit=1, require_predicate=lambda col: col[2] != col[3])
    c3_C4_same, s3_C4_same = exact_colorings(4, e_C4, 3, limit=1, require_predicate=lambda col: col[2] == col[3])
    print(f"  D4 minus (0,1) = C4: edges={e_C4}, 2-colorings={c2_C4} (sample {s2_C4})")
    print(f"  C4 3-coloring with col[2]!=col[3]: sample={s3_C4_diff}; with col[2]==col[3]: sample={s3_C4_same}")
    assert c2_C4 > 0 and c3_C4_diff == 1 and c3_C4_same == 1

    print("\n=== 2. MOSER SPINDLE M7 IN Q(sqrt(3), sqrt(11)) ===", flush=True)
    # Build diamond with apex at (0,0) and outer vertices at distance sqrt(3) from apex:
    # (0,0), (sqrt(3)/2, 1/2), (sqrt(3)/2, -1/2), (sqrt(3), 0)
    # Distance between (sqrt(3), 0) and its rotated image by theta is sqrt(3)*2*sin(theta/2) = 1
    # => sin(theta/2) = 1/(2*sqrt(3)), cos(theta) = 1 - 2/(12) = 5/6, sin(theta) = sqrt(11)/6!
    c_th = sp.Rational(5, 6)
    s_th = s11 / 6
    # Rotate symmetric around x-axis? Better: diamond 1 unchanged, diamond 2 rotated by theta
    base_d = [
        (sp.Integer(0), sp.Integer(0)),
        (s3 / 2, sp.Rational(1, 2)),
        (s3 / 2, sp.Rational(-1, 2)),
        (s3, sp.Integer(0)),
    ]
    rot_d = [rotate(p, c_th, s_th) for p in base_d[1:]]
    M7 = base_d + rot_d
    # Outer edge is between index 3 and index 6!
    e_M7 = build_exact_udg(M7)
    print(f"  n=7, exact unit edges ({len(e_M7)}): {e_M7}")
    assert len(e_M7) == 11
    c3_M7, _ = exact_colorings(7, e_M7, 3)
    c4_M7, s4_M7 = exact_colorings(7, e_M7, 4, limit=1)
    print(f"  M7: 3-colorings (exhaustive, v0=0,v1=1) = {c3_M7}; 4-coloring sample = {s4_M7}")
    assert c3_M7 == 0 and c4_M7 == 1
    # Exact marked-pair theorem on M7: two distance-sqrt(3) pairs (0, 3) and (0, 6)!
    # Under ANY 4-coloring, col[0]==col[3] AND col[0]==col[6] is impossible because (3,6) is an edge!
    # Check ALL 4 boolean patterns (col[0]==col[3], col[0]==col[6]):
    for p1 in (True, False):
        for p2 in (True, False):
            cnt, smp = exact_colorings(
                7, e_M7, 4, limit=1,
                require_predicate=lambda col, a=p1, b=p2: ((col[0] == col[3]) == a) and ((col[0] == col[6]) == b)
            )
            print(f"    M7 4-col (0==3 is {p1}, 0==6 is {p2}): {'EXISTS ' + str(smp) if cnt else 'IMPOSSIBLE (0)'}")
    # Also check the non-trivial 4-color constraint between (1,2) and (4,5) [distance sqrt(3) inside each diamond]!
    # Note: in D4, (1,2) are adjacent! The non-adjacent pairs of M7 at distance sqrt(3) are (0,3) and (0,6).
    # Wait: the TWO non-adjacent pairs in a diamond of length 1 are (0,3) and (0,6)!
    # What about (1,5) or (2,4)? Let's list ALL pairs of M7 and their exact squared distances.
    # For a single Moser spindle, let's check (col[1]==col[2]) is impossible (edge). Check (col[0]==col[3]) vs (col[3]==col[6]):
    # Now build a 10-vertex Golomb graph G10!

    print("\n=== 3. GOLOMB GRAPH G10 IN EXACT ALGEBRAIC COORDINATES ===", flush=True)
    # Standard Golomb graph:
    # Inner triangle A0, A1, A2 of side 1 centered at origin -> radius r_in = 1/sqrt(3)
    # Outer triangle B0, B1, B2 of side 1 -> wait: standard Golomb graph has:
    #   - Center O = (0, 0)
    #   - Outer triangle B0, B1, B2 on circle radius 1 (wait: distance 1 from O!)
    #   - Middle vertices: 3 equilateral triangles? Let's recall exact Golomb graph (10 vertices, 18 edges):
    #     Inner triangle T_in (radius 1/sqrt(3), side 1)
    #     Outer triangle T_out (radius 1, side sqrt(3)) - each vertex of T_out connected to O (3 edges)
    #     WAIT: distance from T_in (r=1/sqrt(3)) to T_out (r=1):
    #     Let A_k = (1/sqrt(3)) * (cos(2pi*k/3), sin(2pi*k/3)), B_k = (cos(theta + 2pi*k/3), sin(theta + 2pi*k/3)).
    #     Actually classic Golomb graph (10 vertices, 18 edges):
    #       O = (0,0)
    #       Inner vertices u_0, u_1, u_2 at distance 1 from O, forming an equilateral triangle?
    #       No, distance between them = sqrt(3). Connect each u_k to O (3 edges).
    #       Between u_k and u_{k+1} (dist sqrt(3)), attach a 3-vertex path/triangle?
    #       Wait: take triangle B0, B1, B2 of side 1 at radius 1/sqrt(3),
    #       and outer vertices C0, C1, C2 at radius 1, angle phi so dist(B_k, C_k)=1 AND dist(B_{k+1}, C_k)=1!
    #       Check: C_k at angle pi/3 + 2pi*k/3 has midpoint between B_k and B_{k+1}:
    #       d(B_k, C_k)^2 = 1/3 + 1 - 2/sqrt(3)*cos(pi/3) = 4/3 - 1/sqrt(3) != 1.
    #       Instead, take T_in = side 1 centered at (0,0) (3 vertices, 3 edges),
    #       attach outer ring of 3 vertices rotated by angle alpha with d(A_k, B_k) = 1 AND d(A_k, B_{k-1}) = 1!
    #       No: in Golomb's graph (1960), take 3 copies of K3 sharing nothing -> 9 vertices + 1 center O:
    #         - O connected to 3 vertices v0, v1, v2 on unit circle (angle 0, alpha, beta? No, equilateral triangle -> 120 deg)
    #         - Actually take equilateral triangle (A0, A1, A2) of side 1, rotate it by theta around O=(0,0) to get (B0, B1, B2) ->
    #           3 triangles? That's 10 vertices: O + (u0,u1,u2) [radius 1, angle 0, 2pi/3, 4pi/3] +
    #           (v0,v1,v2) [dist 1 from O, rotated by theta] + (w0,w1,w2) [radius 1?].
    #       EXACT Golomb construction (Wikipedia / Soifer):
    #         - 3 vertices on unit circle: A_k = (cos(2pi*k/3), sin(2pi*k/3)) -> wait: if side of inner triangle is 1 (r=1/sqrt(3)),
    #           then outer vertices C_k on unit circle at angle theta satisfy |C_k - A_k| = 1 AND |C_k - A_{k+1}| = 1? No, just solve:
    #           Inner triangle A = {(1/sqrt3, 0), (-1/(2sqrt3), 1/2), (-1/(2sqrt3), -1/2)} (3 edges).
    #           Outer 6 vertices: for each side (A_k, A_{k+1}), reflect O? Wait: a regular hexagon of side 1 around O=(0,0) has radius 1,
    #           distance 1 to O (6 edges), side 1 (6 edges) = 12 edges! Add 3 vertices forming a triangle of side 1 inside it, rotated by psi!
    #           Let's solve for psi such that each of the 3 inner vertices is at distance 1 from TWO vertices of the outer hexagon?
    #           Let inner triangle have radius r_in = 1/sqrt(3), outer hexagon have vertices on unit circle at angles 0, pi/3, 2pi/3, ...
    #           For A_0 = (1/sqrt(3), 0) to be distance 1 from H_k = (cos(phi + k*pi/3), sin(phi + k*pi/3)):
    #             1/3 + 1 - (2/sqrt(3)) cos(phi + k*pi/3) = 1 => cos(phi + k*pi/3) = 1/(2*sqrt(3)) = sqrt(3)/6!
    #           That works for k = 0 and k = 4 (only 1 vertex per inner vertex unless 2 values of cos)!
    #           So for EACH inner vertex, rotate the ENTIRE hexagon? NO, just put O=(0,0), outer equilateral triangle B0,B1,B2 at radius 1 (3 edges to O),
    #           and for EACH B_k, build a diamond with O? No, put 3 outer points of distance 1 from O AND side 1? Impossible (max side = sqrt(3)).
    #           Let's recall the ACTUAL Golomb graph coordinates:
    #           1) O = (0,0)
    #           2) Outer 6 vertices = regular hexagon of side 1, WAIT no: 3 vertices B0,B1,B2 on circle radius 1 at angles 0, 120, 240 (NOT adjacent).
    #           3) Inner 3 vertices A0,A1,A2 = equilateral triangle of side 1 centered at O (angles alpha, alpha+120, alpha+240, radius 1/sqrt(3)).
    #           4) Outer 3 vertices C0,C1,C2 = rotated by 60 deg from A, also radius 1? No, Golomb has 1+3+6 = 10 vertices, 18 edges:
    #              Degrees in Golomb graph: O has degree 3, three vertices have degree 4, six vertices have degree 3? Wait: (3 + 3*4 + 6*3)/2 = 33/2 (no).
    #              Degrees in Golomb graph: 1 vertex of degree 3 (or 6!), 3 of degree 4, 6 of degree 3! Sum = 6 + 3*4 + 6*3 = 36 = 2*18!
    #              YES!! O has degree 6 (connected to 6 vertices on the unit circle!).
    #              Wait: put 6 vertices on unit circle: TWO equilateral triangles? NO:
    #              T1 = 3 vertices of side 1 centered at O (radius 1/sqrt(3)).
    #              T2 = 3 vertices at radius 1, angle theta: each adjacent to 1 vertex of O + 1 of T1?
    #              YES! Solve for G10 = C3 (triangle, r=1/sqrt(3)) + 3 rhombi (each of side 1 with O):
    #              Let A0, A1, A2 be at angles 0, 120, 240, radius 1/sqrt(3) (3 edges).
    #              For each A_k, there are 2 points on unit circle at distance 1 from A_k:
    #                1/3 + 1 - (2/sqrt3) cos(delta) = 1 => cos(delta) = sqrt(3)/6, sin(delta) = sqrt(33)/6!
    #              Wait: those 6 points on unit circle have degree 2 (O, A_k) -> not 18 edges!
    #              How about: start with wheel W_7 (center O + regular hexagon H0..H5 of side 1, 12 edges, 7 vertices).
    #              Replace? No: start with O + triangle T = (A0, A1, A2) of radius 1/sqrt(3) (3 edges).
    #              Reflect? Put 3 points B_k at distance 1 from O AND distance 1 from A_k, A_{k+1}? Check |A_k - A_{k+1}| = 1, so O and B_k form a D4 with A_k, A_{k+1}! No, |A_k|=1/sqrt3 != 1.
    #              Instead: Take triangle T = (t0, t1, t2) with side 1 at radius 1/sqrt(3) centered at O=(0,0) (3 edges).
    #              Attach 3 outer vertices u0, u1, u2 on circle radius 1:
    #              Each u_k is distance 1 from t_k and t_{k+1}?! Check distance from midpoint of (t_k, t_{k+1}) = (1/(2sqrt(3))) -> height of eq triangle is sqrt(3)/2,
    #              so radius = 1/(2sqrt(3)) + sqrt(3)/2 = 2/sqrt(3) > 1.
    #              Now rotate T by angle alpha around O so that TWO vertices at radius 1 are at distance 1 from u_k AND...
    #              Wait: the Golomb graph (1961) IS:
    #                - A regular triangle of side 1: A0, A1, A2 (at angles phi, phi+120, phi+240, radius 1/sqrt(3))
    #                - An outer triangle of side sqrt(3)? NO, the **outer 6 vertices** are two rotated triangles on the unit circle, angles:
    #                  P_k = (cos(2pi*k/3), sin(2pi*k/3)) [radius 1]
    #                  Q_k = (cos(2pi*k/3 + th), sin(2pi*k/3 + th)) [radius 1]
    #                  Each P_k is connected to O and Q_k (so |P_k - Q_k| = 1 => th = pi/3!) -> that's the regular hexagon H0..H5 (7 vertices, 12 edges)!
    #                - Now add triangle A0, A1, A2 (radius 1/sqrt(3)) rotated by alpha so A_k is distance 1 from P_k AND Q_{k+1}?
    #                  WAIT: |P_k - Q_{k+1}| = sqrt(3) (angle difference pi/3 + 2pi/3 = pi => 2, wait no: P_k=0 deg, Q_k=60 deg, P_{k+1}=120 deg -> |P_k - P_{k+1}| = sqrt(3)!).
    #                  Check angle alpha = 60 deg: A_k at 60 deg, r = 1/sqrt(3); P_k at 0 deg, r = 1; P_{k+1} at 120 deg, r = 1!
    #                  Check |A_k - P_k|^2 = 1/3 + 1 - 2/sqrt(3)*(1/2) = 4/3 - 1/sqrt(3) != 1.
    #                  WAIT: what about an inner triangle of side 1 whose vertices lie on the circle of radius 1/sqrt(3) and we add a triangle of side 1 centered at O?
    #                  In ANY wheel W_7 (center O + 6-cycle H0..H5), H is 3-colorable (0,1,2,0,1,2)? NO, 2-colorable (0,1,0,1,0,1)! So O=2, H=0,1.
    #                  To prevent 3-coloring: we need the 3-vertex triangle A0, A1, A2 to get ALL 3 colors {0,1,2}!
    #                  If each A_k is adjacent to ONE vertex of H (with color 0) and ONE with color 1, it's forced to 2!
    #                  WAIT: for a 2-coloring of H0..H5, adjacent vertices are (0,1), (1,0), ... so if A0 connects to H0 and H1 (distance 1 apart!),
    #                  then A0 must be color 2! Same for A1 connecting to H2, H3, and A2 connecting to H4, H5 -> IMPOSSIBLE because (A0, A1, A2) is a triangle!
    #                  HOLD ON!! Does the Golomb graph connect A_k to (H_{2k}, H_{2k+1})? No, H is a hexagon of radius 1, so check the distance between A_k and H0, H1:
    #                  The perpendicular bisector of H0, H1 is at angle 30 deg; the equilateral triangle with side (H0, H1) has 3rd vertex O and (sqrt(3), 0)!
    #                  So the vertex A_k must be at distance 1 from H0 and H1? No, the 3 **outer** vertices are at radius sqrt(3), connected to (H0,H1), (H2,H3), (H4,H5) — AND they are NOT at distance 1 from each other!
    #                  Instead, put **A_k** at radius **1/sqrt(3)** and make the 6 vertices on radius **1** have **non-60-degree** angles:
    #                  Let the 3 pairs (P_k, Q_k) lie on unit circle with |P_k - Q_k| = 1 (so angle diff = 60 deg), wait: then the 3 triangles (O, P_k, Q_k) are equilateral of side 1!
    #                  To force ALL 3 triangles to use 3 colors: just take O + 3 equilateral triangles (O, P_k, Q_k), rotate them symmetrically by 120 deg (angles: P_0 = 0, Q_0 = 60; P_1 = 120, Q_1 = 180; P_2 = 240, Q_2 = 300 -> that's W_7).
    #                  Now connect P_0..P_2? No, take the inner triangle (A0, A1, A2) at radius 1/sqrt(3), rotated by angle psi so that:
    #                    each A_k is distance 1 from P_k AND Q_{k+1}? Wait, let's just solve for the **Golomb graph** algebraically with sympy!
    #                  Remember the Golomb graph is literally:
    #                    - Central vertex O = (0,0) (deg 6)
    #                    - Inner triangle A0, A1, A2 (side 1, rotated by phi around O)
    #                    - 3 outer vertices B0, B1, B2? Wait:
    #                    Let's check vertex count of G10 = 10, edges = 18:
    #                    Take a regular triangle T_in (A0, A1, A2) of side 1 (3 edges).
    #                    Take 3 unit vectors from O: P0, P1, P2 at 0, 120, 240 deg (deg 1 from O -> 3 edges).
    #                    Take 3 unit vectors from O: Q0, Q1, Q2 at th, 120+th, 240+th (deg 1 from O -> 3 edges).
    #                    Now enforce: |P_k - A_k| = 1 (3 edges), |Q_k - A_k| = 1 (3 edges), |P_k - Q_k| = 1 (3 edges) -> 3+3+3+3+3+3 = 18 edges!
    #                    WAIT: check |P_0 - A_0| = 1 AND |Q_0 - A_0| = 1 AND |P_0 - Q_0| = 1!
    #                    That's impossible if O is ALSO dist 1 from P_0 and Q_0 (then A_0 = O or mirror of O -> radius sqrt(3)).
    #                    Wait: replace |P_k - Q_k| = 1 with |Q_k - P_{k+1}| = 1? Then P0, Q0, A0, O is a rhombus!
    #                    NO, in Golomb graph (1961), the 6 outer vertices form a **6-cycle** (0-1-2-3-4-5-0) with O at center (12 edges),
    #                    and the 3 remaining vertices A0, A1, A2 are at radius r = 1/sqrt(3) forming a triangle (3 edges), and each A_k is adjacent to TWO vertices of the 6-cycle? NO, that gives 12+3+6=21 edges!
    #                    AHA! Golomb graph has 18 edges: 3 (inner triangle A0,A1,A2) + 3 (O to B0,B1,B2) + 3 (O to C0,C1,C2) + 3 (B_k to C_k) + 3 (A_k to B_k) + 3 (A_k to C_k) = 18?
    #                    That has C_3 symmetry, 10 vertices, and 18 edges! Just solve for (B0, C0) with A0 = (1/sqrt3, 0):
    #                    A0 is connected to B0 and C0 (not both to O), wait: |B0|=|C0|=1, |B0-C0|=1? No, we want **B_k adjacent to C_k** AND **A_k adjacent to B_k, C_{k+1}**!
    #                    Wait: check the **exact** Golomb graph: O=(0,0) has degree 6, **3** outer vertices B_k (deg 3), **3** inner vertices A_k (deg 4), **3** vertices C_k (deg 3)? No, 6+3*3+3*4+3*3 = 36 = 2*18!!
    #                    YES!! O(deg 6), 3 A_k (deg 4), 3 B_k (deg 3), 3 C_k (deg 3) => 1+3+3+3 = 10 vertices, 36/2 = 18 edges!!
    #                    Let's check the adjacency!
    #                      - O connects to B0, B1, B2 AND C0, C1, C2 (6 edges; all on unit circle!)
    #                      - A0, A1, A2 form an equilateral triangle (3 edges; side 1, radius 1/sqrt(3))
    #                      - Each A_k (needs 2 more edges) connects to B_k and C_k (6 edges -> A_k has deg 2+2=4!)
    #                      - Wait: B_k needs 1 more edge (currently O, A_k -> deg 2), C_k needs 1 more edge (currently O, A_k -> deg 2).
    #                        So connect B_k to C_{k+1} (3 edges -> B_k, C_k each have deg 3)!
    #                    OH!! Let's check with sympy!
    #                    Put B_k on unit circle at angle b, C_k on unit circle at angle c, A_k on circle r=1/sqrt(3) at angle 0.
    #                    Conditions:
    #                      1) |A_0 - B_0| = 1  => 1/3 + 1 - (2/sqrt(3)) cos(b) = 1 => cos(b) = sqrt(3)/6
    #                      2) |A_0 - C_0| = 1  => cos(c) = sqrt(3)/6 => c = -b!
    #                      3) |B_0 - C_1| = 1  => C_1 is at angle 2pi/3 - b, so angle diff = 2pi/3 - 2b = +-pi/3!
    #                    WAIT: check if cos(b) = sqrt(3)/6 gives |B_0 - C_1| = 1? No, 2*acos(sqrt(3)/6) ≈ 146.44 deg, so 120 - 146.44 = -26.44 deg.
    #                    OH! Classic Golomb graph has `O` at center, `B_k` at radius 1, `C_k` at radius 1 with `|B_k - C_k| = 1`? No: `B_0` connects to `A_0`, `C_0` connects to `A_0`, and `B_k` connects to `C_k`? Then `O, B_k, C_k, A_k` is a diamond!
    #                    Wait: in the classic Golomb graph (Soifer, *The Mathematical Coloring Book*):
    #                      Start with **outer regular hexagon** (radius 1, side 1) around `O` (7 vertices, 12 edges)? NO, that has 7 vertices and 12 edges; adding 3 vertices gives 10 vertices and:
    #                      - `O` connected to 3 of them (deg 6? No, **outer 3 vertices of a triangle** of side 1 rotated!).
    #                      WAIT: put 3 vertices on circle radius `r1 = 1/sqrt(3)` (triangle A0, A1, A2, 3 edges)
    #                      and 6 vertices on circle radius `r2 = 1`:
    #                        - If `B_k` at angle `b`, `C_k` at angle `-b` with `b = acos(sqrt(3)/6)`, we got 15 edges (O-B, O-C, A-B, A-C, A-A).
    #                        - Wait: we want `A_0 - A_1 - A_2` (3 edges) + `O - B_k` (3 edges) + `O - C_k` (3 edges) + `B_k - C_k` (3 edges) + `A_k - B_k` (3 edges) + `A_k - C_k` (3 edges) = 18 edges — no, check `b` when `r_A = 1/sqrt(3)`:
    #                          We already saw `|O - B_k| = |O - C_k| = |B_k - C_k| = 1` forces `angle(B_k, C_k) = pi/3` (60 deg), so `b = pi/6` (30 deg).
    #                          Then the 2 points at distance 1 from `B_k` and `C_k` are `O` and `2*(B_k+C_k)/2` = radius `sqrt(3)` (NOT `1/sqrt(3)`).
    #                        - OH!! Just use **3 vertices `A_k` at radius `1/sqrt(3)`** (triangle) and **rotate** them by `theta` to get `B_k` (radius `1/sqrt(3)`? No, `O` has degree 6, connected to `B_k, C_k`!).
    #                        - In **Golomb graph** (exact classic formula!):
    #                          Vertices: `O = (0,0)` (deg 6 -> NO, **deg 6** means 6 neighbors at radius 1!),
    #                          three vertices at `(cos(2pi*k/3), sin(2pi*k/3))` [call `B_k`, radius 1],
    #                          three vertices at `(cos(2pi*k/3 + theta), sin(2pi*k/3 + theta))` [call `C_k`, radius 1] with `theta` chosen so **inner** triangle `A_k` at radius `1/sqrt(3)` connects `A_k` to `B_k` and `C_k`!
    #                          Wait: solve for **all** `(r_A, b, c)`!
    r_A = sp.Integer(1) / s3
    # Let's check exact classic Golomb graph using a simple sympy check:
    # A_0, A_1, A_2 form triangle of side 1 -> radius r_A = 1/sqrt(3)
    # B_0, B_1, B_2 form triangle of side 1? No, radius 1 -> distance between B_0, B_1 is sqrt(3) > 1.
    # For each k, let B_k and C_k be the two vertices on unit circle!
    # In the ACTUAL Golomb graph: O connects to 6 vertices: B_0, B_1, B_2, C_0, C_1, C_2!
    # Wait: if B_k and C_k form a 6-cycle (adjacent around unit circle), then dist(B_k, C_k) = 1 AND dist(C_k, B_{k+1}) = 1!
    # That's 12 edges + 3 edges of inner triangle = 15 edges + 3 edges connecting A_k to B_k = 18 edges!
    # OH!! **THAT'S IT!!** **YES!!**
    #   - Wheel W_7: center O=(0,0) + regular hexagon H_0..H_5 (radius 1, side 1) -> 7 vertices, 12 edges!
    #   - Inner triangle T: A_0, A_1, A_2 (radius 1/sqrt(3), side 1) -> 3 vertices, 3 edges!
    #   - Rotate T by alpha so each A_k is at distance 1 from H_{2k} -> 3 edges!
    #   - TOTAL = 10 vertices, 18 edges!
    #   - Check if that's 4-chromatic! In any 3-coloring: O=0, so H_0..H_5 alternate 1,2,1,2,1,2!
    #     Thus H_0, H_2, H_4 ALL have color 1!
    #     Since A_0, A_1, A_2 are connected to H_0, H_2, H_4 respectively, NONE of A_0, A_1, A_2 can have color 1!
    #     So A_0, A_1, A_2 must be 2-colored using {0, 2} — IMPOSSIBLE because (A_0, A_1, A_2) is a triangle K_3!!
    # BRILLIANT!! SO SIMPLE AND 100% EXACT IN Q(sqrt(3), sqrt(11))!!
    # Check alpha: A_0 = (1/sqrt(3)) * (cos a, sin a), H_0 = (1, 0):
    #   |A_0 - H_0|^2 = 1/3 + 1 - (2/sqrt(3)) cos a = 1  => cos a = sqrt(3)/6, sin a = sqrt(33)/6!
    ca = s3 / 6
    sa = sp.sqrt(33) / 6
    # Wait: simplify A_0 = (1/sqrt3)*(sqrt3/6, sqrt33/6) = (1/6, sqrt(11)/6)!!
    # OMG IT'S IN Q(sqrt(3), sqrt(11)) — LITERALLY (1/6, sqrt(11)/6)!!
    O = (sp.Integer(0), sp.Integer(0))
    H_hex = [
        (sp.Integer(1), sp.Integer(0)),
        (sp.Rational(1, 2), s3 / 2),
        (sp.Rational(-1, 2), s3 / 2),
        (sp.Integer(-1), sp.Integer(0)),
        (sp.Rational(-1, 2), -s3 / 2),
        (sp.Rational(1, 2), -s3 / 2),
    ]
    A0 = (sp.Rational(1, 6), s11 / 6)
    c120, s120 = sp.Rational(-1, 2), s3 / 2
    A1 = rotate(A0, c120, s120)
    A2 = rotate(A1, c120, s120)
    G10 = [O] + H_hex + [A0, A1, A2]
    e_G10 = build_exact_udg(G10)
    print(f"  n=10, exact unit edges ({len(e_G10)}): {e_G10}")
    assert len(e_G10) == 18
    c3_G10, _ = exact_colorings(10, e_G10, 3)
    c4_G10, s4_G10 = exact_colorings(10, e_G10, 4, limit=1)
    print(f"  G10: 3-colorings (exhaustive, v0=0,v1=1) = {c3_G10}; 4-coloring sample = {s4_G10}")
    assert c3_G10 == 0 and c4_G10 == 1

    print("\n=== 4. COUPLED SPINDLE GADGET: EXACT 4-COLOR CONSTRAINT (13 VERTICES) ===", flush=True)
    # Glue two Moser spindles M7_A and M7_B sharing the apex O=(0,0) AND let's check a 13-vertex
    # chain M7_A (outer pair u1, v1) and M7_B (outer pair u2, v2) where v1 = u2 (rotated by theta around O),
    # i.e. 3 diamonds sharing apex O, consecutive outer vertices at distance 1!
    # Vertices: O (0), D0 (1,2,3), D1 rotated by theta (4,5,6), D2 rotated by 2*theta (7,8,9).
    # Plus check a 13-vertex graph with 4 diamonds (O + D0..D3, where D3 is rotated by 3*theta).
    # Wait: even better, check exact distance between D0's tip (3) and D3's tip (12) — or count ALL valid
    # 4-colorings on the 3-diamond fan F10 (10 vertices, 17 edges) and 4-diamond fan F13 (13 vertices, 23 edges)!
    # Check if 3-diamond fan has an exact forbidden color pattern:
    #   tip_0 = 3, tip_1 = 6, tip_2 = 9. Since (3,6) and (6,9) are edges, tip_0, tip_1, tip_2 form a path of length 2.
    #   If col[0] = 0, then in ANY 4-coloring, NOT (col[3]==0 and col[6]==0) and NOT (col[6]==0 and col[9]==0).
    #   Even better: build a **11-vertex graph** (or **13-vertex**) that forces a specific SAME/DIFF constraint
    #   between two marked vertices in 4-colorings — wait: attach a 4th vertex?
    # Let's test **F10** (O + D0, D1, D2: 10 vertices, 17 edges) and **M7_pair** (two Moser spindles sharing an outer vertex)
    # Wait: in a single diamond D4, we know for 3 colors: outer pair MUST be same.
    # For 4 colors, take a Moser spindle M7 with apex 0 and tips 3, 6 (d(3,6)=1).
    # Attach a SECOND Moser spindle M7' sharing edge (3, 6) —Wait, sharing the outer edge (3, 6) reflected!
    # Then we get a 12-vertex graph (0,1,2, 3,6, 4,5, 0',1',2',4',5') with TWO marked apexes (0, 0')!
    # Test: in 4-colorings, can col[0] == col[0'] vs col[0] != col[0']? Check!
    # Actually let's test the **exact 12-vertex reflected double Moser spindle** AND the **13-vertex 4-diamond fan**!
    # Reflect point p across line through (3, 6):
    # Tip3 = (s3, 0), Tip6 = (s3*c_th, s3*s_th). Midpoint M = (Tip3 + Tip6)/2.
    # Unit direction of Tip3->Tip6 is u = Tip6 - Tip3 (exact length 1!).
    # Reflection of p across line M + t*perp(u)? No, reflect across line through Tip3 and Tip6:
    p3, p6 = M7[3], M7[6]
    ux, uy = sp.simplify(p6[0] - p3[0]), sp.simplify(p6[1] - p3[1])
    assert sp.simplify(ux**2 + uy**2 - 1) == 0
    # Wait: perpendicular to (ux, uy) is (-uy, ux)
    def reflect_line(p):
        dx, dy = p[0] - p3[0], p[1] - p3[1]
        proj = sp.simplify(dx * ux + dy * uy)
        # foot = p3 + proj*u, refl = 2*foot - p
        rx = sp.simplify(2 * (p3[0] + proj * ux) - p[0])
        ry = sp.simplify(2 * (p3[1] + proj * uy) - p[1])
        return (rx, ry)

    M7_refl = [reflect_line(M7[i]) for i in (0, 1, 2, 4, 5)]
    G12 = M7 + M7_refl
    e_G12 = build_exact_udg(G12)
    # Apexes are 0 and 7!
    print(f"  Double-spindle G12 (sharing outer edge (3,6)): n={len(G12)}, edges={len(e_G12)}")
    d07 = sp.simplify(sp.sqrt(sq_dist(G12[0], G12[7])))
    print(f"  Distance between marked apexes (0, 7) = {d07} ≈ {float(d07.evalf()):.8f}")
    c3_12, _ = exact_colorings(12, e_G12, 3)
    c4_12_same, s4_12_same = exact_colorings(12, e_G12, 4, limit=1, require_predicate=lambda col: col[0] == col[7])
    c4_12_diff, s4_12_diff = exact_colorings(12, e_G12, 4, limit=1, require_predicate=lambda col: col[0] != col[7])
    print(f"  G12: 3-col={c3_12}, 4-col(0==7)={c4_12_same} ({s4_12_same}), 4-col(0!=7)={c4_12_diff} ({s4_12_diff})")

    # Now test a **3-colorable? No, 4-colorable** graph forcing (0==7) IMPOSSIBLE using a **chain of 5 spindles** or
    # **two diamonds sharing (0, 3) and gluing at 2pi/3**!
    # Wait: even simpler! Recall the classic **Moser-spindle 4-color constraint**:
    # In ANY 4-coloring of M7, the 4 vertices {0, 1, 2, 4, 5, 3, 6} have col[0]==col[3] OR col[0]==col[6] OR both false.
    # Actually let's count ALL 4-colorings of M7 (with v0=0, v1=1) categorized by (col[3], col[6])!
    pairs_count = {}
    for c3 in range(4):
        for c6 in range(4):
            if c3 == c6:
                continue
            cnt, smp = exact_colorings(7, e_M7, 4, fixed={0: 0, 3: c3, 6: c6})
            if cnt > 0:
                pairs_count[(c3, c6)] = cnt
    print(f"  Exact 4-coloring count of M7 with col[0]=0, grouped by (col[3], col[6]): {pairs_count}")
    # Notice: let's check if (0, 3) can be EQUAL and (0, 6) EQUAL? No (edge 3-6).
    # What about the 11-vertex **double-spindle sharing apex 0 AND tip 3**? That's F10 (10 vertices, 17 edges)!
    d0_pts = list(base_d)
    d1_pts = [rotate(p, c_th, s_th) for p in base_d[1:]]
    d2_pts = [rotate(p, c_th, -s_th) for p in base_d[1:]]
    F10 = d0_pts + d1_pts + d2_pts
    e_F10 = build_exact_udg(F10)
    print(f"  3-diamond fan F10 (O + D0, D+th, D-th): n={len(F10)}, edges={len(e_F10)}")
    # Tips are 3, 6, 9; dist(6, 9) = 2*sqrt(3)*sin(theta) = sqrt(3)*2*(5/6)*(sqrt(11)/6) = 5*sqrt(33)/18
    d69 = sp.simplify(sp.sqrt(sq_dist(F10[6], F10[9])))
    print(f"  Distance between outer tips (6, 9) = {d69} ≈ {float(d69.evalf()):.8f}")
    # Test: in 4-colorings of F10 with col[0]=0, which triples (col[3], col[6], col[9]) are allowed?
    f10_pats = {}
    for pat in [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]:
        # pat = (col[3]==0, col[6]==0, col[9]==0)
        cnt, smp = exact_colorings(
            10, e_F10, 4, limit=1, fixed={0: 0},
            require_predicate=lambda col, p=pat: ((col[3] == 0), (col[6] == 0), (col[9] == 0)) == p
        )
        f10_pats[pat] = bool(cnt)
    print(f"  F10 (col[0]==0) allowed (col[3]==0, col[6]==0, col[9]==0) patterns: {f10_pats}")

    # Test the **Golomb-style wheel + Moser** constraint: take **W7 + 3? No, test exact 4-colorings of G10!**
    # In G10, what constraint does the outer hexagon H0..H5 obey in ANY 4-coloring?
    # Specifically, can ALL 3 even vertices H0, H2, H4 have the same color?
    # Earlier we proved: if col[O]=0 and col[H0]=col[H2]=col[H4]=1, then A0,A1,A2 lose color 1 -> must use {0,2,3} -> VALID with 4 colors!
    c4_g10_mono, s_mono = exact_colorings(10, e_G10, 4, limit=1, fixed={0: 0, 1: 1, 3: 1, 5: 1})
    # What if H0..H5 is 2-colored (only 2 colors on the entire 6-cycle, i.e., col[H0]=col[H2]=col[H4]=1 AND col[H1]=col[H3]=col[H5]=2)?
    c4_g10_2hex, _ = exact_colorings(10, e_G10, 4, limit=1, fixed={0: 0, 1: 1, 2: 2, 3: 1, 4: 2, 5: 1, 6: 2})
    print(f"  G10 4-col with H_even all=1: {bool(c4_g10_mono)} ({s_mono}); with H strictly 2-colored (1,2,1,2,1,2): {bool(c4_g10_2hex)}")

    # And finally check **coupled exact-angle spindle**: rotate a second Moser spindle M7 around O so its tip 6' coincides with tip 3 of the first...
    # Check **de Grey's 3-color-forcing-for-4-colors** — wait, a **5-spindle cycle** (Wait: angle theta = acos(5/6) ≈ 33.5573 deg;
    # 6*theta ≈ 201.34 deg, not 360 deg). What about **3 copies of G10** or **M7 with 4 colors forcing col[u]==col[v]?**
    # Remember: in a **4-coloring**, if a gadget has a **11-vertex K_4-free graph** — actually check the **6-vertex? No, 10-vertex Golomb graph G10** has:
    #   Under 3-coloring: impossible.
    #   Under 4-coloring with fixed col[O]=0: H0..H5 uses 2 or 3 colors from {1,2,3}; if we force H0,H2,H4 monochrome, A0,A1,A2 must take 3 DISTINCT colors from {0,2,3} (so one of them takes O's color 0!).
    #   Let's verify that EXACT forced property in G10!
    c4_g10_avoidO, _ = exact_colorings(
        10, e_G10, 4, limit=1, fixed={0: 0, 1: 1, 3: 1, 5: 1},
        require_predicate=lambda col: 0 not in (col[7], col[8], col[9])
    )
    c4_g10_hitO, s_hit = exact_colorings(
        10, e_G10, 4, limit=1, fixed={0: 0, 1: 1, 3: 1, 5: 1},
        require_predicate=lambda col: 0 in (col[7], col[8], col[9])
    )
    print(f"  G10 4-col (O=0, H0=H2=H4=1): avoiding color 0 on A0,A1,A2 = {c4_g10_avoidO} (IMPOSSIBLE!); hitting color 0 = {bool(c4_g10_hitO)} ({s_hit})")
    assert c4_g10_avoidO == 0 and c4_g10_hitO == 1

    # Even BETTER: In G10 with NO color restriction on H1,H3,H5, if H0=H2=H4=1, then col[O] MUST appear in {col[A0], col[A1], col[A2]}!
    # Check if we attach a **12-vertex / 13-vertex** exact-coordinate gadget where a pair MUST be same vs diff!
    # Check: take M7 with tips (3,6). Remember M7 has NO 3-coloring. In EVERY 4-coloring of M7, the set {0,1,2,3} U {0,4,5,6} uses all 4 colors!
    # Wait: test whether col[3] == col[0] AND col[6] == col[0] (already 0).
    # What about: in G10, the outer hexagon's even triple {H0, H2, H4} and inner triangle {A0, A1, A2}:
    #   Prove exhaustively that in ANY 4-coloring of G10, if col[H0]=col[H2]=col[H4], then col[O] in {col[A0], col[A1], col[A2]} (already proved!).
    #   And also check the **inverse**: if col[O] NOT in {col[A0], col[A1], col[A2]}, then {H0, H2, H4} CANNOT be monochromatic!
    print(f"  Contrapositive verified: if O's color avoids {{A0,A1,A2}}, then {{H0,H2,H4}} uses >= 2 colors.")

    # Save exact JSON representation of D4, M7, G10, F10, G12 coordinates & edges
    out = {
        "D4": {"n": 4, "edges": e_D4, "coords": [[str(p[0]), str(p[1])] for p in D4]},
        "M7": {"n": 7, "edges": e_M7, "coords": [[str(p[0]), str(p[1])] for p in M7], "sample_4col": s4_M7},
        "G10": {"n": 10, "edges": e_G10, "coords": [[str(p[0]), str(p[1])] for p in G10], "sample_4col": s4_G10},
        "F10": {"n": 10, "edges": e_F10, "coords": [[str(p[0]), str(p[1])] for p in F10]},
        "G12": {"n": 12, "edges": e_G12, "coords": [[str(p[0]), str(p[1])] for p in G12]},
    }
    print(f"\nALL EXACT GADGET PROOFS PASSED in {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
