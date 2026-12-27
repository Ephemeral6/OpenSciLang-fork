# Can six colors cover the plane?

## Background

Color every point on an infinite sheet of paper so that any two points exactly one metre apart have different colors. Seven colors suffice. Will six do? A second challenge is to draw a finite set of points that defeats every five-coloring.

This is the Hadwiger–Nelson problem. Take one metre as the unit of length. Joining every pair of points at distance one gives a unit-distance graph. The ends of each edge must have different colors. Color classes need not be connected, measurable or periodic.

[De Grey (2018)](https://arxiv.org/abs/1804.02385) gave a finite graph requiring more than four colors. A [2026 preprint](https://github.com/openai/math/tree/main/preprints/The-Euclidean-plane-is-not-five-colorable-September-23-2026) and its [Lean formalization](https://github.com/openai/math/blob/main/lean/OAI/Geometry/PlaneColoring/Five.lean) give a lower bound of six colors for the plane. The [problem tracker](https://teorth.github.io/optimizationproblems/constants/27a.html) records an independent replay. By the de Bruijn–Erdős theorem, failure of five colors implies that some finite set witnesses that failure. The proof above does not list such a set.

## Goals

Construct a six-coloring of the entire plane or prove that six colors also fail. An independent direction is to exhibit a finite point set that has no five-coloring and reduce its size.

## Criteria

- **The whole plane.** A six-coloring must cover every point, assign all boundaries and intersections, and exclude every same-color pair at distance one. Periodic constructions must also cover pairs in different copies. A finite unit-distance graph with no six-coloring would rule out six colors for the plane.
- **Finite point sets.** Supply exact coordinates of distinct points, the unit edges used and a checkable proof that five colors fail. A claim of exactly six colors also requires a valid six-coloring. Such a graph alone cannot decide whether six colors cover the plane.
- **Bounded searches.** Limit conclusions to the families, sizes and parameters checked. Timeouts and floating-point distances near one cannot establish impossibility.

## Open problems

1. **Start with four points.** Take $(0,0)$, $(1,0)$, $(1/2,\sqrt{3}/2)$ and $(1/2,-\sqrt{3}/2)$. List all unit edges. Verify that two colors fail and that the last two points must share a color in every three-coloring. Remove the edge between the first two points and test the constraint again.
2. **Find stronger constraints.** Join small graphs along shared vertices or edges. Mark two vertices and require equal or different colors in turn. For a fixed palette, find a construction permitting only one case. Give a coloring for the feasible case and a proof for the other.
3. **Check a candidate independently.** Recompute unit edges from coordinates. For each claimed impossibility, independently check the encoding as a Boolean satisfiability problem and the proof of unsatisfiability. If a coloring works, publish the color of each vertex.
4. **Test a plane coloring.** For a proposed periodic pattern, first prove which translated copies need checking. Analyze the distances attained by each pair of same-color regions. If an endpoint of the distance range is one, check which region owns the boundary.

## Sources

The four-point example and task descriptions in this record are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Generate the graph directly from the coordinates. The papers and formalization above are references. When reusing third-party graphs, code or proof files, give their versions, sources and licenses.

## Requirements

Describe point construction, coordinate representation, the unit-distance test and coloring rules. Distinguish exhibiting one coloring from excluding all colorings. Preserve checkable inputs, software versions, parameters and verification steps for computational proofs. AI can search and test instances. Exact geometry, completeness of searches and deductions about the plane require independent review.
