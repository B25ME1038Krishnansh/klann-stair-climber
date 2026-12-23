#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Klann-linkage STAIR CLIMBER - kinematic verification + parametric STL generator
================================================================================
KDOM (Kinematics & Dynamics of Machines) project helper.

What it does
  1. Forward kinematics over a full crank revolution for
       (a) the ratio set exactly as originally specified  -> proves it LOCKS
       (b) the corrected stair-climber synthesis          -> full 360 deg mobility
     Prints Grashof check, lock intervals, transmission angles, branch-continuity,
     foot-locus step height (dY), stride (dX), stance stroke, lift, duty.
  2. Clash / Z-layer analysis (capsule model of every link + pin keep-outs).
  3. Builds 2-D link profiles with shapely, extrudes them with trimesh and exports
       klann_stair_climber_assembled.stl   one leg, theta = 45 deg, Z-layered
       klann_stair_climber_print_plate.stl every part flat on Z = 0
       parts/*.stl                         every part separately (print orientation)
       foot_locus.csv  (+ klann_locus.png if matplotlib is installed)

Install
  pip install numpy shapely "trimesh[easy]" matplotlib
  (trimesh needs a polygon triangulator - mapbox-earcut or manifold3d - both are
   installed by trimesh[easy]; matplotlib is optional)

Run
  python klann_stair_climber.py --out klann_out

Kinematic model / conventions (all lengths normalised to crank = 1, scaled by L_CRANK)
  O1 crank pivot (origin), O2 lower-rocker pivot, O3 upper-rocker pivot (frame)
  A  crank pin            |O1A| = L1
  B  lower-rocker pin     |AB|  = L2 (coupler, proximal)   |O2B| = L4 (lower rocker)
  W  wrist / knee pin     |BW|  = L3, interior angle A-B-W = beta (coupler is ternary A-B-W)
  C  upper-rocker pin     |O3C| = L5 (upper rocker)        |CW|  = L6 (upper leg)
  F  foot tip             |WF|  = L7, interior angle C-W-F = knee (leg is ternary C-W-F)
  Assembly branches are fixed (SIDE_B, SIDE_C); with a Grashof crank-rocker and
  transmission angles bounded away from 0/180 deg no branch switch can occur.
  F is the centre of the R6 toe radius, so the ground-contact envelope is the F-locus
  offset by 6 mm (same shape, same stroke/lift).
"""

import argparse
import math
import os
import sys

import numpy as np

try:
    from shapely.geometry import LineString, MultiPolygon, Point
    from shapely.ops import unary_union
    from shapely import affinity
except ImportError:
    sys.exit("shapely is required:  pip install shapely")
try:
    import trimesh
except ImportError:
    sys.exit('trimesh is required:  pip install "trimesh[easy]"')

# =============================================================================
# 1. PARAMETERS
# =============================================================================
L_CRANK = 22.0          # mm  - every normalised ratio is multiplied by this
STAIR_H = 35.0          # mm  - riser height
STAIR_D = 60.0          # mm  - tread depth
TILT_DEG = 20.0         # deg - locus tilt magnitude, "nose-up toward travel"
TRAVEL_DIR = -1         # the leg reaches toward -X in this pivot layout -> walk toward -X
                        # nose-up toward -X == clockwise == R(-20 deg) in math convention
LIFT_REQ = 1.8          # required vertical foot travel, x L_crank
MU_MIN = 30.0           # deg - minimum acceptable transmission angle
FLAT_TOL = 0.10         # x L_crank (= 2.2 mm) - stance flatness band

# Ratio set exactly as originally specified (knee angle was not given; it does not
# affect mobility, the value below is only used so that the solver is complete).
USER_SPEC = dict(name="ORIGINAL SPEC (as given)",
                 O2=(-1.35, -0.45), O3=(-0.85, 1.45),
                 L1=1.00, L2=2.15, L3=1.80, beta=165.0,
                 L4=1.30, L5=1.75, L6=2.20, L7=3.60, knee=144.5)

# Corrected stair-climber synthesis.  O3, L3, L5, L6, L7 are kept exactly as specified;
# O2, L2, L4, beta and knee were re-synthesised by a constrained search that minimises
# deviation from the original spec subject to: full rotation, mu >= 32 deg in both
# loops, dY >= 2.1, lift >= 1.85, flat stroke >= 3.0 (x crank), simple (non-crossing) locus.
DESIGN = dict(name="CORRECTED STAIR-CLIMBER DESIGN",
              O2=(-1.87, -0.69), O3=(-0.85, 1.45),
              L1=1.00, L2=1.83, L3=1.80, beta=167.0,
              L4=1.35, L5=1.75, L6=2.20, L7=3.60, knee=144.5)

SIDE_B = -1   # B lies to the right of A->O2   (Klann-patent assembly mode)
SIDE_C = +1   # C lies to the left  of W->O3
BEND_B = -1   # coupler bends clockwise at B   (rotate u_AB by -(180-beta))
BEND_W = -1   # foot direction = u_WC rotated by -knee

# ---- 3-D / CAD ----------------------------------------------------------------
T_LINK = 6.0            # mm moving-link thickness
T_FRAME = 8.0           # mm frame thickness
W_LINK = 12.0           # mm link width (stadium)
R_LINK = W_LINK / 2.0
HOLE_D = 4.2            # mm through-hole (M4 + clearance)
FRAME_BOSS_R = 9.0      # mm frame boss radius around O1/O2/O3
COUPLER_FILLET = 3.0    # mm concave fillet at coupler bend
LEG_FILLET = 4.0        # mm concave fillet at the knee
SHIN_SAGITTA = 0.15     # curved-shin sagitta / chord  (C-shaped concave front)
SPACER_OD = 8.0         # mm spacer for joints that jump over a layer
LAYER_GAP = 0.5         # mm gap between Z layers (washer space)
CLEARANCE = 1.0         # mm minimum in-plane clearance between coplanar links
THETA_ASSY = 45.0       # deg crank angle of the assembled model
BED = (220.0, 220.0)    # mm printer bed for the print-plate layout
PLATE_GAP = 6.0         # mm spacing between parts on the plate
QS = 32                 # shapely quad_segs (arc resolution: 4*QS segments / circle)

MOVING = ["crank", "lower_rocker", "upper_rocker", "coupler", "leg"]
JOINTS = {"O1": ("frame", "crank"), "O2": ("frame", "lower_rocker"),
          "O3": ("frame", "upper_rocker"), "A": ("crank", "coupler"),
          "B": ("lower_rocker", "coupler"), "W": ("coupler", "leg"),
          "C": ("upper_rocker", "leg")}

# Z-layer plan.  Layers 0/1/2 follow the requested stack; the LEG moves to a new
# Layer 3 because coupler and leg are pinned together at W and therefore can never
# be coplanar.  The C pin jumps over Layer 2 using a printed spacer.
LAYER_PLAN = {"frame": 0, "crank": 1, "lower_rocker": 1, "upper_rocker": 1,
              "coupler": 2, "leg": 3}
REQUESTED_PLAN = {"crank": 1, "lower_rocker": 1, "upper_rocker": 1, "coupler": 2, "leg": 2}


def layer_z(n):
    """(z_bottom, z_top) of layer n.  0: 0-8, 1: 8.5-14.5, 2: 15-21, 3: 21.5-27.5"""
    if n == 0:
        return 0.0, T_FRAME
    z0 = T_FRAME + LAYER_GAP + (n - 1) * (T_LINK + LAYER_GAP)
    return z0, z0 + T_LINK


# =============================================================================
# 2. PLANAR KINEMATICS
# =============================================================================
def rot(p, a):
    c, s = math.cos(a), math.sin(a)
    return np.array([c * p[0] - s * p[1], s * p[0] + c * p[1]], dtype=float)


def cci(P0, r0, P1, r1, side):
    """Circle-circle intersection: X with |X-P0| = r0, |X-P1| = r1.
    side = +1 -> X left of P0->P1, -1 -> right.  None if the dyad cannot close."""
    d = P1 - P0
    L = math.hypot(d[0], d[1])
    if L < 1e-12:
        return None
    a = (L * L + r0 * r0 - r1 * r1) / (2.0 * L)
    h2 = r0 * r0 - a * a
    if h2 < 0.0:
        return None
    h = math.sqrt(h2)
    ex = d / L
    ey = np.array([-ex[1], ex[0]])
    return P0 + a * ex + side * h * ey


def angle_between(u, v):
    c = float(np.dot(u, v)) / (np.linalg.norm(u) * np.linalg.norm(v))
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


class KlannLeg:
    def __init__(self, p, tilt_deg):
        self.p = p
        self.tilt = math.radians(tilt_deg)
        self.O1 = np.zeros(2)
        self.O2 = rot(np.array(p["O2"], float), self.tilt)   # frame pivots rotated about O1
        self.O3 = rot(np.array(p["O3"], float), self.tilt)

    def solve(self, theta):
        """Returns (joints dict, 0) or (None, failing_loop)."""
        p = self.p
        A = p["L1"] * np.array([math.cos(theta), math.sin(theta)])
        B = cci(A, p["L2"], self.O2, p["L4"], SIDE_B)
        if B is None:
            return None, 1
        uAB = (B - A) / p["L2"]
        W = B + p["L3"] * rot(uAB, BEND_B * math.radians(180.0 - p["beta"]))
        C = cci(W, p["L6"], self.O3, p["L5"], SIDE_C)
        if C is None:
            return None, 2
        uWC = (C - W) / p["L6"]
        F = W + p["L7"] * rot(uWC, BEND_W * math.radians(p["knee"]))
        J = dict(O1=self.O1, O2=self.O2, O3=self.O3, A=A, B=B, W=W, C=C, F=F)
        J["mu1"] = angle_between(A - B, self.O2 - B)   # coupler / lower rocker
        J["mu2"] = angle_between(W - C, self.O3 - C)   # upper leg / upper rocker
        return J, 0


def grashof(p):
    g = math.hypot(*p["O2"])
    v = sorted([p["L1"], p["L2"], p["L4"], g])
    s, l, pq = v[0], v[3], v[1] + v[2]
    ok = s + l <= pq + 1e-12
    return dict(g=g, s=s, l=l, pq=pq, grashof=ok,
                crank_rocker=ok and abs(p["L1"] - s) < 1e-12)


def sweep(leg, n):
    th = np.arange(n) * 2.0 * math.pi / n
    sols, fails = [], []
    for t in th:
        J, f = leg.solve(t)
        sols.append(J)
        fails.append(f)
    return th, sols, np.array(fails)


def intervals(mask, th_deg):
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return []
    groups = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
    return [(th_deg[g[0]], th_deg[g[-1]]) for g in groups]


def cross2(u, v):
    return u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]


def self_intersections(P):
    n = len(P)
    Q = np.roll(P, -1, axis=0)
    cnt = 0
    for i in range(n):
        j = np.arange(i + 2, n)
        if i == 0:
            j = j[j != n - 1]
        if j.size == 0:
            continue
        a, b, c, d = P[i], Q[i], P[j], Q[j]
        d1, d2 = cross2(d - c, a - c), cross2(d - c, b - c)
        d3, d4 = cross2(b - a, c - a), cross2(b - a, d - a)
        cnt += int(np.count_nonzero((d1 * d2 < 0) & (d3 * d4 < 0)))
    return cnt


def stance_run(Q, tol):
    n = len(Q)
    imin = int(np.argmin(Q[:, 1]))
    qmin = Q[imin, 1]
    a = b = imin
    cnt = 1
    while cnt < n and Q[(a - 1) % n, 1] <= qmin + tol:
        a = (a - 1) % n
        cnt += 1
    while cnt < n and Q[(b + 1) % n, 1] <= qmin + tol:
        b = (b + 1) % n
        cnt += 1
    return a, b, [(a + k) % n for k in range(cnt)]


def locus_metrics(leg, th, sols):
    n = len(sols)
    F = np.array([s["F"] for s in sols])
    Q = np.array([rot(f, -leg.tilt) for f in F])          # stance frame (tilt removed)
    a, b, run = stance_run(Q, FLAT_TOL)
    _, _, run5 = stance_run(Q, 5.0 / L_CRANK)
    mu1 = np.array([s["mu1"] for s in sols])
    mu2 = np.array([s["mu2"] for s in sols])
    jumps = {}
    for k in ("B", "W", "C", "F"):
        P = np.array([s[k] for s in sols])
        jumps[k] = float(np.max(np.linalg.norm(np.roll(P, -1, axis=0) - P, axis=1)))
    xs, ys = F[run, 0], F[run, 1]
    slope = np.polyfit(xs, ys, 1)[0]
    dir_ccw = float(np.sign(Q[b, 0] - Q[a, 0]))           # foot motion in stance, CCW crank
    return dict(
        F=F, Q=Q, run=run, a=a, b=b,
        dX=float(np.ptp(F[:, 0])), dY=float(np.ptp(F[:, 1])),
        lift=float(np.ptp(Q[:, 1])), stroke=float(np.ptp(Q[run, 0])),
        duty=len(run) * 360.0 / n, duty5=len(run5) * 360.0 / n,
        stroke5=float(np.ptp(Q[run5, 0])),
        mu1=(float(mu1.min()), float(mu1.max())), mu2=(float(mu2.min()), float(mu2.max())),
        jumps=jumps, incline=math.degrees(math.atan(slope * TRAVEL_DIR)),
        dir_ccw=dir_ccw, selfx=self_intersections(F[:: max(1, n // 720)]),
        mid=(a + len(run) // 2) % n)


def mm(v):
    return v * L_CRANK


def report_spec(p, tilt, n):
    print("=" * 78)
    print(p["name"])
    print("=" * 78)
    g = grashof(p)
    print(f"  Loop 1 (O1-A-B-O2): crank {p['L1']:.3f}, coupler {p['L2']:.3f}, rocker {p['L4']:.3f},"
          f" ground |O1O2| {g['g']:.3f}")
    print(f"  Grashof: s+l = {g['s'] + g['l']:.3f}  vs  p+q = {g['pq']:.3f}  ->  "
          + ("GRASHOF CRANK-ROCKER" if g["crank_rocker"] else
             "Grashof but crank not shortest" if g["grashof"] else "NON-GRASHOF (crank cannot rotate fully)"))
    leg = KlannLeg(p, tilt)
    th, sols, fails = sweep(leg, n)
    thd = np.degrees(th)
    if not g["crank_rocker"]:
        # analytic lock zone of loop 1
        L1, L2, L4, G = p["L1"], p["L2"], p["L4"], g["g"]
        phi = math.degrees(math.atan2(leg.O2[1], leg.O2[0]))
        c_lo = (L1 * L1 + G * G - (L2 - L4) ** 2) / (2 * L1 * G)
        if c_lo < 1:
            half = math.degrees(math.acos(c_lo))
            print(f"  Analytic: |A-O2| < |L2-L4| = {abs(L2 - L4):.3f} whenever the crank is within"
                  f" +/-{half:.1f} deg of the O2 direction ({phi:.1f} deg)")
    n_fail = int(np.count_nonzero(fails))
    if n_fail:
        print(f"  RESULT: LOCKED at {n_fail}/{n} crank positions ({n_fail * 360.0 / n:.1f} deg of rotation)")
        for loop in (1, 2):
            iv = intervals(fails == loop, thd)
            if iv:
                print(f"    loop {loop} cannot close at: " + ", ".join(f"{a:.1f}-{b:.1f} deg" for a, b in iv))
        print("    loop 1 = crank/coupler/lower rocker, loop 2 = coupler-end W / leg / upper rocker")
        return leg, None
    M = locus_metrics(leg, th, sols)
    return leg, M


def print_design_metrics(leg, M, n):
    p = leg.p
    print(f"  RESULT: full 360 deg rotation, 0/{n} lock points (step {360.0 / n:.2f} deg)")
    print(f"  Transmission angle loop 1 (at B): {M['mu1'][0]:.1f} .. {M['mu1'][1]:.1f} deg")
    print(f"  Transmission angle loop 2 (at C): {M['mu2'][0]:.1f} .. {M['mu2'][1]:.1f} deg"
          f"   (limit {MU_MIN:.0f}..{180 - MU_MIN:.0f})")
    print("  Branch continuity, max joint jump per step [mm]: "
          + ", ".join(f"{k} {mm(v):.3f}" for k, v in M["jumps"].items())
          + "  -> no branch switching")
    print(f"  Foot-locus self-intersections: {M['selfx']}")
    print("  ---- foot tip F, chassis frame ----")
    print(f"  Stride length  dX = {M['dX']:.3f} x crank = {mm(M['dX']):7.2f} mm")
    print(f"  Step height    dY = {M['dY']:.3f} x crank = {mm(M['dY']):7.2f} mm"
          f"   (required > {LIFT_REQ:.1f} x crank = {mm(LIFT_REQ):.1f} mm: "
          f"{'PASS' if M['dY'] > LIFT_REQ else 'FAIL'})")
    print("  ---- stance frame (tilt removed) ----")
    print(f"  Lift normal to stance   = {mm(M['lift']):7.2f} mm   (riser H = {STAIR_H:.0f} mm: "
          f"{'PASS' if mm(M['lift']) > STAIR_H else 'FAIL'}, margin {mm(M['lift']) - STAIR_H:+.1f} mm)")
    print(f"  Flat stance stroke      = {mm(M['stroke']):7.2f} mm within a {mm(FLAT_TOL):.1f} mm band,"
          f" {M['duty']:.1f} deg of crank   (tread D = {STAIR_D:.0f} mm: "
          f"{'PASS' if mm(M['stroke']) >= STAIR_D else 'FAIL'})")
    print(f"  Stance stroke (5 mm band) = {mm(M['stroke5']):7.2f} mm over {M['duty5']:.1f} deg of crank")
    print(f"  Stance incline          = {M['incline']:.1f} deg nose-up toward travel (target {TILT_DEG:.0f})")
    travel_ccw = -M["dir_ccw"]
    drive = "COUNTER-CLOCKWISE" if travel_ccw == TRAVEL_DIR else "CLOCKWISE"
    print(f"  Drive the crank {drive} (viewed from +Z) to climb toward "
          f"{'-X' if TRAVEL_DIR < 0 else '+X'}; reversing the motor makes it a stair DEScender.")


# =============================================================================
# 3. CLASH / LAYER ANALYSIS  (capsule model, mm)
# =============================================================================
def arc_points(W, F, sag_ratio, bulge, n=64):
    """Circular arc from W to F, bulging to side `bulge` (+1 = left of W->F)."""
    W = np.asarray(W, float)
    F = np.asarray(F, float)
    c = float(np.linalg.norm(F - W))
    s = sag_ratio * c
    r = (c * c / 4.0 + s * s) / (2.0 * s)
    u = (F - W) / c
    nn = bulge * np.array([-u[1], u[0]])
    pts = []
    for t in np.linspace(0.0, 1.0, n + 1):
        xl = c * (t - 0.5)
        yl = math.sqrt(max(0.0, r * r - xl * xl)) - (r - s)
        pts.append(W + u * (c * t) + nn * yl)
    return pts


def shin_bulge_sign(leg, M):
    """Bulge the shin toward the REAR so that its FRONT face is concave (C-shape)."""
    J, _ = leg.solve(2.0 * math.pi * M["mid"] / len(M["F"]))
    rear = rot(np.array([-TRAVEL_DIR, 0.0]), leg.tilt)
    wf = J["F"] - J["W"]
    left = np.array([-wf[1], wf[0]])
    return 1 if float(np.dot(left, rear)) > 0 else -1


def joints_mm(J):
    return {k: J[k] * L_CRANK for k in ("O1", "O2", "O3", "A", "B", "W", "C", "F")}


def _pt_seg(p, a, b):
    abx, aby = b[0] - a[0], b[1] - a[1]
    L2 = abx * abx + aby * aby
    t = 0.0 if L2 == 0 else max(0.0, min(1.0, ((p[0] - a[0]) * abx + (p[1] - a[1]) * aby) / L2))
    return math.hypot(p[0] - (a[0] + t * abx), p[1] - (a[1] + t * aby))


def _orient(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def seg_seg(a, b, c, d):
    if _orient(c, d, a) * _orient(c, d, b) < 0 and _orient(a, b, c) * _orient(a, b, d) < 0:
        return 0.0
    return min(_pt_seg(a, c, d), _pt_seg(b, c, d), _pt_seg(c, a, b), _pt_seg(d, a, b))


def skeletons(S, bulge):
    t = {k: (float(v[0]), float(v[1])) for k, v in S.items()}
    arc = [(float(p[0]), float(p[1])) for p in arc_points(S["W"], S["F"], SHIN_SAGITTA, bulge, 10)]
    return {"crank": [(t["O1"], t["A"])],
            "lower_rocker": [(t["O2"], t["B"])],
            "upper_rocker": [(t["O3"], t["C"])],
            "coupler": [(t["A"], t["B"]), (t["B"], t["W"])],
            "leg": [(t["C"], t["W"])] + [(arc[i], arc[i + 1]) for i in range(len(arc) - 1)]}, t


def adjacent(a, b):
    return any({a, b} == set(v) for v in JOINTS.values())


def clash_analysis(leg, bulge, n=720):
    pairs = [(a, b) for i, a in enumerate(MOVING) for b in MOVING[i + 1:] if not adjacent(a, b)]
    pair_min, pin_min = {}, {}
    for k in range(n):
        J, _ = leg.solve(2.0 * math.pi * k / n)
        sk, t = skeletons(joints_mm(J), bulge)
        for a, b in pairs:
            d = min(seg_seg(p, q, r, s) for (p, q) in sk[a] for (r, s) in sk[b])
            pair_min[(a, b)] = min(pair_min.get((a, b), 1e9), d)
        for j, ends in JOINTS.items():
            for X in MOVING:
                if X in ends:
                    continue
                d = min(_pt_seg(t[j], p, q) for (p, q) in sk[X])
                pin_min[(j, X)] = min(pin_min.get((j, X), 1e9), d)
    return pair_min, pin_min


THR_LL = 2 * R_LINK + CLEARANCE                   # coplanar link centre-lines
THR_PIN = R_LINK + SPACER_OD / 2 + CLEARANCE / 2  # link vs pin/spacer of another joint


def plan_issues(plan, pair_min, pin_min):
    lay = dict(plan)
    lay["frame"] = 0
    errs, warns = [], []
    for j, (a, b) in JOINTS.items():
        if lay[a] == lay[b]:
            errs.append(f"joint {j}: '{a}' and '{b}' are pinned together but share layer {lay[a]}")
    for (a, b), d in pair_min.items():
        if lay[a] == lay[b] and d < THR_LL:
            errs.append(f"'{a}' and '{b}' overlap in layer {lay[a]} (centre-line gap {d:.1f} mm < {THR_LL:.1f})")
    for j, (a, b) in JOINTS.items():
        lo, hi = sorted((lay[a], lay[b]))
        for X in MOVING:
            if X in (a, b) or pin_min[(j, X)] >= THR_PIN:
                continue
            if lo < lay[X] < hi:
                errs.append(f"pin {j} (layers {lo}-{hi}) is crossed by '{X}' in layer {lay[X]}")
            elif lay[X] == hi + 1:
                warns.append(f"'{X}' (layer {lay[X]}) sweeps over pin {j}: pin {j} must end flush with the"
                             f" top of layer {hi} (Z = {layer_z(hi)[1]:.1f} mm)")
            elif lay[X] == lo - 1 and lo - 1 >= 1:
                warns.append(f"'{X}' (layer {lay[X]}) sweeps under pin {j}: pin {j} must be flush at"
                             f" Z = {layer_z(lo)[0]:.1f} mm")
    return errs, warns


def search_plans(pair_min, pin_min, max_layer=4):
    out = []
    for code in range(max_layer ** len(MOVING)):
        c, plan = code, {}
        for X in MOVING:
            plan[X] = 1 + c % max_layer
            c //= max_layer
        errs, warns = plan_issues(plan, pair_min, pin_min)
        if errs:
            continue
        changes = sum(plan[X] != REQUESTED_PLAN[X] for X in MOVING)
        out.append((max(plan.values()), changes, len(warns), plan))
    out.sort(key=lambda t: (t[0], t[1], t[2]))
    return out


# =============================================================================
# 4. CAD - 2-D PROFILES (shapely) -> EXTRUSIONS (trimesh)
# =============================================================================
def disk(p, r):
    return Point(float(p[0]), float(p[1])).buffer(r, QS)


def stadium(p, q, r=R_LINK):
    return LineString([(float(p[0]), float(p[1])), (float(q[0]), float(q[1]))]).buffer(r, QS)


def close_fillet(g, r):
    """Morphological closing: fillets every concave corner with radius r."""
    return g.buffer(r, QS).buffer(-r, QS)


def holes(*pts):
    return unary_union([disk(p, HOLE_D / 2.0) for p in pts])


def single(g, name):
    g = g.buffer(0)
    if isinstance(g, MultiPolygon):
        print(f"  ! {name}: profile split into {len(g.geoms)} pieces - keeping the largest")
        g = max(g.geoms, key=lambda x: x.area)
    return g


def link_profiles(S, bulge):
    O1, O2, O3, A, B, W, C, F = (S[k] for k in ("O1", "O2", "O3", "A", "B", "W", "C", "F"))
    prof = {}
    prof["frame"] = unary_union([disk(p, FRAME_BOSS_R) for p in (O1, O2, O3)]).convex_hull \
        .difference(holes(O1, O2, O3))
    prof["crank"] = stadium(O1, A).difference(holes(O1, A))
    prof["lower_rocker"] = stadium(O2, B).difference(holes(O2, B))
    prof["upper_rocker"] = stadium(O3, C).difference(holes(O3, C))
    cp = close_fillet(unary_union([stadium(A, B), stadium(B, W)]), COUPLER_FILLET)
    prof["coupler"] = cp.difference(holes(A, B, W))
    arc = arc_points(W, F, SHIN_SAGITTA, bulge, 96)
    shin = LineString([(float(p[0]), float(p[1])) for p in arc]).buffer(R_LINK, QS)   # curved shin + R6 toe
    leg = close_fillet(unary_union([stadium(C, W), shin]), LEG_FILLET)
    prof["leg"] = leg.difference(holes(C, W))
    return {k: single(v, k) for k, v in prof.items()}


def spacer_specs(S, plan):
    """Spacers for joints whose two links are more than one layer apart."""
    lay = dict(plan)
    lay["frame"] = 0
    out = []
    for j, (a, b) in JOINTS.items():
        lo, hi = sorted((lay[a], lay[b]))
        if hi - lo > 1:
            z0 = layer_z(lo)[1] + LAYER_GAP
            z1 = layer_z(hi)[0] - LAYER_GAP
            ring = disk(S[j], SPACER_OD / 2.0).difference(disk(S[j], HOLE_D / 2.0))
            out.append((f"spacer_{j}", single(ring, f"spacer_{j}"), z0, z1 - z0))
    return out


def extrude(poly, h, z0=0.0):
    errors = []
    for eng in (None, "earcut", "manifold", "triangle"):
        try:
            kw = {} if eng is None else {"engine": eng}
            m = trimesh.creation.extrude_polygon(poly, h, **kw)
            if not m.is_watertight:
                errors.append(f"{eng}: mesh not watertight")
                continue
            if m.volume < 0:
                m.invert()
            m.apply_translation((0.0, 0.0, z0))
            return m
        except Exception as e:  # noqa: BLE001
            errors.append(f"{eng}: {e}")
    raise RuntimeError("extrude_polygon failed (" + "; ".join(errors) +
                       ")\n -> install a triangulation engine:  pip install mapbox-earcut  (or manifold3d)")


def orient_flat(poly):
    """Rotate so the long side of the min-area rectangle lies on X; move to the origin."""
    rect = poly.minimum_rotated_rectangle
    xy = list(rect.exterior.coords)
    i = max(range(4), key=lambda k: math.dist(xy[k], xy[k + 1]))
    (x0, y0), (x1, y1) = xy[i], xy[i + 1]
    p = affinity.rotate(poly, -math.degrees(math.atan2(y1 - y0, x1 - x0)), origin=(0, 0))
    minx, miny, _, _ = p.bounds
    return affinity.translate(p, -minx, -miny)


def pack(items, bed_w, gap):
    items = sorted(items, key=lambda it: -(it[1].bounds[3] - it[1].bounds[1]))
    x = y = gap
    row_h = 0.0
    placed = []
    for name, p, t in items:
        w = p.bounds[2] - p.bounds[0]
        h = p.bounds[3] - p.bounds[1]
        if x + w + gap > bed_w and x > gap:
            x, y, row_h = gap, y + row_h + gap, 0.0
        placed.append((name, affinity.translate(p, x, y), t))
        x += w + gap
        row_h = max(row_h, h)
    return placed, y + row_h + gap


def check_mesh(name, m):
    ok = m.is_watertight and m.is_winding_consistent and m.volume > 0
    print(f"    {name:<16} watertight={m.is_watertight!s:<5} winding_ok={m.is_winding_consistent!s:<5}"
          f" volume={m.volume:9.1f} mm^3  faces={len(m.faces)}")
    return ok


# =============================================================================
# 5. OPTIONAL PLOT
# =============================================================================
def plot_locus(leg, M, S45, bulge, path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("  (matplotlib not installed - skipping PNG)")
        return
    F = M["F"] * L_CRANK
    fig, ax = plt.subplots(figsize=(9, 7))
    ax.plot(F[:, 0], F[:, 1], color="#1565c0", lw=1.5, label="foot locus (F)")
    ax.plot(F[M["run"], 0], F[M["run"], 1], ".", color="#00c853", ms=2,
            label=f"flat stance ({mm(FLAT_TOL):.1f} mm band)")
    seg = lambda a, b, c: ax.plot([S45[a][0], S45[b][0]], [S45[a][1], S45[b][1]], color=c, lw=3)
    seg("O1", "A", "k"); seg("O2", "B", "g"); seg("O3", "C", "g")
    seg("A", "B", "#ef6c00"); seg("B", "W", "#ef6c00"); seg("C", "W", "#6a1b9a")
    arc = np.array(arc_points(S45["W"], S45["F"], SHIN_SAGITTA, bulge, 40))
    ax.plot(arc[:, 0], arc[:, 1], color="#6a1b9a", lw=3)
    for k in ("O1", "O2", "O3"):
        ax.plot(*S45[k], "ks", ms=7)
    for k in ("A", "B", "W", "C", "F"):
        ax.plot(*S45[k], "o", color="#c62828", ms=5)
        ax.annotate(k, S45[k], textcoords="offset points", xytext=(5, 4))
    # 35 x 60 stair reference, rising toward the travel direction
    x0, y0 = F[:, 0].max() + 10, F[:, 1].min() - R_LINK
    xs, ys = [x0], [y0]
    for _ in range(3):
        xs.append(xs[-1] + TRAVEL_DIR * STAIR_D); ys.append(ys[-1])
        xs.append(xs[-1]); ys.append(ys[-1] + STAIR_H)
    ax.plot(xs, ys, color="0.6", lw=1, label="35 x 60 mm stair (scale reference)")
    ax.set_aspect("equal"); ax.grid(alpha=0.3); ax.legend(loc="upper right", fontsize=8)
    ax.set_title(f"Klann stair climber - theta = {THETA_ASSY:.0f} deg, dX = {mm(M['dX']):.1f} mm,"
                 f" dY = {mm(M['dY']):.1f} mm")
    ax.set_xlabel("x [mm]"); ax.set_ylabel("y [mm]")
    fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)
    print(f"  wrote {path}")


# =============================================================================
# 6. MAIN
# =============================================================================
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="klann_out", help="output folder")
    ap.add_argument("--n", type=int, default=3600, help="crank samples per revolution")
    args = ap.parse_args()
    os.makedirs(os.path.join(args.out, "parts"), exist_ok=True)
    tilt = TRAVEL_DIR * TILT_DEG
    print(f"Crank = {L_CRANK} mm, stair {STAIR_H:.0f} x {STAIR_D:.0f} mm, tilt {TILT_DEG:.0f} deg nose-up"
          f" toward {'-X' if TRAVEL_DIR < 0 else '+X'} (applied rotation {tilt:+.0f} deg about O1)\n")

    # ---- 1. kinematic verification -------------------------------------------
    report_spec(USER_SPEC, tilt, args.n)
    print()
    leg, M = report_spec(DESIGN, tilt, args.n)
    if M is None:
        sys.exit("Design set is not fully mobile - aborting CAD generation.")
    print_design_metrics(leg, M, args.n)

    print("\n  Design table (normalised -> mm)")
    for k in ("L1", "L2", "L3", "L4", "L5", "L6", "L7"):
        print(f"    {k} = {DESIGN[k]:.2f} -> {mm(DESIGN[k]):6.2f} mm"
              + ("" if DESIGN[k] == USER_SPEC[k] else f"   (was {USER_SPEC[k]:.2f})"))
    print(f"    beta (A-B-W) = {DESIGN['beta']:.1f} deg (was {USER_SPEC['beta']:.1f}),"
          f" knee (C-W-F) = {DESIGN['knee']:.1f} deg")
    for k in ("O2", "O3"):
        P0 = np.array(DESIGN[k]); P1 = getattr(leg, k)
        print(f"    {k}: untilted ({P0[0]:.2f}, {P0[1]:.2f}) -> tilted ({P1[0]:.4f}, {P1[1]:.4f})"
              f" = ({mm(P1[0]):.2f}, {mm(P1[1]):.2f}) mm")
    J45, _ = leg.solve(math.radians(THETA_ASSY))
    S45 = joints_mm(J45)
    print(f"  Joint coordinates at theta = {THETA_ASSY:.0f} deg [mm]: " +
          ", ".join(f"{k}({v[0]:.2f}, {v[1]:.2f})" for k, v in S45.items()))

    # ---- 2. clash / layers -----------------------------------------------------
    print("\n" + "=" * 78 + "\nCLASH & Z-LAYER ANALYSIS\n" + "=" * 78)
    bulge = shin_bulge_sign(leg, M)
    pair_min, pin_min = clash_analysis(leg, bulge)
    print(f"  Min centre-line distance between non-pinned links over 360 deg (coplanar needs >= {THR_LL:.1f} mm):")
    for (a, b), d in pair_min.items():
        print(f"    {a:<13} - {b:<13} {d:6.1f} mm  {'(must be on different layers)' if d < THR_LL else ''}")
    errs, _ = plan_issues(REQUESTED_PLAN, pair_min, pin_min)
    print("  Requested stack (crank/rockers L1, coupler + leg L2):")
    for e in errs:
        print("    X " + e)
    errs, warns = plan_issues({k: v for k, v in LAYER_PLAN.items() if k != "frame"}, pair_min, pin_min)
    print("  Adopted stack: " + ", ".join(f"{k}=L{v}" for k, v in LAYER_PLAN.items()))
    for n_ in sorted(set(LAYER_PLAN.values())):
        z0, z1 = layer_z(n_)
        print(f"    Layer {n_}: Z {z0:5.1f} - {z1:5.1f} mm : " +
              ", ".join(k for k, v in LAYER_PLAN.items() if v == n_))
    print("    errors: " + ("none" if not errs else ""))
    for e in errs:
        print("      X " + e)
    for w in warns:
        print("    note: " + w)
    alts = search_plans(pair_min, pin_min)
    print(f"  Brute-force search: {len(alts)} clash-free stacks with <= 4 layers; best 3:")
    for mx, ch, nw, plan in alts[:3]:
        print(f"    {plan}  layers={mx} changes-vs-request={ch} flush-pin-notes={nw}")
    if errs:
        sys.exit("Adopted layer plan has clashes - aborting.")

    # ---- 3. CAD -------------------------------------------------------------------
    print("\n" + "=" * 78 + "\nCAD GENERATION\n" + "=" * 78)
    prof = link_profiles(S45, bulge)
    spacers = spacer_specs(S45, LAYER_PLAN)
    frame_poly = prof["frame"]
    for j in ("A", "B", "C"):
        lo = min(LAYER_PLAN[x] for x in JOINTS[j])
        if lo != 1:
            continue
        path = [tuple(map(float, leg.solve(2 * math.pi * k / 360)[0][j] * L_CRANK)) for k in range(360)]
        if LineString(path + [path[0]]).buffer(SPACER_OD / 2).intersects(frame_poly):
            print(f"  note: pin {j} passes over the frame plate - its lower end must be flush at Z = 8.5 mm")

    thick = {k: (T_FRAME if k == "frame" else T_LINK) for k in prof}
    assy = []
    print("  Assembled parts (theta = %.0f deg):" % THETA_ASSY)
    for name, poly in prof.items():
        z0, z1 = layer_z(LAYER_PLAN[name])
        m = extrude(poly, z1 - z0, z0)
        check_mesh(name, m)
        assy.append(m)
    for name, poly, z0, h in spacers:
        m = extrude(poly, h, z0)
        check_mesh(name, m)
        assy.append(m)
    assy_mesh = trimesh.util.concatenate(assy)
    p_assy = os.path.join(args.out, "klann_stair_climber_assembled.stl")
    assy_mesh.export(p_assy)

    items = [(k, orient_flat(v), thick[k]) for k, v in prof.items()]
    items += [(name, orient_flat(poly), h) for name, poly, _, h in spacers]
    placed, used_h = pack(items, BED[0], PLATE_GAP)
    plate = []
    print("  Print plate (all parts on Z = 0):")
    for name, poly, t in placed:
        m = extrude(poly, t, 0.0)
        bx = poly.bounds
        print(f"    {name:<16} {bx[2] - bx[0]:6.1f} x {bx[3] - bx[1]:6.1f} x {t:.1f} mm")
        m_part = extrude(orient_flat(poly), t, 0.0)
        m_part.export(os.path.join(args.out, "parts", f"{name}.stl"))
        plate.append(m)
    if used_h > BED[1]:
        print(f"  ! layout needs {used_h:.0f} mm of bed depth (> {BED[1]:.0f}) - print in two batches")
    plate_mesh = trimesh.util.concatenate(plate)
    p_plate = os.path.join(args.out, "klann_stair_climber_print_plate.stl")
    plate_mesh.export(p_plate)

    print("  Combined meshes:")
    ok = check_mesh("assembled", assy_mesh) & check_mesh("print_plate", plate_mesh)
    print(f"  assembled bounds [mm]: {np.round(assy_mesh.bounds, 2).tolist()}")
    print(f"  wrote {p_assy}\n  wrote {p_plate}\n  wrote {os.path.join(args.out, 'parts')}/*.stl")

    th = np.arange(args.n) * 360.0 / args.n
    np.savetxt(os.path.join(args.out, "foot_locus.csv"),
               np.column_stack([th, M["F"] * L_CRANK]), delimiter=",",
               header="theta_deg,x_mm,y_mm", comments="", fmt="%.4f")
    plot_locus(leg, M, S45, bulge, os.path.join(args.out, "klann_locus.png"))
    print("\nDONE" + ("" if ok else "  (WARNING: a combined mesh failed the watertight check)"))


if __name__ == "__main__":
    main()
