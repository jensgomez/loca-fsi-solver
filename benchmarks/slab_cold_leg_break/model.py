"""Stage 5b end-to-end check: cold-leg break driving the Takeuchi (1982) slab model.

The barrel/vessel slab model of benchmarks/takeuchi1982_slab (two downcomer
gaps joined at the bottom, barrel and vessel slabs on springs) is fed at the
top of gap 1 by a cold-leg segment whose far end breaks.  All legs carry HEM
water (locafsi.eos.HEMWater), initially at the Takeuchi (1982) cold-leg state
14.479 MPa (2100 psia), 285 C (545 F).  The break opens linearly in 1 ms.

This is a demonstration, not a paper benchmark: the paper gives no LOCA
response for the slab model.  ASSUMPTIONS: cold-leg segment 3.0 m (118 in)
long with the gap flow area (a 1D strip of the downcomer), friction neglected,
full-area break to 1 atm.  Checks: mass balance, load bounds, the effect of
barrel flexibility, and the ordering of the critical-flow models.
"""
from __future__ import annotations

import pathlib

import numpy as np

from locafsi.coupling import CoupledSystem, Wall
from locafsi.eos import HEMWater, IF97Water
from locafsi.moc import Break
from locafsi.network import Joint, Leg, Network
from locafsi.structure import LinearStructure

import importlib.util  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "takeuchi1982_slab_model", pathlib.Path(__file__).resolve().parents[1] / "takeuchi1982_slab" / "model.py")
slab = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(slab)

P0, T0 = 14.479e6, 285.0 + 273.15
L_COLD = 3.0
EOS = HEMWater()


def simulate(model="hem", t_end=0.1, n_per_side=20, rigid=False, t_open=1e-3):
    rho0, c0, h0 = IF97Water().liquid_pT(P0, T0)
    a = slab.W * slab.B

    def leg(name, length):
        return Leg(name, length, a, None, None, eos=EOS, h0=h0)

    legs = [leg("cold", L_COLD), leg("gap1", slab.L), leg("gap2", slab.L)]
    joints = [Joint("inlet", [("cold", "end"), ("gap1", "start")]),
              Joint("bottom", [("gap1", "end"), ("gap2", "start")])]
    brk = Break(a, t_open=t_open, model=model)
    net = Network(legs, joints, {("cold", "start"): brk}, dt=slab.L / (n_per_side * c0), p0=P0)
    K = slab.K_STRUCT * (1e4 if rigid else 1.0)
    st = LinearStructure(slab.M_STRUCT, K)
    barrel = Wall("barrel", slab.W * slab.L, g=[0.0, 1.0], attach=[("gap1", None, +1), ("gap2", None, -1)])
    vessel = Wall("vessel", slab.W * slab.L, g=[1.0, 0.0], attach=[("gap1", None, -1), ("gap2", None, +1)])
    sys_ = CoupledSystem(net, st, [barrel, vessel])
    m0 = sum(l.mass() for l in net.legs.values())

    def rec(s):
        F = s.wall_forces()
        xv, xb = s.st.x
        return (F[0], K[1, 1] * (xb - xv), xb - xv,
                s.net.legs["gap1"].p[0], s.net.legs["gap2"].p[-1], s.net.legs["cold"].p[0])

    t, r = sys_.run(t_end, record=rec)
    r = np.array(r)
    out = dict(t=t, F_barrel=r[:, 0], F_support=r[:, 1], x_rel=r[:, 2],
               p_gap1_top=r[:, 3], p_gap2_top=r[:, 4], p_break=r[:, 5],
               mass_loss=m0 - sum(l.mass() for l in net.legs.values()),
               break_out=net.break_mass_out[("cold", "start")], m0=m0)
    return out
