import numpy as np

import qdraw as ds
from qdraw import observables as ob
from qdraw.units import MU_B_OVER_H


def tilted_pair():
    dev = ds.lattice.chain(2, J=0.004, magnetic_field=(0, 0, 0.02))
    tilted = ((2.0, 0, 0), (0, 2.0, 0), (0.15, 0, 1.9))  # transverse Zeeman on d1
    dev.dots[1] = ds.Dot("d1", dev.dots[1].position, g=tilted)
    dev.couplings[0].dm_vector = (0.0005, 0.0, 0.0)
    return dev


def test_zeeman_spectrum():
    dev = ds.lattice.chain(1, magnetic_field=(0, 0, 1.0))
    h = ds.build_hamiltonian(dev)
    e = np.linalg.eigvalsh(h.static.to_dense(1))
    assert np.allclose(e, [-MU_B_OVER_H, MU_B_OVER_H])  # +/- g mu_B B / 2 with g = 2


def test_hamiltonian_is_hermitian_at_all_times():
    dev = tilted_pair()
    f = dev.larmor_frequencies()[0]
    sch = (ds.Schedule()
           .add(ds.Drive({"d0": 1.0, "d1": 0.3j}, f, ds.Gaussian(40, 0.01, 8)))
           .add(ds.ExchangePulse(("d0", "d1"), ds.Hann(30, 0.02), t0=10))
           .add(ds.Detuning("d1", ds.Ramp(20, 0, 0.005), t0=5)))
    for frame in (ds.LabFrame(), ds.RotatingFrame(f), ds.RotatingFrame(f, rwa=False, secular=False)):
        h = ds.build_hamiltonian(dev, sch, frame)
        assert h.static.is_hermitian()
        for t in np.linspace(0, 45, 13):
            mat = h.at(t).to_dense(2)
            assert np.allclose(mat, mat.conj().T)


def test_exact_rotating_frame_matches_lab_frame():
    """With rwa=False and secular=False the frame change is exact: frame-invariant
    observables (functions of S_z and of S_i.S_j) must agree with the lab frame."""
    dev = tilted_pair()
    f = float(dev.larmor_frequencies()[0])
    sch = (ds.Schedule()
           .add(ds.Drive("d0", f, ds.Constant(50, 0.01)))
           .add(ds.ExchangePulse(("d0", "d1"), ds.Hann(30, 0.02), t0=40)))
    obs = [ob.spin("d0"), ob.spin("d1"), ob.spin_correlation("d0", "d1"),
           ob.pauli({"d0": "Z", "d1": "Z"})]
    times = np.linspace(0, 80, 17)
    lab = ds.simulate(ds.Simulation(dev, ds.ProductState("u+"), times, sch, observables=obs))
    rot = ds.simulate(ds.Simulation(dev, ds.ProductState("u+"), times, sch, observables=obs,
                                    frame=ds.RotatingFrame(f, rwa=False, secular=False)))
    for o in obs:
        assert np.allclose(lab[o.name], rot[o.name], atol=1e-7), o.name


def test_rwa_close_to_lab_for_weak_drive():
    dev = ds.lattice.chain(1, magnetic_field=(0, 0, 0.05))
    f = float(dev.larmor_frequencies()[0])
    omega = 0.002 * f
    sch = ds.Schedule().add(ds.Drive("d0", f, ds.Constant(1 / (2 * omega), omega)))
    times = np.linspace(0, 1 / (2 * omega), 11)
    kw = dict(schedule=sch, observables=[ob.up_probability("d0")])
    lab = ds.simulate(ds.Simulation(dev, ds.ProductState("u"), times, **kw))
    rwa = ds.simulate(ds.Simulation(dev, ds.ProductState("u"), times, frame=ds.RotatingFrame(f), **kw))
    assert np.max(np.abs(lab["P_up[d0]"] - rwa["P_up[d0]"])) < 5e-3
    assert rwa["P_up[d0]"][-1] < 1e-10  # exact pi pulse under RWA


def test_secular_frame_drops_only_fast_terms():
    dev = tilted_pair()
    f = float(dev.larmor_frequencies()[0])
    h = ds.build_hamiltonian(dev, frame=ds.RotatingFrame(f))
    assert not h.is_time_dependent
    sz = ds.pauli.total_sz(2).to_dense(2)
    mat = h.static.to_dense(2)
    assert np.allclose(sz @ mat, mat @ sz)  # secular part conserves total S_z
