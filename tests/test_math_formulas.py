"""The closed-form formulas of the noise, materials and waveform models, checked against independent
references: numerical quadrature, CODATA constants (scipy), the Christoffel and Luttinger equations,
and the defining sums of the spectral synthesis. Formulas are re-derived here, not copied from the code.
"""

import math

import numpy as np
import pytest
from scipy.constants import N_A, e, epsilon_0, hbar, m_e, physical_constants
from scipy.integrate import quad
from scipy.special import erf

import qdraw as qd
from qdraw import materials, noise, units
from qdraw import observables as ob
from qdraw.materials import BOHR_RADIUS_NM, HBAR2_OVER_M0, RYDBERG_MEV, Material
from qdraw.noise import SpectralGrid, _band_power, correlated_normals

GAAS, INAS = materials.get("GaAs"), materials.get("InAs")


# -- spectra and their discretization ------------------------------------------------------------------

@pytest.mark.parametrize("alpha", [0.0, 0.5, 1.0, 1.4, 2.0])
def test_band_power_is_the_integral_of_the_power_law(alpha):
    lo, mid, hi = 1e-9, 3.7e-6, 1e-3
    exact = quad(lambda u: math.exp((1 - alpha) * u), math.log(lo), math.log(hi), epsabs=0, epsrel=1e-12)[0]
    assert float(_band_power(lo, hi, alpha)) == pytest.approx(exact, rel=1e-10)
    assert float(_band_power(lo, mid, alpha) + _band_power(mid, hi, alpha)) == pytest.approx(exact, rel=1e-12)
    assert float(_band_power(hi, lo, alpha)) == 0.0
    near = float(_band_power(lo, hi, 1.0 + 1e-7))                      # continuous through alpha = 1
    assert near == pytest.approx(float(_band_power(lo, hi, 1.0)), rel=1e-5)


@pytest.mark.parametrize("duration", [50.0, 2000.0, 1e5])
@pytest.mark.parametrize("band", [(1e-9, 1e-3, 1.0), (1e-7, 1e-2, 1.6), (1e-9, 1e-5, 0.7)])
def test_spectral_grid_partitions_the_band(duration, band):
    """Static part + bins = total power exactly; bins are contiguous, width 1/(8 T); static below 1/(16 T);
    sampling at >= 8 f_max; the trace covers the run."""
    f_min, f_max, alpha = band
    g = SpectralGrid.build(f_min, f_max, alpha, duration)
    total = float(_band_power(f_min, f_max, alpha))
    assert g.static_power + g.bin_power.sum() == pytest.approx(total, rel=1e-12)
    df = 1.0 / (g.window * g.dt)
    assert df == pytest.approx(1.0 / (SpectralGrid.WINDOW * duration), rel=1e-12)
    assert g.static_power == pytest.approx(float(_band_power(f_min, min(df / 2, f_max), alpha)), rel=1e-12)
    assert g.dt <= 1.0 / (SpectralGrid.OVERSAMPLE * f_max) * (1 + 1e-12) or g.window == 8
    assert (g.n_points - 1) * g.dt >= duration
    k = np.arange(1, g.bin_power.size + 1)
    edges = np.clip(np.stack([(k - 0.5) * df, (k + 0.5) * df]), f_min, f_max)
    assert np.allclose(g.bin_power, _band_power(edges[0], edges[1], alpha), rtol=1e-12, atol=0)


def test_synthesis_is_the_defining_sum_of_sinusoids():
    """x(t_n) = sqrt(P_0) z_0 + sum_k sqrt(P_k) (a_k cos 2 pi f_k t_n + b_k sin 2 pi f_k t_n), f_k = k / (m dt):
    so <x> = 0 and <x(t) x(t + tau)> = P_0 + sum_k P_k cos(2 pi f_k tau) - the 1/f autocorrelation."""
    g = SpectralGrid.build(1e-9, 1e-3, 1.0, 3000.0)
    rng = np.random.default_rng(4)
    z = rng.standard_normal((3, g.n_normals))
    traces = g.synthesize(z)
    nb = g.bin_power.size
    t = np.arange(g.n_points) * g.dt
    f = np.arange(1, nb + 1) / (g.window * g.dt)
    for row in range(3):
        a, b = z[row, 1:1 + nb], z[row, 1 + nb:]
        expected = math.sqrt(g.static_power) * z[row, 0] + (
            np.sqrt(g.bin_power) * (a * np.cos(2 * np.pi * np.outer(t, f)) + b * np.sin(2 * np.pi * np.outer(t, f)))
        ).sum(axis=1)
        assert np.allclose(traces[row], expected, atol=1e-14 * max(1.0, abs(expected).max()))


def test_charge_noise_amplitude_converts_hz_to_ghz():
    """S(f) = S(1 Hz) (1 Hz / f)^alpha in ueV^2/Hz equals A / f^alpha with f in GHz; the variance over the band,
    integrated in Hz, is S(1 Hz) ln(f_max / f_min) for alpha = 1 (3.72 ueV rms for 1 ueV/sqrt(Hz), 1 Hz-1 MHz)."""
    for alpha in (1.0, 1.3):
        src = qd.ChargeNoise(1.0, exponent=alpha, f_min=1e-9, f_max=1e-3)
        var_hz = quad(lambda u: math.exp(u) * (1.0 / math.exp(u)) ** alpha, math.log(1.0), math.log(1e6),
                      epsrel=1e-12)[0]
        assert src.amplitude * float(_band_power(1e-9, 1e-3, alpha)) == pytest.approx(var_hz, rel=1e-10)
    assert math.sqrt(math.log(1e6)) == pytest.approx(3.717, abs=1e-3)


@pytest.mark.parametrize("alpha", [0.8, 1.0, 1.5])
def test_from_sigma_and_t2_conversions(alpha):
    s = qd.OneOverF.from_sigma(7.5e-4, f_min=1e-9, f_max=1e-3, exponent=alpha)
    assert s.amplitude * float(_band_power(1e-9, 1e-3, alpha)) == pytest.approx(7.5e-4 ** 2, rel=1e-12)
    for t2s in (10.0, 300.0, 2e4):
        sigma = units.sigma_from_t2star(t2s)
        assert math.exp(-(2 * math.pi * sigma * t2s) ** 2 / 2) == pytest.approx(math.exp(-1), rel=1e-12)
        assert units.t2star_from_sigma(sigma) == pytest.approx(t2s, rel=1e-12)
    for t2, t1 in ((80.0, 1e3), (150.0, math.inf), (199.0, 100.0)):
        tphi = units.tphi_from_t2(t2, t1)
        assert 1 / t2 == pytest.approx(1 / (2 * t1) + 1 / tphi, rel=1e-12)
        assert qd.Dephasing.from_t2(t2, t1).Tphi == pytest.approx(tphi)
    with pytest.raises(ValueError):
        units.tphi_from_t2(250.0, 100.0)                                # T2 <= 2 T1


def test_gaussian_characteristic_function():
    """<exp(2 pi i df t)> over df ~ N(0, sigma^2) is exp(-(2 pi sigma t)^2 / 2) (quadrature)."""
    sigma = 1e-3
    for t in (50.0, 200.0, 600.0):
        val = quad(lambda x: math.cos(2 * math.pi * x * t) * math.exp(-x * x / (2 * sigma ** 2)), -12 * sigma,
                   12 * sigma, limit=400)[0] / (sigma * math.sqrt(2 * math.pi))
        assert val == pytest.approx(math.exp(-(2 * math.pi * sigma * t) ** 2 / 2), abs=1e-10)


def test_correlated_normals_have_the_requested_covariance():
    """The square root used is v sqrt(w) v^T: its product with its transpose is the correlation matrix,
    built as exp(-d/xi) from the dot positions."""
    dev = qd.lattice.square(2, 3, spacing=90)
    ids = dev.dot_ids
    corr = noise.correlation_matrix(dev, ids, correlation_length=150.0)
    pos = np.array([dev.dot(d).position for d in ids])
    assert np.allclose(corr, np.exp(-np.linalg.norm(pos[:, None] - pos[None], axis=-1) / 150.0))
    assert np.linalg.eigvalsh(corr).min() > 0

    class Identity:                                                     # returns the matrix itself
        def standard_normal(self, shape):
            return np.eye(*shape)

    root = correlated_normals(Identity(), corr, len(ids), len(ids))
    assert np.allclose(root @ root.T, corr, atol=1e-13) and np.allclose(root, root.T)


def test_correlated_singlet_dephasing_formula():
    """P_S(t) = [1 + exp(-2 (1 - c) (t/T2*)^2)] / 2 with c = exp(-d/xi) (noise.md): the singlet sees only
    the difference of the two detunings, with variance 2 sigma^2 (1 - c)."""
    dev = qd.lattice.chain(2, spacing=100, magnetic_field=(0, 0, 0.3))
    t = np.array([0, 200, 400, 700.0])
    for xi in (None, 150.0):
        res = qd.simulate(qd.Simulation(dev, qd.SingletPairs([("d0", "d1")]), t, frame=qd.qubit_frame(dev),
                                        noise=qd.NoiseModel([qd.QuasiStaticFrequency.from_t2star(400, correlation_length=xi)],
                                                            realizations=3000, seed=9),
                                        observables=[ob.singlet_probability("d0", "d1")]))
        c = 0.0 if xi is None else math.exp(-100 / xi)
        expected = 0.5 * (1 + np.exp(-2 * (1 - c) * (t / 400) ** 2))
        se = res.std_errors["P_singlet[d0,d1]"]
        assert np.all(abs(res["P_singlet[d0,d1]"] - expected) <= 4 * se + 1e-12)


def test_reported_mean_and_standard_error_are_those_of_the_realizations():
    """The backend's mean and error are the sample mean and s / sqrt(N) (s with N - 1) of the per-realization
    results, reproduced here from the same draws: <S_x> = cos(2 pi df t) / 2 for each offset df."""
    dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.3))
    model = qd.NoiseModel([qd.QuasiStaticFrequency(2e-3)], realizations=37, seed=11)
    t = np.array([0.0, 40.0, 130.0])
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("+"), t, frame=qd.qubit_frame(dev), noise=model,
                                    observables=[ob.spin("d0", "x")]))
    offsets = [r.frequency_offsets["d0"] for r in model.sample_realizations(dev, np.random.default_rng(11), t[-1])]
    per = 0.5 * np.cos(2 * np.pi * np.outer(offsets, t))
    assert np.allclose(res["sx[d0]"], per.mean(axis=0), atol=1e-10)
    assert np.allclose(res.std_errors["sx[d0]"], per.std(axis=0, ddof=1) / math.sqrt(len(offsets)), atol=1e-10)


# -- materials ------------------------------------------------------------------------------------------

def test_physical_constants_match_codata():
    assert HBAR2_OVER_M0 == pytest.approx(hbar ** 2 / m_e / e * 1e20, rel=2e-9)       # eV angstrom^2
    assert RYDBERG_MEV == pytest.approx(physical_constants["Rydberg constant times hc in eV"][0] * 1e3, rel=2e-9)
    assert BOHR_RADIUS_NM == pytest.approx(physical_constants["Bohr radius"][0] * 1e9, rel=2e-9)
    assert units.larmor_frequency(-0.44, 0.5) == pytest.approx(0.44 * units.MU_B_OVER_H * 0.5)


def fake_material(**values):
    return Material({"id": "test", "name": "test", "kind": "binary", "parameters": {
        k: {"value": v, "unit": "1", "source": "vurgaftman2001", "where": "test"} for k, v in values.items()}})


@pytest.mark.parametrize("seed", range(4))
def test_kp_mass_and_g_factor_formulas(seed):
    """Vurgaftman Eq. 2.15, m0/m* = 1 + 2F + E_P (E_g + 2 Delta/3) / (E_g (E_g + Delta)), and Roth's
    g = 2 - (2/3) E_P Delta / (E_g (E_g + Delta)); with Delta = 0 these reduce to the two-band Kane mass
    1 + 2F + E_P / E_g and to the free-electron g = 2."""
    rng = np.random.default_rng(seed)
    eg, d, ep, f = rng.uniform(0.2, 2.5), rng.uniform(0.0, 0.8), rng.uniform(15, 30), rng.uniform(-3, 0)
    m = fake_material(band_gap_gamma=eg, spin_orbit_splitting=d, kane_energy=ep, remote_band_f=f)
    assert 1 / m.electron_mass_kp(0) == pytest.approx(1 + 2 * f + ep * (eg + 2 * d / 3) / (eg * (eg + d)), rel=1e-13)
    assert m.g_factor_kp(0) == pytest.approx(2 - (2 / 3) * ep * d / (eg * (eg + d)), rel=1e-13)
    m0 = fake_material(band_gap_gamma=eg, spin_orbit_splitting=0.0, kane_energy=ep, remote_band_f=f)
    assert 1 / m0.electron_mass_kp(0) == pytest.approx(1 + 2 * f + ep / eg, rel=1e-13)
    assert m0.g_factor_kp(0) == 2.0
    assert GAAS.electron_mass_kp(0) == pytest.approx(GAAS.value("electron_mass"), rel=0.01)   # 0.067


def test_varshni_gap_and_thermal_lattice_constant():
    for mat in (GAAS, INAS):
        eg0, a, b = mat.value("band_gap_gamma"), mat.value("varshni_alpha_gamma") * 1e-3, mat.value("varshni_beta_gamma")
        for t in (4.0, 77.0, 300.0):
            assert mat.band_gap(t) == pytest.approx(eg0 - a * t * t / (t + b), rel=1e-14)
        a300, slope = mat.value("lattice_constant"), mat.value("lattice_thermal_coefficient")
        assert mat.lattice_constant_at(500.0) == pytest.approx(a300 + 200 * slope)


def test_hydrogenic_scales_and_dot_length_from_si_constants():
    """Ry* = Ry m*/eps^2 and a* = a0 eps/m* satisfy Ry* = e^2 / (8 pi eps0 eps a*); the harmonic-dot length
    is l0 = sqrt(hbar^2 / (m* E)) for orbital energy E = hbar omega."""
    for mat in (GAAS, INAS):
        m, eps = mat.value("electron_mass"), mat.value("dielectric_static")
        ry_from_a = e / (8 * math.pi * epsilon_0 * eps * mat.effective_bohr_radius * 1e-9) * 1e3    # meV
        assert mat.effective_rydberg == pytest.approx(ry_from_a, rel=1e-8)
        for energy in (0.5, 1.0, 3.0):                                  # meV
            l0 = math.sqrt(hbar ** 2 / (m * m_e * energy * 1e-3 * e)) * 1e9
            assert mat.confinement_length(energy) == pytest.approx(l0, rel=1e-8)
            assert mat.orbital_energy(mat.confinement_length(energy)) == pytest.approx(energy, rel=1e-12)


def christoffel_speeds(c11, c12, c44, rho, n):
    """Eigenvalues of Gamma_ik = C_ijkl n_j n_l for a cubic crystal, as speeds (ascending)."""
    c = np.zeros((3, 3, 3, 3))
    for i in range(3):
        for j in range(3):
            c[i, i, j, j] = c12
            c[i, j, i, j] = c[i, j, j, i] = c44
        c[i, i, i, i] = c11
    n = np.asarray(n, float) / np.linalg.norm(n)
    gamma = np.einsum("ijkl,j,l->ik", c, n, n)
    w, v = np.linalg.eigh(gamma)
    return np.sqrt(w / rho), v


@pytest.mark.parametrize("mat", [GAAS, INAS], ids=["GaAs", "InAs"])
def test_sound_velocities_solve_the_christoffel_equation(mat):
    rho = mat.value("density") * 1e3
    c11, c12, c44 = (mat.value(k) * 1e9 for k in ("elastic_c11", "elastic_c12", "elastic_c44"))
    v = mat.sound_velocities()
    s, _ = christoffel_speeds(c11, c12, c44, rho, (1, 0, 0))
    assert np.allclose(s, sorted([v["T[100]"], v["T[100]"], v["L[100]"]]), rtol=1e-12)
    s, vec = christoffel_speeds(c11, c12, c44, rho, (1, 1, 0))
    assert np.allclose(s, sorted([v["T[110]_001"], v["T[110]_1-10"], v["L[110]"]]), rtol=1e-12)
    pol = {round(x, 6): vec[:, k] for k, x in enumerate(s)}
    assert abs(pol[round(v["T[110]_001"], 6)][2]) == pytest.approx(1.0)               # polarized along [001]
    s, _ = christoffel_speeds(c11, c12, c44, rho, (1, 1, 1))
    assert np.allclose(s, sorted([v["T[111]"], v["T[111]"], v["L[111]"]]), rtol=1e-12)


@pytest.mark.parametrize("mat", [GAAS, INAS, materials.get("InGaAs")], ids=["GaAs", "InAs", "InGaAs"])
def test_hole_masses_from_the_luttinger_hamiltonian(mat):
    """Along [001] the Luttinger Hamiltonian is (hbar^2/2m0)[(g1 + 5 g2/2) k^2 - 2 g2 k^2 J_z^2] (exact on this
    axis); its J_z = +-3/2 and +-1/2 bands give m_hh = 1/(g1 - 2 g2) and m_lh = 1/(g1 + 2 g2)."""
    g1, g2 = mat.value("luttinger_gamma1"), mat.value("luttinger_gamma2")
    jz = np.diag([1.5, 0.5, -0.5, -1.5])
    h = 0.5 * ((g1 + 2.5 * g2) * np.eye(4) - 2 * g2 * jz @ jz)          # E / (hbar^2 k^2 / m0)
    e_k = np.linalg.eigvalsh(h)
    masses = sorted({round(1 / (2 * x), 12) for x in e_k})
    hm = mat.hole_masses()
    assert masses == pytest.approx(sorted([hm["light_001"], hm["heavy_001"]]), rel=1e-10)


def test_densities_follow_from_the_lattice_constant():
    """rho = 4 M / (N_A a^3) for the eight-atom zinc-blende cell, and the atom density 8 / a^3 = 2 N_A rho / M."""
    for mat, m in ((GAAS, 69.723 + 74.921595), (INAS, 114.818 + 74.921595)):
        a = mat.value("lattice_constant") * 1e-8
        rho = 4 * m / (N_A * a ** 3)
        assert rho == pytest.approx(mat.value("density"), rel=2e-3)
        assert mat.atom_density == pytest.approx(2 * N_A * rho / m, rel=1e-12)


def test_alloy_interpolation_is_symmetric_in_its_end_members():
    """Q(x) for A_x B_(1-x) with bowing C equals Q(1 - x) for B_(1-x) A_x: x(1 - x) is symmetric."""
    al = materials.alloy("InGaAs")
    flipped = materials.Alloy("flipped", al.b, al.a, al.bowing, hole_bowing=al.hole_bowing)
    for x in (0.0, 0.17, 0.5, 0.83):
        m1, m2 = materials.Alloy("plain", al.a, al.b, al.bowing, hole_bowing=al.hole_bowing).at(x), flipped.at(1 - x)
        for key in m1.parameters:
            assert m1.value(key) == pytest.approx(m2.value(key), rel=1e-12, abs=1e-18), key
        for t in (0, 300):
            assert m1.band_gap(t) == pytest.approx(m2.band_gap(t), rel=1e-12)


# -- waveforms ------------------------------------------------------------------------------------------

SEGMENTS = [qd.Constant(30, 0.7), qd.Ramp(25, -0.2, 0.9), qd.Hann(40, 1.3), qd.Gaussian(40, 1.1, 7.0),
            qd.Gaussian(10, 1.0, 9.0), qd.Samples(2.5, (0.1, -0.4, 1.0, 0.3))]


@pytest.mark.parametrize("seg", SEGMENTS, ids=lambda s: type(s).__name__)
def test_segment_shapes_and_areas(seg):
    """Areas against quadrature of the shapes written out here (Gaussian: A sigma sqrt(2 pi) erf(T/(2 sqrt2 sigma)))."""
    T = seg.duration
    if isinstance(seg, qd.Constant):
        shape = lambda t: seg.value                                     # noqa: E731
    elif isinstance(seg, qd.Ramp):
        shape = lambda t: seg.start + (seg.stop - seg.start) * t / T     # noqa: E731
    elif isinstance(seg, qd.Hann):
        shape = lambda t: seg.amplitude * math.sin(math.pi * t / T) ** 2  # noqa: E731
    elif isinstance(seg, qd.Gaussian):
        shape = lambda t: seg.amplitude * math.exp(-((t - T / 2) / seg.sigma) ** 2 / 2)   # noqa: E731
        assert seg.area() == pytest.approx(seg.amplitude * seg.sigma * math.sqrt(2 * math.pi)
                                           * erf(T / (2 * math.sqrt(2) * seg.sigma)), rel=1e-14)
    else:
        shape = lambda t: seg.values[min(int(t // seg.dt), len(seg.values) - 1)]   # noqa: E731
    pts = [k * seg.dt for k in range(1, len(seg.values))] if isinstance(seg, qd.Samples) else None
    assert seg.area() == pytest.approx(quad(shape, 0, T, points=pts, epsabs=1e-13, limit=200)[0], rel=1e-10)
    tau = np.linspace(0, T, 97)[:-1]
    assert np.allclose(seg.evaluate(tau), [shape(t) for t in tau], atol=1e-14)


def test_waveforms_concatenate_and_close_their_interval():
    segs = [qd.Constant(10, 1.0), qd.Hann(20, 2.0), qd.Ramp(5, 0.5, 0.0)]
    wf = qd.Waveform(segs)
    assert wf.duration == 35 and wf.area() == pytest.approx(sum(s.area() for s in segs))
    assert wf.evaluate(np.array([5.0, 20.0, 32.5])) == pytest.approx([1.0, 2.0, 0.25])
    assert float(wf.evaluate(np.array([35.0]))[0]) == 0.0                # half-open: zero from the end on
    flat = qd.Waveform([qd.Constant(10, 0.3)])
    assert float(flat.evaluate_closed(np.array([10.0]))[0]) == 0.3       # the left limit at the end point
    from qdraw.waveforms import ChirpedCarrier
    cc = ChirpedCarrier(0.05, 0.2, 40.0, flat, t0=1.0)
    for t in (1.0, 6.0, 11.0):          # phase + chirp * w^2 (t - t0); the old end point was off by 5e-3 rad
        assert cc.evaluate(t) == pytest.approx(math.cos(2 * math.pi * 0.05 * t + 0.2 + 40.0 * 0.09 * (t - 1.0)),
                                               abs=1e-10)
