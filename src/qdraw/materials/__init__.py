"""Semiconductor material parameters, each traced to its source.

Each material is a JSON file in ``materials/data``. Every parameter carries its
value, unit, source key (see ``data/sources.json``), the table or page it comes
from, an optional temperature and note, and any values from other sources that
were checked against it ("alternatives"). Derived quantities (Varshni gap, k.p
electron mass and g-factor, effective Rydberg, dot size from the orbital energy,
sound velocities) are computed here from the stored parameters, never stored.

Adding a material means adding a JSON file. An alloy is a JSON file of kind
"alloy" naming two end members, bowing parameters and measured values at given
compositions; :class:`Alloy` builds the material at any composition.

    >>> gaas = get("GaAs")
    >>> gaas.g_factor, gaas.larmor_per_tesla       # -0.44, 6.16 GHz/T
    >>> gaas.band_gap(300), gaas["electron_mass"].cite()
    >>> get("InGaAs").g_factor                      # In0.53Ga0.47As, lattice-matched to InP: -4.07
    >>> get("InGaAs(x=0.2)").band_gap(4)            # any composition
"""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources
from pathlib import Path

from ..units import MU_B_OVER_H

HBAR2_OVER_M0 = 7.619964221937  # hbar^2 / m0 in eV angstrom^2 (CODATA 2022, as units.MU_B_OVER_H)
RYDBERG_MEV = 13605.69312299     # meV (CODATA 2022)
BOHR_RADIUS_NM = 0.0529177210544  # nm (CODATA 2022)
GENERIC_G = 2.0                  # devices without a material


@dataclass(frozen=True)
class Value:
    value: float
    unit: str
    source: str
    where: str
    temperature: float | None = None
    note: str | None = None


@dataclass(frozen=True)
class Parameter(Value):
    key: str = ""
    alternatives: tuple[Value, ...] = ()

    def cite(self, sources: dict | None = None) -> str:
        ref = (sources or bibliography()).get(self.source, {}).get("citation", self.source)
        at = f", T = {self.temperature:g} K" if self.temperature is not None else ""
        return f"{self.value:g} {self.unit}{at}: {ref}, {self.where}"


@lru_cache(maxsize=1)
def bibliography() -> dict:
    return json.loads(resources.files("qdraw.materials").joinpath("data/sources.json").read_text("utf-8"))


def _value(d: dict) -> Value:
    return Value(float(d["value"]), d["unit"], d["source"], d["where"], d.get("temperature"), d.get("note"))


class Material:
    """A material: parameters with sources, and quantities derived from them."""

    def __init__(self, data: dict):
        self.id: str = data["id"]
        self.name: str = data.get("name", self.id)
        self.kind: str = data.get("kind", "binary")
        self.structure: str = data.get("structure", "")
        self.notes: list[str] = list(data.get("notes", []))
        self.data = data
        self.parameters: dict[str, Parameter] = {}
        for key, d in data.get("parameters", {}).items():
            v = _value(d)
            alts = tuple(_value(x) for x in d.get("alternatives", []))
            self.parameters[key] = Parameter(v.value, v.unit, v.source, v.where, v.temperature, v.note, key, alts)
        unknown = {p.source for p in self.parameters.values()} - set(bibliography())
        unknown |= {a.source for p in self.parameters.values() for a in p.alternatives} - set(bibliography())
        if unknown:
            raise ValueError(f"{self.id}: unknown source keys {sorted(unknown)}")

    def __repr__(self) -> str:
        return f"Material({self.id!r}, {len(self.parameters)} parameters)"

    def __getitem__(self, key: str) -> Parameter:
        try:
            return self.parameters[key]
        except KeyError:
            raise KeyError(f"{self.id} has no parameter {key!r}") from None

    def __contains__(self, key: str) -> bool:
        return key in self.parameters

    def value(self, key: str) -> float:
        return self[key].value

    def sources(self) -> dict:
        used = {p.source for p in self.parameters.values()} | {a.source for p in self.parameters.values()
                                                               for a in p.alternatives}
        return {k: v for k, v in bibliography().items() if k in used}

    # -- spin ---------------------------------------------------------------------------
    @property
    def g_factor(self) -> float:
        """Recommended electron g-factor (signed)."""
        return self.value("electron_g_factor") if "electron_g_factor" in self else self.g_factor_kp()

    @property
    def larmor_per_tesla(self) -> float:
        """|g| mu_B / h in GHz/T."""
        return abs(self.g_factor) * MU_B_OVER_H

    def g_factor_kp(self, temperature: float = 0.0) -> float:
        """Conduction-band g-factor from the 8-band k.p (Roth) expression
        g = 2 - (2/3) E_P Delta / (E_g (E_g + Delta)), with the Gamma gap at ``temperature``.
        Remote bands are neglected, so |g| is underestimated for GaAs (-0.32 vs -0.44 measured)."""
        eg, d, ep = self.band_gap(temperature), self.value("spin_orbit_splitting"), self.value("kane_energy")
        return 2.0 - (2.0 / 3.0) * ep * d / (eg * (eg + d))

    # -- band structure (Vurgaftman et al. 2001, Eqs. 2.13-2.17) ----------------------------
    def band_gap(self, temperature: float = 0.0, valley: str = "gamma") -> float:
        """Varshni gap in eV: Eg(T) = Eg(0) - alpha T^2 / (T + beta)."""
        valley = valley.lower()
        eg = self.value(f"band_gap_{valley}")
        if temperature == 0:
            return eg
        alpha = self.value(f"varshni_alpha_{valley}") * 1e-3
        beta = self.value(f"varshni_beta_{valley}")
        return eg - alpha * temperature ** 2 / (temperature + beta)

    def lattice_constant_at(self, temperature: float = 300.0) -> float:
        p = self["lattice_constant"]
        slope = self.value("lattice_thermal_coefficient") if "lattice_thermal_coefficient" in self else 0.0
        return p.value + slope * (temperature - (p.temperature if p.temperature is not None else 300.0))

    def electron_mass_kp(self, temperature: float = 0.0) -> float:
        """m*/m0 from Eq. 2.15: m0/m* = (1 + 2F) + E_P (E_g + 2 Delta / 3) / (E_g (E_g + Delta))."""
        eg, d = self.band_gap(temperature), self.value("spin_orbit_splitting")
        inv = 1 + 2 * self.value("remote_band_f") + self.value("kane_energy") * (eg + 2 * d / 3) / (eg * (eg + d))
        return 1.0 / inv

    def hole_masses(self) -> dict[str, float]:
        """Heavy- and light-hole masses (m0) along [001] from the Luttinger parameters (Eqs. 2.16-2.17)."""
        g1, g2 = self.value("luttinger_gamma1"), self.value("luttinger_gamma2")
        return {"heavy_001": 1 / (g1 - 2 * g2), "light_001": 1 / (g1 + 2 * g2)}

    # -- hydrogenic scales and dots ----------------------------------------------------------
    @property
    def effective_rydberg(self) -> float:
        """Ry* = Ry m*/eps^2 in meV (donor binding energy in the effective-mass approximation)."""
        return RYDBERG_MEV * self.value("electron_mass") / self.value("dielectric_static") ** 2

    @property
    def effective_bohr_radius(self) -> float:
        """a* = a0 eps / m* in nm."""
        return BOHR_RADIUS_NM * self.value("dielectric_static") / self.value("electron_mass")

    def confinement_length(self, orbital_energy_mev: float) -> float:
        """Harmonic-dot length l0 = sqrt(hbar / (m* omega0)) in nm for an orbital spacing hbar omega0 (meV)."""
        if not orbital_energy_mev > 0:
            raise ValueError("orbital energy must be positive")
        return 0.1 * math.sqrt(HBAR2_OVER_M0 / (self.value("electron_mass") * orbital_energy_mev * 1e-3))

    def orbital_energy(self, confinement_length_nm: float) -> float:
        """Inverse of :meth:`confinement_length`: hbar omega0 in meV."""
        if not confinement_length_nm > 0:
            raise ValueError("confinement length must be positive")
        return 1e3 * HBAR2_OVER_M0 / (self.value("electron_mass") * (10 * confinement_length_nm) ** 2)

    # -- lattice and phonons -------------------------------------------------------------
    @property
    def atom_density(self) -> float:
        """Atoms per cm^3 for a zinc-blende crystal: 8 / a^3."""
        a = self.value("lattice_constant") * 1e-8
        return 8.0 / a ** 3

    def sound_velocities(self) -> dict[str, float]:
        """Acoustic velocities (m/s) along [100], [110], [111] from the elastic constants and density
        (the expressions behind Adachi 1992, Table 3.2)."""
        rho = self.value("density") * 1e3
        c11, c12, c44 = (self.value(k) * 1e9 for k in ("elastic_c11", "elastic_c12", "elastic_c44"))
        v = lambda c: math.sqrt(c / rho)  # noqa: E731
        return {"L[100]": v(c11), "T[100]": v(c44),
                "L[110]": v((c11 + c12 + 2 * c44) / 2), "T[110]_001": v(c44), "T[110]_1-10": v((c11 - c12) / 2),
                "L[111]": v((c11 + 2 * c12 + 4 * c44) / 3), "T[111]": v((c11 - c12 + c44) / 3)}

    # -- presentation ----------------------------------------------------------------------
    def to_markdown(self) -> str:
        """Provenance table: every value, where it comes from, and the cross-checks."""
        bib = self.sources()
        short = {k: k[:-4].capitalize() + " " + k[-4:] if k[-4:].isdigit() else k for k in bib}
        lines = [f"# {self.name} ({self.id})", "", *[f"- {n}" for n in self.notes], "",
                 "| Parameter | Value | Unit | T (K) | Source | Where | Cross-checks |", "|---|---|---|---|---|---|---|"]
        for key, p in self.parameters.items():
            alts = "; ".join(f"{a.value:g} ({short[a.source]}, {a.where}"
                             + (f", {a.temperature:g} K" if a.temperature is not None else "") + ")" for a in p.alternatives)
            t = f"{p.temperature:g}" if p.temperature is not None else ""
            lines.append(f"| `{key}` | {p.value:g} | {p.unit} | {t} | {short[p.source]} | {p.where} | {alts} |")
        notes = [f"- `{k}`: {p.note}" for k, p in self.parameters.items() if p.note]
        derived = [
            f"- Larmor frequency per tesla: {self.larmor_per_tesla:.4f} GHz/T",
            f"- 8-band k.p g-factor (0 K): {self.g_factor_kp(0):.3f}",
            f"- k.p electron mass at 0 K / 300 K: {self.electron_mass_kp(0):.4f} / {self.electron_mass_kp(300):.4f} m0",
            f"- Band gap at 300 K (Varshni): {self.band_gap(300):.4f} eV",
            f"- Effective Rydberg / Bohr radius: {self.effective_rydberg:.2f} meV / {self.effective_bohr_radius:.2f} nm",
            f"- Harmonic dot length for 1 / 3 meV orbital spacing: {self.confinement_length(1):.1f} / {self.confinement_length(3):.1f} nm",
            "- Sound velocities (m/s): " + ", ".join(f"{k} {v:.0f}" for k, v in self.sound_velocities().items()),
            f"- Atom density: {self.atom_density:.3e} cm^-3",
        ]
        refs = [f"- **{short[k]}**: {v['citation']}" + (f", doi:{v['doi']}" if v.get("doi") else f", ISBN {v.get('isbn')}")
                + ("" if v.get("provided") else " (not among the provided sources)") for k, v in bib.items()]
        return "\n".join(lines + ["", "## Notes", "", *notes, "", "## Derived", "", *derived, "", "## Sources", "", *refs, ""])

    def summary(self) -> dict:
        """The values the editor shows, with their sources."""
        def row(label, key, unit=None, scale=1.0):
            p = self[key]
            return {"label": label, "value": p.value * scale, "unit": unit or p.unit, "source": p.source,
                    "where": p.where, "temperature": p.temperature}
        return {
            "id": self.id, "name": self.name, "g_factor": self.g_factor, "larmor_per_tesla": self.larmor_per_tesla,
            "rows": [row("Electron g-factor", "electron_g_factor"), row("Electron mass", "electron_mass"),
                     row("Static dielectric constant", "dielectric_static"),
                     row("Band gap (Gamma)", "band_gap_gamma"), row("Lattice constant", "lattice_constant")],
            "derived": {"larmor_per_tesla_GHz": self.larmor_per_tesla, "effective_rydberg_meV": self.effective_rydberg,
                        "effective_bohr_radius_nm": self.effective_bohr_radius},
            "notes": self.notes,
            "sources": {k: v["citation"] for k, v in self.sources().items()},
        }


def _bowing(entry) -> dict:
    """A bowing entry as a dict: (C, source, where) tuples are accepted too."""
    if isinstance(entry, dict):
        return entry
    c, source, where = entry
    return {"value": c, "source": source, "where": where}


def _g_kp(eg: float, delta: float, ep: float) -> float:
    """Roth's 8-band k.p conduction-band g-factor."""
    return 2.0 - (2.0 / 3.0) * ep * delta / (eg * (eg + delta))


class AlloyMaterial(Material):
    """A material at one alloy composition. Band gaps at temperature T bow the end members' gaps at T."""

    def __init__(self, data: dict, alloy: "Alloy", x: float):
        super().__init__(data)
        self.alloy, self.x = alloy, x

    def band_gap(self, temperature: float = 0.0, valley: str = "gamma") -> float:
        a, b, x = self.alloy.a, self.alloy.b, self.x
        c = self.alloy.bowing_value(f"band_gap_{valley.lower()}")
        return x * a.band_gap(temperature, valley) + (1 - x) * b.band_gap(temperature, valley) - x * (1 - x) * c

    def to_markdown(self) -> str:
        bib = bibliography()
        rows = ["## Bowing parameters", "", "| Parameter | C | Unit | Source | Where | Other values |", "|---|---|---|---|---|---|"]
        for group in (self.alloy.bowing, self.alloy.hole_bowing):
            for key, e in group.items():
                e = _bowing(e)
                alts = "; ".join(f"{a['value']:g} ({a['source']}, {a['where']})" for a in e.get("alternatives", []))
                rows.append(f"| `{key}` | {e['value']:g} | {e.get('unit', '')} | {e['source']} | {e['where']} | {alts} |")
        used = {_bowing(e)["source"] for g in (self.alloy.bowing, self.alloy.hole_bowing) for e in g.values()}
        used |= {a["source"] for g in (self.alloy.bowing, self.alloy.hole_bowing) for e in g.values()
                 for a in _bowing(e).get("alternatives", [])}
        refs = [f"- **{k}**: {bib[k]['citation']}" for k in sorted(used)]
        return super().to_markdown() + "\n".join(["", *rows, "", *refs, ""])


@dataclass
class Alloy:
    """A_x B_(1-x) C from two end members: Q(x) = x Q_A + (1 - x) Q_B - x (1 - x) C_Q.

    ``bowing`` maps parameter keys to (C, source, where) or to a dict with value, unit, source,
    where and alternatives; parameters without a bowing entry are interpolated linearly (Vegard),
    and only parameters present in both end members are produced. Not interpolated linearly:
    band gaps at T > 0 (the end members' gaps at T are bowed instead, see AlloyMaterial), the
    electron g-factor (8-band k.p plus an interpolated remote-band correction), d14 (= e14 / c44)
    and the exciton Rydberg (dropped). ``hole_bowing`` bows m_hh(001), m_lh(001) and
    gamma3 - gamma2 and recovers the Luttinger parameters (Vurgaftman 2001, Sec. V).
    ``points`` holds measured values ("values", which replace the model) and cross-checks
    ("checks", recorded as alternatives) at given compositions.
    """

    id: str
    a: Material
    b: Material
    bowing: dict = field(default_factory=dict)
    name: str = ""
    hole_bowing: dict = field(default_factory=dict)
    points: dict = field(default_factory=dict)
    default_x: float | None = None
    default_name: str = ""
    notes: list = field(default_factory=list)

    @classmethod
    def from_spec(cls, spec: dict) -> "Alloy":
        ends = spec["end_members"]
        return cls(spec["id"], get(ends["x"]), get(ends["1-x"]), spec.get("bowing", {}), spec.get("name", ""),
                   spec.get("hole_bowing", {}), spec.get("points", {}), spec.get("default_x"),
                   spec.get("default_name", ""), list(spec.get("notes", [])))

    def bowing_value(self, key: str) -> float:
        return float(_bowing(self.bowing[key])["value"]) if key in self.bowing else 0.0

    def _mix(self, x: float, qa: float, qb: float, c: float = 0.0) -> float:
        return x * qa + (1 - x) * qb - x * (1 - x) * c

    def at(self, x: float, overrides: dict | None = None) -> Material:
        if not 0.0 <= x <= 1.0:
            raise ValueError("alloy composition must be in [0, 1]")
        a, b = self.a, self.b
        params = {}
        special = {"electron_g_factor", "exciton_rydberg", "piezoelectric_d14"}
        if self.hole_bowing:
            special |= {"luttinger_gamma1", "luttinger_gamma2", "luttinger_gamma3"}
        for key in sorted(set(a.parameters) & set(b.parameters)):
            if key in special or key.startswith("varshni_"):
                continue
            pa, pb = a[key], b[key]
            if pa.unit != pb.unit:
                raise ValueError(f"{key}: units differ between end members ({pa.unit} vs {pb.unit})")
            where = f"interpolated: {a.id} {pa.where}; {b.id} {pb.where}"
            source, c = pa.source, 0.0
            if key in self.bowing:
                e = _bowing(self.bowing[key])
                c, source = float(e["value"]), e["source"]
                where = f"bowing {c:g} {pa.unit} ({e['where']}); end members: {a.id} {pa.where}, {b.id} {pb.where}"
            params[key] = {"value": self._mix(x, pa.value, pb.value, c), "unit": pa.unit, "source": source, "where": where}
            if key == "band_gap_gamma" or key.startswith("band_gap_"):
                params[key]["temperature"] = 0
        if self.hole_bowing and all(f"luttinger_gamma{i}" in p for p in (a, b) for i in (1, 2, 3)):
            params.update(self._luttinger(x))
        if all(k in p for p in (a, b) for k in ("piezoelectric_e14", "elastic_c44")):
            e14 = params["piezoelectric_e14"]["value"]
            params["piezoelectric_d14"] = {"value": e14 / (params["elastic_c44"]["value"] * 1e9), "unit": "m/V",
                                           "source": a["piezoelectric_e14"].source,
                                           "where": "derived: d14 = e14 / c44 from the interpolated e14 and c44"}
        if all(k in p for p in (a, b) for k in ("electron_g_factor", "kane_energy", "spin_orbit_splitting", "band_gap_gamma")):
            params["electron_g_factor"] = self._g_factor(x, params)
        for px, point in self.points.items():
            if abs(float(px) - x) < 1e-9:
                for key, alts in point.get("checks", {}).items():
                    if key in params:
                        params[key]["alternatives"] = list(alts)
                for key, value in point.get("values", {}).items():
                    params[key] = dict(value)
        params.update(overrides or {})
        default = self.default_x is not None and abs(x - self.default_x) < 1e-9
        name = self.default_name if default and self.default_name else f"{self.name or self.id} (x = {x:g})"
        return AlloyMaterial({"id": f"{self.id}(x={x:g})", "name": name, "kind": "alloy",
                              "structure": a.structure, "parameters": params,
                              "notes": [f"{a.id} fraction x = {x:g}.", *self.notes]}, self, x)

    def _luttinger(self, x: float) -> dict:
        """Bow m_hh(001), m_lh(001) and gamma3 - gamma2, then gamma1 = (1/m_hh + 1/m_lh)/2,
        gamma2 = (1/m_lh - 1/m_hh)/4 and gamma3 = gamma2 + (gamma3 - gamma2)."""
        def parts(m):
            g1, g2, g3 = (m.value(f"luttinger_gamma{i}") for i in (1, 2, 3))
            return {"heavy_hole_mass_001": 1 / (g1 - 2 * g2), "light_hole_mass_001": 1 / (g1 + 2 * g2),
                    "gamma3_minus_gamma2": g3 - g2}
        pa, pb = parts(self.a), parts(self.b)
        q = {k: self._mix(x, pa[k], pb[k], float(_bowing(self.hole_bowing[k])["value"]) if k in self.hole_bowing else 0.0)
             for k in pa}
        g1 = (1 / q["heavy_hole_mass_001"] + 1 / q["light_hole_mass_001"]) / 2
        g2 = (1 / q["light_hole_mass_001"] - 1 / q["heavy_hole_mass_001"]) / 4
        src = _bowing(next(iter(self.hole_bowing.values())))["source"]
        where = "derived from bowed m_hh(001), m_lh(001) and gamma3 - gamma2 (hole_bowing)"
        return {f"luttinger_gamma{i}": {"value": v, "unit": "1", "source": src, "where": where}
                for i, v in ((1, g1), (2, g2), (3, g2 + q["gamma3_minus_gamma2"]))}

    def _g_factor(self, x: float, params: dict) -> dict:
        """8-band k.p g from the bowed gap (0 K), Delta_so and E_P, plus the end members'
        measured-minus-k.p remote-band corrections interpolated linearly."""
        a, b = self.a, self.b
        eg0 = self._mix(x, a.band_gap(0), b.band_gap(0), self.bowing_value("band_gap_gamma"))
        g = _g_kp(eg0, params["spin_orbit_splitting"]["value"], params["kane_energy"]["value"])
        g += x * (a.g_factor - a.g_factor_kp(0)) + (1 - x) * (b.g_factor - b.g_factor_kp(0))
        return {"value": g, "unit": "1", "source": params["kane_energy"]["source"],
                "where": "derived: 8-band k.p (Roth) with the bowed E_g(0 K), Delta_so and E_P, plus the remote-band "
                         f"correction g - g_k.p interpolated between {a.id} ({a['electron_g_factor'].source}) "
                         f"and {b.id} ({b['electron_g_factor'].source})"}


def data_dir() -> Path:
    return Path(str(resources.files("qdraw.materials").joinpath("data")))


_COMPOSITION = re.compile(r"\s*([A-Za-z][A-Za-z0-9_]*)\s*\(\s*x\s*=\s*([0-9.eE+-]+)\s*\)\s*")


def get(material_id: str) -> Material:
    """Load a material by id (file name without .json), case-insensitively; loaded once.

    An alloy id alone gives its default composition (InGaAs: x = 0.53, lattice-matched to InP);
    ``"InGaAs(x=0.3)"`` gives any other.
    """
    m = _COMPOSITION.fullmatch(str(material_id))
    if m:
        return _alloy_at(m.group(1).lower(), round(float(m.group(2)), 12))
    return _load(str(material_id).lower())


def alloy(alloy_id: str) -> Alloy:
    """The :class:`Alloy` defined by an alloy JSON file."""
    return _alloy(str(alloy_id).lower())


def _spec(key: str) -> dict:
    for path in data_dir().glob("*.json"):
        if path.stem.lower() == key and path.stem != "sources":
            return json.loads(path.read_text("utf-8"))
    raise KeyError(f"unknown material {key!r}; available: {', '.join(available())}")


@lru_cache(maxsize=None)
def _alloy(key: str) -> Alloy:
    spec = _spec(key)
    if spec.get("kind") != "alloy":
        raise KeyError(f"{spec['id']} is not an alloy")
    return Alloy.from_spec(spec)


@lru_cache(maxsize=64)
def _alloy_at(key: str, x: float) -> Material:
    return _alloy(key).at(x)


@lru_cache(maxsize=None)
def _load(key: str) -> Material:
    spec = _spec(key)
    if spec.get("kind") == "alloy":
        return _alloy_at(key, spec["default_x"])
    return Material(spec)


def available() -> list[str]:
    return sorted(p.stem for p in data_dir().glob("*.json") if p.stem != "sources")


def apply(device, material_id: str | None):
    """Record the material on a device and set every dot's g to the material value.

    ``None`` resets to a generic material (g = 2). Returns the device for chaining.
    """
    g = GENERIC_G if material_id is None else get(material_id).g_factor
    device.material = None if material_id is None else get(material_id).id
    for d in device.dots:
        d.g = float(g)
    return device


__all__ = ["Alloy", "AlloyMaterial", "GENERIC_G", "Material", "Parameter", "Value", "alloy", "apply", "available",
           "bibliography", "get"]
