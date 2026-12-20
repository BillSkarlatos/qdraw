/* QDraw editor model: editor state <-> QDraw IR (schema 0.3). No DOM access.
 *
 * Editor units are the ones people think in; conversion to IR units happens only here:
 *   J, pulse amplitudes, frequency offsets  MHz   (IR: GHz)
 *   local fields                            mT    (IR: T)
 *   dot charge sensitivity                  MHz/ueV (IR: GHz/ueV)
 *   charge-noise f_max                      MHz   (IR: GHz)
 *   drive phase                             degrees (IR: rad)
 * Anything the editor does not model (g-tensors, DM vectors, extra noise sources,
 * chirped or sampled pulses, compiler settings, other layout keys) is preserved as-is.
 *
 * Notes are text boxes (LaTeX between $...$) that point at dots and couplings. A target is
 * a dot id or a [dot, dot] pair, as for pulses; notes are saved in layout.gui.notes.
 *
 * A coupling with singlet: true starts the run with its two dots in a singlet (IR initial
 * state "singlets"; the other dots keep their own spins). Pulse shape "ramp" goes linearly
 * from p.start to p.amplitude.
 */
(function (root, factory) {
  const model = factory();
  if (typeof module === "object" && module.exports) module.exports = model;
  else root.QDrawModel = model;
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";

  const MU_B_OVER_H = 13.9962449171;   // GHz/T (CODATA 2022, as units.py)
  const SCHEMA_VERSION = "0.3";
  const SNAP = 25;                      // nm
  const GAUSS_AREA = 0.25 * Math.sqrt(2 * Math.PI) * 0.9544997361036416;  // area / (A T), sigma = T/4
  const SPINS = ["d", "u", "+", "-"];
  const EXAMPLE_QASM = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\nh q[0];\ncx q[0], q[1];\n';

  function blankState() {
    return {
      name: "untitled", field: 0.3, material: null, materialG: 2.0,
      dots: [], couplings: [], pulses: [], notes: [],
      mode: "pulses", duration: 200, points: 201, tail: 0,
      circuit: { qasm: EXAMPLE_QASM, encoding: "ld", qubits: "", bits: "" },
      noise: { charge: false, sqrtPsd: 1.0, exponent: 1.0, fMax: 1.0, corrLength: 100,
               t2star: null, t1: null, tphi: null, realizations: 50, seed: 0 },
      keep: { sources: [], compiler: null, layout: {}, fieldXY: [0, 0] },
      view: { x: -150, y: -200, scale: 1 },
    };
  }

  const snap = (v) => Math.round(v / SNAP) * SNAP;
  const num = (v, fallback) => (Number.isFinite(Number(v)) && v !== "" && v !== null ? Number(v) : fallback);

  function nextId(st, prefix) {
    const used = new Set(st.dots.map((d) => d.id));
    let k = 0;
    while (used.has(prefix + k)) k += 1;
    return prefix + k;
  }

  function newDot(st, x, y) {
    const g = Number.isFinite(st.materialG) ? st.materialG : 2.0;
    return { id: nextId(st, "d"), x: snap(x), y: snap(y), g, bz: 0, offset: 0, sens: 0, spin: "d" };
  }

  function findDot(st, id) { return st.dots.find((d) => d.id === id) || null; }

  function couplingIndex(st, a, b) {
    return st.couplings.findIndex((c) => (c.a === a && c.b === b) || (c.a === b && c.b === a));
  }

  /** Larmor frequency (GHz) of a dot for fields along z. */
  function larmor(st, dot) {
    const g = typeof dot.g === "number" ? dot.g : 2.0;
    return Math.abs(MU_B_OVER_H * g * (st.field + dot.bz * 1e-3) + dot.offset * 1e-3);
  }

  /** Choose the host material: every dot (and every new dot) gets its g. */
  function setMaterial(st, id, g) {
    st.material = id || null;
    st.materialG = Number.isFinite(g) ? g : 2.0;
    st.dots.forEach((d) => { d.g = st.materialG; delete d.gRaw; });
  }

  /** Set each dot's local Bz from a linear gradient (mT per 100 nm along x) about the centroid. */
  function applyGradient(st, mtPer100nm) {
    if (!st.dots.length) return;
    const cx = st.dots.reduce((s, d) => s + d.x, 0) / st.dots.length;
    st.dots.forEach((d) => { d.bz = (mtPer100nm * (d.x - cx)) / 100; });
  }

  function renameDot(st, oldId, newId) {
    newId = String(newId).trim();
    if (!newId || newId === oldId) return false;
    if (findDot(st, newId)) throw new Error(`a dot named ${newId} already exists`);
    if (!/^[A-Za-z_][\w.-]*$/.test(newId)) throw new Error("dot names start with a letter and use letters, digits, _ . -");
    findDot(st, oldId).id = newId;
    st.couplings.forEach((c) => { if (c.a === oldId) c.a = newId; if (c.b === oldId) c.b = newId; });
    st.pulses.forEach((p) => {
      if (Array.isArray(p.target)) p.target = p.target.map((t) => (t === oldId ? newId : t));
      else if (p.target === oldId) p.target = newId;
    });
    st.circuit.qubits = st.circuit.qubits.split(/([;,\s]+)/).map((t) => (t === oldId ? newId : t)).join("");
    st.notes.forEach((n) => { n.targets = n.targets.map((t) => (Array.isArray(t) ? t.map((x) => (x === oldId ? newId : x)) : t === oldId ? newId : t)); });
    return true;
  }

  function removeDot(st, id) {
    st.dots = st.dots.filter((d) => d.id !== id);
    st.couplings = st.couplings.filter((c) => c.a !== id && c.b !== id);
    st.pulses = st.pulses.filter((p) => !(Array.isArray(p.target) ? p.target.includes(id) : p.target === id));
    st.notes.forEach((n) => { n.targets = n.targets.filter((t) => !(Array.isArray(t) ? t.includes(id) : t === id)); });
  }

  function removeCoupling(st, index) {
    const c = st.couplings[index];
    st.couplings.splice(index, 1);
    st.pulses = st.pulses.filter((p) => !(Array.isArray(p.target) &&
      ((p.target[0] === c.a && p.target[1] === c.b) || (p.target[0] === c.b && p.target[1] === c.a))));
    st.notes.forEach((n) => { n.targets = n.targets.filter((t) => !(Array.isArray(t) && sameTarget(t, [c.a, c.b]))); });
  }

  // -- notes -------------------------------------------------------------------------------------

  /** Same dot, or the same coupling in either order. */
  function sameTarget(t, u) {
    if (Array.isArray(t) !== Array.isArray(u)) return false;
    return Array.isArray(t) ? (t[0] === u[0] && t[1] === u[1]) || (t[0] === u[1] && t[1] === u[0]) : t === u;
  }

  function newNote(st, x, y, targets = []) {
    const used = new Set(st.notes.map((n) => n.id));
    let k = 0;
    while (used.has("n" + k)) k += 1;
    return { id: "n" + k, x: Math.round(x), y: Math.round(y), text: "", targets };
  }

  /** Point the note at a dot or coupling, or stop pointing at it. */
  function toggleNoteTarget(note, target) {
    const i = note.targets.findIndex((t) => sameTarget(t, target));
    if (i >= 0) note.targets.splice(i, 1);
    else note.targets.push(target);
  }

  /** New dots and couplings for a lattice stamp, placed with its corner at (x0, y0). */
  function stamp(st, kind, opts, x0, y0) {
    const s = num(opts.spacing, 100), J = num(opts.J, 0);
    const n = Math.max(1, Math.round(num(opts.n, 4)));
    const rows = Math.max(1, Math.round(num(opts.rows, 2))), cols = Math.max(1, Math.round(num(opts.cols, 3)));
    const pts = [], edges = [];
    const grid = (r, c) => r * cols + c;
    if (kind === "chain" || kind === "ring") {
      if (kind === "ring" && n > 2) {
        const R = s / (2 * Math.sin(Math.PI / n));
        for (let k = 0; k < n; k++) pts.push([R + R * Math.cos((2 * Math.PI * k) / n - Math.PI / 2), R + R * Math.sin((2 * Math.PI * k) / n - Math.PI / 2)]);
      } else {
        for (let k = 0; k < n; k++) pts.push([k * s, 0]);
      }
      for (let k = 0; k + 1 < n; k++) edges.push([k, k + 1]);
      if (kind === "ring" && n > 2) edges.push([n - 1, 0]);
    } else if (kind === "square" || kind === "ladder") {
      const R = kind === "ladder" ? 2 : rows, C = kind === "ladder" ? n : cols;
      for (let r = 0; r < R; r++) for (let c = 0; c < C; c++) pts.push([c * s, r * s]);
      for (let r = 0; r < R; r++) for (let c = 0; c < C; c++) {
        if (c + 1 < C) edges.push([r * C + c, r * C + c + 1]);
        if (r + 1 < R) edges.push([r * C + c, (r + 1) * C + c]);
      }
    } else if (kind === "triangular") {
      const h = (s * Math.sqrt(3)) / 2;
      for (let r = 0; r < rows; r++) for (let c = 0; c < cols; c++) pts.push([(c + 0.5 * (r % 2)) * s, r * h]);
      for (let r = 0; r < rows; r++) for (let c = 0; c < cols; c++) {
        if (c + 1 < cols) edges.push([grid(r, c), grid(r, c + 1)]);
        if (r + 1 < rows) {
          const nb = r % 2 === 0 ? [c - 1, c] : [c, c + 1];
          nb.forEach((cc) => { if (cc >= 0 && cc < cols) edges.push([grid(r, c), grid(r + 1, cc)]); });
        }
      }
    } else {
      throw new Error(`unknown lattice ${kind}`);
    }
    const temp = { dots: st.dots.slice() };
    const dots = pts.map(([x, y]) => {
      const d = newDot(temp, x0 + x, y0 + y);
      if (kind === "ring" || kind === "triangular") { d.x = Math.round(x0 + x); d.y = Math.round(y0 + y); }
      temp.dots.push(d);
      return d;
    });
    const couplings = edges.map(([i, j]) => ({ a: dots[i].id, b: dots[j].id, J, sens: 0, dm: [0, 0, 0] }));
    return { dots, couplings };
  }

  // -- pulses ------------------------------------------------------------------------------

  function pulseArea(p) {          // MHz ns
    const A = p.amplitude, T = p.duration;
    if (p.shape === "square") return A * T;
    if (p.shape === "ramp") return 0.5 * (num(p.start, 0) + A) * T;
    if (p.shape === "hann") return 0.5 * A * T;
    return GAUSS_AREA * A * T;
  }

  /** Human-readable effect: rotation angle for drives, accumulated exchange phase for exchange pulses. */
  function pulseEffect(p) {
    const turns = pulseArea(p) * 1e-3;        // GHz ns = cycles
    if (p.raw) return "";
    if (p.type === "drive") return `rotation ${(360 * turns).toFixed(1)}°`;
    if (p.type === "exchange") return `exchange phase ${(360 * turns).toFixed(1)}° (SWAP at 180°)`;
    return `phase ${(360 * turns).toFixed(1)}°`;
  }

  function segments(p) {
    const A = p.amplitude * 1e-3, T = p.duration;
    if (p.shape === "square") return [{ type: "constant", duration: T, value: A }];
    if (p.shape === "hann") return [{ type: "hann", duration: T, amplitude: A }];
    if (p.shape === "ramp") return [{ type: "ramp", duration: T, start: num(p.start, 0) * 1e-3, stop: A }];
    return [{ type: "gaussian", duration: T, amplitude: A, sigma: T / 4 }];
  }

  function newPulse(st, type, target) {
    const start = st.pulses.reduce((t, p) => Math.max(t, p.t0 + p.duration), 0);
    const base = { id: "p" + Date.now().toString(36) + Math.floor(Math.random() * 1e4), type, target,
                   t0: start, shape: type === "exchange" ? "square" : "gaussian", duration: 50 };
    if (type === "exchange") return { ...base, amplitude: 10 };            // 10 MHz for 50 ns = SWAP
    if (type === "drive") return { ...base, amplitude: 250 / (GAUSS_AREA * 50), frequency: null, phase: 0 };  // pi/2 in 50 ns
    return { ...base, amplitude: 1 };
  }

  // -- conversion ----------------------------------------------------------------------------

  function parseGroups(text) {
    const parts = String(text || "").split(";").map((g) => g.split(/[\s,]+/).filter(Boolean)).filter((g) => g.length);
    if (!parts.length) return null;
    return parts.map((g) => (g.length === 1 ? g[0] : g));
  }

  function toIR(st) {
    const dots = st.dots.map((d) => ({
      id: d.id, position: [d.x, d.y], g: d.gRaw !== undefined ? d.gRaw : d.g,
      local_field: [d.lfXY ? d.lfXY[0] : 0, d.lfXY ? d.lfXY[1] : 0, d.bz * 1e-3],
      frequency_offset: d.offset * 1e-3, charge_sensitivity: d.sens * 1e-3,
    }));
    const couplings = st.couplings.map((c) => ({
      dots: [c.a, c.b], J: c.J * 1e-3, dm_vector: c.dm || [0, 0, 0], charge_sensitivity: c.sens,
    }));
    // each mode runs only its own pulses: hand-made ones in pulses mode, compiled ones in circuit mode
    const instructions = st.mode === "circuit" ? [] : st.pulses.map((p) => {
      if (p.raw) return p.raw;
      if (p.type === "exchange") return { type: "exchange", dots: p.target.slice(), t0: p.t0, waveform: segments(p) };
      if (p.type === "drive") {
        return { type: "drive", targets: { [p.target]: [1, 0] }, frequency: p.frequency === null || p.frequency === "" ? null : Number(p.frequency),
                 phase: (num(p.phase, 0) * Math.PI) / 180, t0: p.t0, waveform: segments(p) };
      }
      return { type: "detuning", dot: p.target, t0: p.t0, waveform: segments(p) };
    });
    const n = st.noise, sources = [];
    if (n.charge) {
      sources.push({ type: "charge_noise", sqrt_psd_1hz: num(n.sqrtPsd, 0), exponent: num(n.exponent, 1),
                     f_min: 1e-9, f_max: num(n.fMax, 1) * 1e-3,
                     correlation_length: n.corrLength === null || n.corrLength === "" ? null : num(n.corrLength, null) });
    }
    if (num(n.t2star, 0) > 0) sources.push({ type: "quasistatic_frequency", sigma: Math.SQRT2 / (2 * Math.PI * Number(n.t2star)), dots: null, correlation: null, correlation_length: null });
    if (num(n.t1, 0) > 0) sources.push({ type: "relaxation", T1: Number(n.t1), dots: null, excited_population: 0 });
    if (num(n.tphi, 0) > 0) sources.push({ type: "dephasing", Tphi: Number(n.tphi), dots: null });
    sources.push(...st.keep.sources);
    const spins = st.dots.map((d) => d.spin || "d").join("") || "d";
    const pairs = st.couplings.filter((c) => c.singlet).map((c) => [c.a, c.b]);
    const doc = {
      schema_version: SCHEMA_VERSION,
      device: { name: st.name, magnetic_field: [st.keep.fieldXY[0], st.keep.fieldXY[1], st.field], dots, couplings,
                material: st.material || null },
      initial_state: pairs.length ? { type: "singlets", pairs, others: "d", spins } : { type: "product", spins },
      times: [0, Math.max(num(st.duration, 200), 1)],
      schedule: { instructions },
      noise: { sources, realizations: Math.max(1, Math.round(num(n.realizations, 50))), seed: Math.round(num(n.seed, 0)) },
      frame: { type: "lab" },
      observables: [],
      circuit: st.mode === "circuit"
        ? { qasm: st.circuit.qasm, encoding: st.circuit.encoding, qubits: parseGroups(st.circuit.qubits), t0: 0 }
        : null,
      compiler: st.keep.compiler || { single_qubit: null, two_qubit: null, qubit_frequencies: null, drive_crosstalk: {} },
      layout: { ...st.keep.layout, gui: { mode: st.mode, duration: num(st.duration, 200), points: num(st.points, 201),
                                          tail: num(st.tail, 0), bits: st.circuit.bits || "", view: st.view,
                                          notes: st.notes.map((n) => ({ text: n.text, position: [n.x, n.y], targets: n.targets })) } },
    };
    return doc;
  }

  function fromIR(doc) {
    const st = blankState();
    const dev = doc.device || { dots: [], couplings: [] };
    const layout = { ...(doc.layout || {}) };
    const gui = layout.gui || {};
    delete layout.gui;
    st.keep.layout = layout;
    st.name = dev.name || "untitled";
    st.material = dev.material || null;
    const B = dev.magnetic_field || [0, 0, 0];
    st.field = B[2];
    st.keep.fieldXY = [B[0], B[1]];
    const init = doc.initial_state || {};
    const nDots = (dev.dots || []).length;
    const spins = init.type === "product" ? init.spins
      : init.type === "singlets" ? init.spins || String(init.others || "d").repeat(nDots) : "";
    const toEditorSpin = { d: "d", "0": "d", "↓": "d", u: "u", "1": "u", "↑": "u", "+": "+", "-": "-" };
    st.dots = (dev.dots || []).map((d, k) => {
      const lf = d.local_field || [0, 0, 0];
      const dot = { id: d.id, x: (d.position || [0, 0])[0], y: (d.position || [0, 0])[1],
                    g: typeof d.g === "number" ? d.g : 2.0, bz: lf[2] * 1e3, offset: num(d.frequency_offset, 0) * 1e3,
                    sens: num(d.charge_sensitivity, 0) * 1e3, spin: toEditorSpin[spins[k]] || "d" };
      if (typeof d.g !== "number" && d.g !== undefined) dot.gRaw = d.g;
      if (lf[0] || lf[1]) dot.lfXY = [lf[0], lf[1]];
      return dot;
    });
    const scalarGs = st.dots.filter((d) => !d.gRaw).map((d) => d.g);
    st.materialG = scalarGs.length && scalarGs.every((g) => g === scalarGs[0]) ? scalarGs[0] : (st.material ? NaN : 2.0);
    st.couplings = (dev.couplings || []).map((c) => ({ a: c.dots[0], b: c.dots[1], J: num(c.J, 0) * 1e3,
                                                     sens: num(c.charge_sensitivity, 0), dm: c.dm_vector || [0, 0, 0] }));
    if (init.type === "singlets") {
      (init.pairs || []).forEach(([a, b]) => {        // a singlet on uncoupled dots gets a J = 0 coupling
        let k = couplingIndex(st, a, b);
        if (k < 0) { st.couplings.push({ a, b, J: 0, sens: 0, dm: [0, 0, 0] }); k = st.couplings.length - 1; }
        st.couplings[k].singlet = true;
      });
    }
    st.pulses = ((doc.schedule || {}).instructions || []).map((ins, k) => {
      const id = "p" + k;
      const wf = ins.waveform || [];
      const simple = wf.length === 1 && ["constant", "hann", "gaussian", "ramp"].includes(wf[0].type) &&
        !(ins.type === "exchange" && (ins.frequency || ins.chirp)) &&
        !(wf[0].type === "gaussian" && Math.abs(wf[0].sigma - wf[0].duration / 4) > 1e-9) &&
        !(ins.type === "drive" && Object.keys(ins.targets).length !== 1);
      if (!simple) {
        const target = ins.type === "exchange" ? ins.dots : ins.type === "drive" ? Object.keys(ins.targets)[0] : ins.dot;
        const dur = wf.reduce((s, seg) => s + (seg.duration || seg.dt * (seg.values || []).length), 0);
        return { id, type: ins.type, target, t0: ins.t0 || 0, duration: dur, shape: "custom", amplitude: 0, raw: ins };
      }
      const seg = wf[0];
      const shape = seg.type === "constant" ? "square" : seg.type;
      const amplitude = (seg.type === "constant" ? seg.value : seg.type === "ramp" ? seg.stop : seg.amplitude) * 1e3;
      const p = { id, type: ins.type, t0: ins.t0 || 0, shape, duration: seg.duration, amplitude };
      if (seg.type === "ramp") p.start = seg.start * 1e3;
      if (ins.type === "exchange") p.target = ins.dots.slice();
      else if (ins.type === "drive") {
        p.target = Object.keys(ins.targets)[0];
        p.frequency = ins.frequency === undefined ? null : ins.frequency;
        p.phase = ((ins.phase || 0) * 180) / Math.PI;
      } else p.target = ins.dot;
      return p;
    });
    const noise = doc.noise || {};
    st.noise.realizations = num(noise.realizations, 50);
    st.noise.seed = noise.seed === null || noise.seed === undefined ? 0 : noise.seed;
    (noise.sources || []).forEach((s) => {
      const defaultBand = Math.abs(num(s.f_min, 1e-9) - 1e-9) < 1e-15;
      if (s.type === "charge_noise" && !st.noise.charge && defaultBand) {
        Object.assign(st.noise, { charge: true, sqrtPsd: s.sqrt_psd_1hz, exponent: num(s.exponent, 1),
                                  fMax: num(s.f_max, 1e-3) * 1e3,
                                  corrLength: s.correlation_length === undefined ? null : s.correlation_length });
      } else if (s.type === "quasistatic_frequency" && st.noise.t2star === null && typeof s.sigma === "number" &&
                 !s.dots && !s.correlation && !s.correlation_length && s.sigma > 0) {
        st.noise.t2star = Math.SQRT2 / (2 * Math.PI * s.sigma);
      } else if (s.type === "relaxation" && st.noise.t1 === null && !s.dots && !s.excited_population) {
        st.noise.t1 = s.T1;
      } else if (s.type === "dephasing" && st.noise.tphi === null && !s.dots) {
        st.noise.tphi = s.Tphi;
      } else {
        st.keep.sources.push(s);
      }
    });
    if (doc.compiler) st.keep.compiler = doc.compiler;
    if (doc.circuit) {
      st.mode = "circuit";
      st.circuit.qasm = doc.circuit.qasm;
      st.circuit.encoding = doc.circuit.encoding || "ld";
      st.circuit.qubits = (doc.circuit.qubits || []).map((g) => (Array.isArray(g) ? g.join(", ") : g)).join("; ");
    }
    if (gui.mode) st.mode = gui.mode;
    if (gui.duration) st.duration = gui.duration;
    else if (doc.times && doc.times.length) st.duration = doc.times[doc.times.length - 1] || 200;
    if (gui.points) st.points = gui.points;
    if (gui.tail !== undefined) st.tail = gui.tail;
    if (gui.bits) st.circuit.bits = gui.bits;
    if (gui.view) st.view = gui.view;
    st.notes = (gui.notes || []).map((n, k) => ({ id: "n" + k, x: num((n.position || [])[0], 0), y: num((n.position || [])[1], 0),
                                                  text: String(n.text || ""), targets: Array.isArray(n.targets) ? n.targets : [] }));
    return st;
  }

  return { MU_B_OVER_H, SCHEMA_VERSION, SNAP, SPINS, GAUSS_AREA, blankState, snap, nextId, newDot, findDot,
           couplingIndex, larmor, applyGradient, setMaterial, renameDot, removeDot, removeCoupling, stamp, pulseArea,
           sameTarget, newNote, toggleNoteTarget,
           pulseEffect, segments, newPulse, parseGroups, toIR, fromIR };
});
