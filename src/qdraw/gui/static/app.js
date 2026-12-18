/* QDraw schematic editor. Talks to the local QDraw server; all physics happens there. */
(function () {
  "use strict";
  const M = window.QDrawModel;
  const SVG = "http://www.w3.org/2000/svg";
  const STORE = "qdraw.editor.v1";
  // categorical traces, fixed order; validated for colour-vision deficiencies and 3:1 contrast on the dark panel
  const COLORS = ["#338CED", "#E76624", "#00A888", "#D28E05", "#E24D8B", "#0AAC23", "#9887EF", "#EB6263"];
  const ENCODINGS = [["ld", "Single spin (LD)", 1], ["st", "Singlet-triplet (ST)", 2], ["eo", "Exchange-only (EO)", 3]];
  const $ = (sel, root = document) => root.querySelector(sel);

  let state = restore() || M.blankState();
  let selection = null;          // {kind: "dot", id} | {kind: "coupling", index} | {kind: "pulse", id} | {kind: "note", id}
  let pointing = null;           // id of the note whose targets are being picked on the canvas
  let tool = "select";
  let info = null;               // last answer from /api/prepare or /api/run
  let results = null;            // last finished run
  let resultsDoc = null;
  let probe = null;              // probed dot id
  let family = "spins";
  let hidden = new Set();
  let job = null;
  let drag = null;
  let materialCatalog = [];      // from /api/materials: [{id, name, g_factor, larmor_per_tesla, rows, sources, notes}]
  let spaceHeld = false;
  const history = { past: [], future: [] };

  // -- small helpers ------------------------------------------------------------------------
  function svgEl(tag, attrs = {}, parent = null) {
    const node = document.createElementNS(SVG, tag);
    for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
    if (parent) parent.appendChild(node);
    return node;
  }
  function h(tag, attrs = {}, ...children) {
    const node = document.createElement(tag);
    for (const [k, v] of Object.entries(attrs)) {
      if (k === "on") for (const [ev, fn] of Object.entries(v)) node.addEventListener(ev, fn);
      else if (k === "text") node.textContent = v;
      else if (v === true) node.setAttribute(k, "");
      else if (v !== false && v !== null && v !== undefined) node.setAttribute(k, v);
    }
    children.flat().forEach((c) => c !== null && c !== undefined && node.append(c));
    return node;
  }
  const fmt = (v, digits = 4) => (Number.isFinite(v) ? Number(v.toPrecision(digits)).toString() : "");
  const isTyping = (e) => ["INPUT", "TEXTAREA", "SELECT"].includes(e.target.tagName);

  function setStatus(text, kind = "") {
    const s = $("#status");
    s.textContent = text;
    s.className = kind;
  }

  // -- history and persistence ----------------------------------------------------------------
  function snapshot() { const { view, ...rest } = state; return JSON.stringify(rest); }
  function checkpoint() {
    history.past.push(snapshot());
    if (history.past.length > 100) history.past.shift();
    history.future = [];
  }
  function restoreSnapshot(text) {
    const view = state.view;
    state = { ...JSON.parse(text), view };
    selection = null;
    refreshAll();
  }
  function undo() { if (history.past.length) { history.future.push(snapshot()); restoreSnapshot(history.past.pop()); } }
  function redo() { if (history.future.length) { history.past.push(snapshot()); restoreSnapshot(history.future.pop()); } }

  let saveTimer = null;
  function persist() {
    clearTimeout(saveTimer);
    saveTimer = setTimeout(() => { try { localStorage.setItem(STORE, JSON.stringify(state)); } catch (e) { /* storage full or blocked */ } }, 400);
  }
  function restore() {
    try {
      const text = localStorage.getItem(STORE);
      if (!text) return null;
      return { ...M.blankState(), ...JSON.parse(text) };
    } catch (e) { return null; }
  }

  /** Something changed: redraw everything except the panel the user is typing in. */
  function changed(except = null) {
    persist();
    info = null;
    renderCanvas();
    if (except !== "props") renderProps();
    if (except !== "setup") renderSetup();
    if (except !== "pulses") renderPulses();
    if (except !== "circuit") renderCircuit();
  }
  function refreshAll() { persist(); renderCanvas(); renderProps(); renderSetup(); renderPulses(); renderCircuit(); renderResults(); }

  // -- view ------------------------------------------------------------------------------------
  const canvas = $("#canvas");
  function viewSize() {
    const r = canvas.getBoundingClientRect();
    return { w: r.width || 800, h: r.height || 500, left: r.left || 0, top: r.top || 0 };
  }
  function updateViewBox() {
    const { w, h: hh } = viewSize();
    const v = state.view;
    canvas.setAttribute("viewBox", `${v.x} ${v.y} ${w / v.scale} ${hh / v.scale}`);
    $("#scale").textContent = `Grid: 25 nm, zoom ${Math.round(v.scale * 100)}%`;
  }
  function toWorld(e) {
    const { left, top } = viewSize();
    return { x: state.view.x + (e.clientX - left) / state.view.scale, y: state.view.y + (e.clientY - top) / state.view.scale };
  }
  function fitView() {
    const { w, h: hh } = viewSize();
    if (!state.dots.length) {
      state.view = { x: -w / 2, y: -hh / 2, scale: 1 };
    } else {
      const boxes = [...document.querySelectorAll("[data-note] .annotation-box")];
      const size = (n) => { const b = boxes.find((el) => el.closest("[data-note]").dataset.note === n.id);
                            return b && b.offsetWidth ? [b.offsetWidth, b.offsetHeight] : [200, 60]; };
      const xs = state.dots.map((d) => d.x).concat(state.notes.flatMap((n) => [n.x, n.x + size(n)[0] - 60])),
            ys = state.dots.map((d) => d.y).concat(state.notes.flatMap((n) => [n.y + 40, n.y + size(n)[1] - 40]));
      const [x0, x1, y0, y1] = [Math.min(...xs) - 80, Math.max(...xs) + 80, Math.min(...ys) - 80, Math.max(...ys) + 80];
      const scale = Math.max(0.2, Math.min(3, Math.min(w / (x1 - x0), hh / (y1 - y0))));
      state.view = { scale, x: (x0 + x1) / 2 - w / (2 * scale), y: (y0 + y1) / 2 - hh / (2 * scale) };
    }
    updateViewBox();
    persist();
  }

  // -- canvas rendering ------------------------------------------------------------------------
  const SPIN_PATHS = {
    u: "M0 7V-7M-4.5 -2.5L0 -7L4.5 -2.5", d: "M0 -7V7M-4.5 2.5L0 7L4.5 2.5",
    "+": "M-7 0H7M2.5 -4.5L7 0L2.5 4.5", "-": "M7 0H-7M-2.5 -4.5L-7 0L-2.5 4.5",
  };
  const SPIN_NAMES = { d: "down", u: "up", "+": "+x", "-": "-x" };

  function declaredQubits(qasm) {
    let n = 0;
    for (const m of String(qasm).matchAll(/qubit\s*(?:\[\s*(\d+)\s*\])?\s+[A-Za-z_]\w*|qreg\s+\w+\s*\[\s*(\d+)\s*\]/g)) {
      n += Number(m[1] || m[2] || 1);
    }
    return n;
  }
  /** Qubit groups for display: compiled ones if known, else the editor's assignment or dots in order. */
  function displayGroups() {
    if (state.mode !== "circuit") return [];
    if (info && info.groups) return info.groups;
    const given = M.parseGroups(state.circuit.qubits);
    if (given) return given.map((g) => (Array.isArray(g) ? g : [g]));
    const size = (ENCODINGS.find((e) => e[0] === state.circuit.encoding) || ENCODINGS[0])[2];
    const n = Math.min(declaredQubits(state.circuit.qasm), Math.floor(state.dots.length / size));
    const out = [];
    for (let k = 0; k < n; k++) out.push(state.dots.slice(k * size, (k + 1) * size).map((d) => d.id));
    return out;
  }
  /** Groups whose consecutive dots are not coupled (encoded qubits need those couplings). */
  function brokenGroups(groups) {
    return groups.map((g, k) => ({ k, missing: g.slice(1).map((id, i) => [g[i], id]).filter(([a, b]) => M.couplingIndex(state, a, b) < 0) }))
      .filter((x) => x.missing.length);
  }
  function pulsedPairs() {
    const set = new Set();
    state.pulses.forEach((p) => { if (p.type === "exchange") set.add([...p.target].sort().join("|")); });
    return set;
  }
  /** dot id -> partner, for couplings that start in a singlet (pulses mode only). */
  function singletPartners() {
    const m = new Map();
    if (state.mode === "pulses") state.couplings.forEach((c) => { if (c.singlet) { m.set(c.a, c.b); m.set(c.b, c.a); } });
    return m;
  }

  function renderCanvas() {
    updateViewBox();
    canvas.dataset.tool = tool;
    const gLayer = $("#layer-groups"), cLayer = $("#layer-couplings"), dLayer = $("#layer-dots");
    gLayer.replaceChildren(); cLayer.replaceChildren(); dLayer.replaceChildren();
    $("#hint").hidden = state.dots.length > 0;

    const groups = displayGroups();
    const broken = new Set(brokenGroups(groups).map((b) => b.k));
    const qubitOf = new Map();
    groups.forEach((g, k) => {
      const pts = g.map((id) => M.findDot(state, id)).filter(Boolean);
      if (!pts.length) return;
      g.forEach((id) => qubitOf.set(id, k));
      const gg = svgEl("g", { class: `qubit-group${broken.has(k) ? " broken" : ""}` }, gLayer);
      const d = pts.length === 1 ? `M${pts[0].x} ${pts[0].y}h0.01` : "M" + pts.map((p) => `${p.x} ${p.y}`).join("L");
      svgEl("path", { d, "stroke-width": 50 }, gg);
    });

    const pulsed = pulsedPairs();
    const singletOf = singletPartners();
    state.couplings.forEach((c, i) => {
      const a = M.findDot(state, c.a), b = M.findDot(state, c.b);
      if (!a || !b) return;
      const sel = selection && selection.kind === "coupling" && selection.index === i;
      const isPulsed = pulsed.has([c.a, c.b].sort().join("|"));
      const singlet = c.singlet && state.mode === "pulses";
      const probed = results && (probe === `${c.a}–${c.b}` || probe === `${c.b}–${c.a}`);
      const g = svgEl("g", { class: `coupling${sel ? " selected" : ""}${isPulsed ? " pulsed" : ""}${singlet ? " singlet" : ""}${probed ? " probed" : ""}`, "data-coupling": i }, cLayer);
      const dx = b.x - a.x, dy = b.y - a.y, L = Math.hypot(dx, dy) || 1;
      const nx = -dy / L, ny = dx / L, mx = (a.x + b.x) / 2, my = (a.y + b.y) / 2;
      svgEl("line", { class: "hit", x1: a.x, y1: a.y, x2: b.x, y2: b.y }, g);
      svgEl("line", { class: "wire", x1: a.x, y1: a.y, x2: b.x, y2: b.y }, g);
      svgEl("line", { class: "barrier", x1: mx - 9 * nx, y1: my - 9 * ny, x2: mx + 9 * nx, y2: my + 9 * ny }, g);
      const label = c.J ? `J ${fmt(c.J, 3)} MHz` : isPulsed ? "pulsed" : "";
      if (label) {
        // place the label beside the barrier, on the side the wire's normal points to
        const anchor = Math.abs(nx) > Math.abs(ny) ? (nx > 0 ? "start" : "end") : "middle";
        const off = anchor === "middle" ? 20 : 14;
        const t = svgEl("text", { x: mx + off * nx, y: my + off * ny + 4, "text-anchor": anchor }, g);
        t.textContent = label;
      }
    });

    const wireSource = drag && drag.kind === "wire" ? drag.from : null;
    state.dots.forEach((d) => {
      const sel = selection && selection.kind === "dot" && selection.id === d.id;
      const cls = ["dot", sel && "selected", probe === d.id && results && "probed", wireSource === d.id && "wire-source"].filter(Boolean).join(" ");
      const g = svgEl("g", { class: cls, "data-dot": d.id, transform: `translate(${d.x} ${d.y})` }, dLayer);
      const title = svgEl("title", {}, g);
      title.textContent = `${d.id}: ${fmt(M.larmor(state, d), 6)} GHz`;
      svgEl("circle", { class: "body", r: 15 }, g);
      if (qubitOf.has(d.id)) {
        const t = svgEl("text", { class: "qlabel" }, g);
        t.textContent = `q${qubitOf.get(d.id)}`;
      } else if (singletOf.has(d.id)) {
        svgEl("text", { class: "qlabel" }, g).textContent = "S";
      } else if (state.mode === "pulses") {
        svgEl("path", { class: "spin", d: SPIN_PATHS[d.spin] || SPIN_PATHS.d }, g);
      }
      const name = svgEl("text", { class: "name", x: 18, y: -14 }, g);
      name.textContent = d.id;
    });
    renderNotes();
  }

  // -- notes: text boxes with LaTeX, leader lines to their dots and couplings ---------------------------
  const MATH = [{ left: "$$", right: "$$", display: true }, { left: "\\[", right: "\\]", display: true },
                { left: "$", right: "$", display: false }, { left: "\\(", right: "\\)", display: false }];
  function renderMath(el) {
    if (window.renderMathInElement) window.renderMathInElement(el, { delimiters: MATH, throwOnError: false });
  }
  function findNote(id) { return state.notes.find((n) => n.id === id) || null; }
  /** Where a leader ends: a dot's edge or a coupling's barrier. */
  function targetPoint(t) {
    if (Array.isArray(t)) {
      const a = M.findDot(state, t[0]), b = M.findDot(state, t[1]);
      return a && b ? { x: (a.x + b.x) / 2, y: (a.y + b.y) / 2, r: 7 } : null;
    }
    const d = M.findDot(state, t);
    return d ? { x: d.x, y: d.y, r: 18 } : null;
  }
  function renderNotes() {
    const nLayer = $("#layer-notes"), lLayer = $("#layer-leaders");
    nLayer.replaceChildren(); lLayer.replaceChildren();
    canvas.classList.toggle("pointing", Boolean(pointing));
    state.notes.forEach((n) => {
      const sel = selection && selection.kind === "note" && selection.id === n.id;
      const g = svgEl("g", { class: `annotation${sel ? " selected" : ""}${pointing === n.id ? " pointing" : ""}`, "data-note": n.id }, nLayer);
      // a roomy, unclipped frame: the box sizes itself; leaders use its measured size
      const fo = svgEl("foreignObject", { x: n.x, y: n.y, width: 260, height: 600 }, g);
      const box = h("div", { class: `annotation-box${n.text ? "" : " empty"}`, text: n.text || "Note" });
      fo.append(box);
      renderMath(box);
      const w = box.offsetWidth || 120, hh = box.offsetHeight || 30;      // 0 where nothing is laid out (tests)
      n.targets.forEach((t) => {
        const p = targetPoint(t);
        if (!p) return;
        const bx = Math.max(n.x, Math.min(p.x, n.x + w)), by = Math.max(n.y, Math.min(p.y, n.y + hh));
        const L = Math.hypot(p.x - bx, p.y - by);
        if (L <= p.r) return;
        const ex = p.x - ((p.x - bx) * p.r) / L, ey = p.y - ((p.y - by) * p.r) / L;
        svgEl("line", { class: `leader${sel ? " selected" : ""}`, x1: bx, y1: by, x2: ex, y2: ey }, lLayer);
        svgEl("circle", { class: `leader-end${sel ? " selected" : ""}`, cx: ex, cy: ey, r: 2.5 }, lLayer);
      });
    });
  }
  // KaTeX fonts load on first use and change the boxes' size: redraw the leaders then
  if (document.fonts && document.fonts.addEventListener) document.fonts.addEventListener("loadingdone", () => renderNotes());

  function addNote(x, y, targets) {
    checkpoint();
    const n = M.newNote(state, x, y, targets);
    state.notes.push(n);
    selection = { kind: "note", id: n.id };
    setTool("select");
    changed();
    const ta = $("#f-note-text");
    if (ta) ta.focus();
  }
  function setPointing(id) {
    pointing = id;
    setStatus(id ? "Click dots and couplings to point the note at them, again to remove. Esc or Done to finish." : "");
    renderCanvas(); renderProps();
  }

  // -- canvas interaction ------------------------------------------------------------------------
  function addDotAt(x, y) {
    const near = state.dots.find((d) => Math.hypot(d.x - x, d.y - y) < 20);
    if (near) { selection = { kind: "dot", id: near.id }; changed(); return; }
    checkpoint();
    const d = M.newDot(state, x, y);
    state.dots.push(d);
    selection = { kind: "dot", id: d.id };
    changed();
  }
  function addCoupling(a, b) {
    if (a === b) return;
    if (M.couplingIndex(state, a, b) >= 0) { setStatus(`${a} and ${b} are already coupled`); return; }
    checkpoint();
    state.couplings.push({ a, b, J: 0, sens: 0, dm: [0, 0, 0] });
    selection = { kind: "coupling", index: state.couplings.length - 1 };
    setStatus(`Coupled ${a} and ${b}. Set J or add an exchange pulse.`);
    changed();
  }
  function deleteSelection() {
    if (!selection) return;
    checkpoint();
    if (selection.kind === "dot") M.removeDot(state, selection.id);
    else if (selection.kind === "coupling") M.removeCoupling(state, selection.index);
    else if (selection.kind === "pulse") state.pulses = state.pulses.filter((p) => p.id !== selection.id);
    else if (selection.kind === "note") state.notes = state.notes.filter((n) => n.id !== selection.id);
    selection = null;
    pointing = null;
    changed();
  }

  canvas.addEventListener("mousedown", (e) => {
    canvas.focus();
    const w = toWorld(e);
    const dotEl = e.target.closest("[data-dot]");
    const cEl = e.target.closest("[data-coupling]");
    const noteEl = e.target.closest("[data-note]");
    if (e.button === 1 || (e.button === 0 && spaceHeld)) {
      drag = { kind: "pan", sx: e.clientX, sy: e.clientY, vx: state.view.x, vy: state.view.y, moved: false };
      canvas.classList.add("panning");
      e.preventDefault();
      return;
    }
    if (e.button !== 0) return;
    if (pointing && findNote(pointing) && (dotEl || cEl)) {
      const c = cEl && state.couplings[Number(cEl.dataset.coupling)];
      checkpoint();
      M.toggleNoteTarget(findNote(pointing), dotEl ? dotEl.dataset.dot : [c.a, c.b]);
      changed();
      return;
    }
    if (pointing && !noteEl) { setPointing(null); return; }
    if (tool === "note" && !noteEl) {
      const w0 = toWorld(e);
      if (dotEl) { const d = M.findDot(state, dotEl.dataset.dot); addNote(d.x + 40, d.y - 100, [d.id]); }
      else if (cEl) { const c = state.couplings[Number(cEl.dataset.coupling)]; const p = targetPoint([c.a, c.b]); addNote(p.x + 30, p.y + 50, [[c.a, c.b]]); }
      else addNote(w0.x, w0.y, []);
      return;
    }
    if (noteEl) {
      selection = { kind: "note", id: noteEl.dataset.note };
      if (tool === "delete") { deleteSelection(); return; }
      const n = findNote(selection.id);
      drag = { kind: "note", id: n.id, ox: w.x - n.x, oy: w.y - n.y, moved: false };
      renderCanvas(); renderProps(); renderPulses();
      return;
    }
    if (tool === "delete") {
      if (dotEl) { selection = { kind: "dot", id: dotEl.dataset.dot }; deleteSelection(); }
      else if (cEl) { selection = { kind: "coupling", index: Number(cEl.dataset.coupling) }; deleteSelection(); }
      return;
    }
    if (tool === "wire") {
      if (dotEl) { drag = { kind: "wire", from: dotEl.dataset.dot }; renderCanvas(); }
      return;
    }
    if (tool === "dot" && !dotEl) { addDotAt(M.snap(w.x), M.snap(w.y)); return; }
    if (dotEl) {
      const d = M.findDot(state, dotEl.dataset.dot);
      if (e.detail === 2 && state.mode === "pulses") {   // double-click cycles the initial spin; the redraw on
        cycleSpin(d);                                     // the first press stops the browser's own dblclick
        return;
      }
      selection = { kind: "dot", id: d.id };
      if (results) probe = d.id;
      drag = { kind: "move", id: d.id, ox: w.x - d.x, oy: w.y - d.y, moved: false };
      renderCanvas(); renderProps(); renderPulses(); if (results) renderResults();
    } else if (cEl) {
      selection = { kind: "coupling", index: Number(cEl.dataset.coupling) };
      const c = state.couplings[selection.index];
      if (results && c) { probe = `${c.a}–${c.b}`; if (!(`PS[${probe}]` in results.expectations)) probe = `${c.b}–${c.a}`; }
      renderCanvas(); renderProps(); renderPulses(); if (results) renderResults();
    } else {
      drag = { kind: "pan", sx: e.clientX, sy: e.clientY, vx: state.view.x, vy: state.view.y, moved: false, deselect: true };
    }
  });

  window.addEventListener("mousemove", (e) => {
    if (!drag) return;
    const w = toWorld(e);
    if (drag.kind === "pan") {
      const dx = (e.clientX - drag.sx) / state.view.scale, dy = (e.clientY - drag.sy) / state.view.scale;
      if (Math.abs(dx) + Math.abs(dy) > 2) { drag.moved = true; canvas.classList.add("panning"); }
      state.view.x = drag.vx - dx; state.view.y = drag.vy - dy;
      updateViewBox();
    } else if (drag.kind === "move") {
      const d = M.findDot(state, drag.id);
      const nx = M.snap(w.x - drag.ox), ny = M.snap(w.y - drag.oy);
      if (d && (nx !== d.x || ny !== d.y)) {
        if (!drag.moved) { checkpoint(); drag.moved = true; }
        d.x = nx; d.y = ny;
        renderCanvas();
      }
    } else if (drag.kind === "note") {
      const n = findNote(drag.id);
      const nx = Math.round(w.x - drag.ox), ny = Math.round(w.y - drag.oy);
      if (n && (nx !== n.x || ny !== n.y)) {
        if (!drag.moved) { checkpoint(); drag.moved = true; }
        n.x = nx; n.y = ny;
        renderNotes();
      }
    } else if (drag.kind === "wire") {
      const a = M.findDot(state, drag.from);
      const r = $("#rubber");
      r.setAttribute("x1", a.x); r.setAttribute("y1", a.y); r.setAttribute("x2", w.x); r.setAttribute("y2", w.y);
      r.setAttribute("visibility", "visible");
    }
  });

  window.addEventListener("mouseup", (e) => {
    if (!drag) return;
    const d = drag;
    drag = null;
    canvas.classList.remove("panning");
    $("#rubber").setAttribute("visibility", "hidden");
    if (d.kind === "wire") {
      const target = e.target.closest && e.target.closest("[data-dot]");
      if (target) addCoupling(d.from, target.dataset.dot);
      else renderCanvas();
    } else if (d.kind === "pan") {
      if (!d.moved && d.deselect) { selection = null; renderCanvas(); renderProps(); renderPulses(); }
      persist();
    } else if ((d.kind === "move" || d.kind === "note") && d.moved) {
      changed();
    }
  });

  canvas.addEventListener("wheel", (e) => {
    e.preventDefault();
    const w = toWorld(e);
    const v = state.view;
    const scale = Math.max(0.2, Math.min(6, v.scale * Math.exp(-e.deltaY * 0.0015)));
    v.x = w.x - (w.x - v.x) * (v.scale / scale);
    v.y = w.y - (w.y - v.y) * (v.scale / scale);
    v.scale = scale;
    updateViewBox();
    persist();
  }, { passive: false });

  function cycleSpin(d) {
    checkpoint();
    d.spin = M.SPINS[(M.SPINS.indexOf(d.spin) + 1) % M.SPINS.length];
    changed();
  }

  // palette drag-and-drop
  document.querySelectorAll(".palette").forEach((btn) => {
    btn.addEventListener("dragstart", (e) => { e.dataTransfer.setData("text/plain", "qdraw-dot"); e.dataTransfer.effectAllowed = "copy"; });
  });
  const stage = $("#stage");
  stage.addEventListener("dragover", (e) => { e.preventDefault(); if (e.dataTransfer) e.dataTransfer.dropEffect = "copy"; });
  stage.addEventListener("drop", (e) => {
    e.preventDefault();
    if (e.dataTransfer && e.dataTransfer.getData("text/plain") !== "qdraw-dot") return;
    const w = toWorld(e);
    addDotAt(M.snap(w.x), M.snap(w.y));
  });

  // -- tools and keyboard -------------------------------------------------------------------------
  function setTool(t) {
    tool = t;
    document.querySelectorAll(".tool").forEach((b) => b.setAttribute("aria-pressed", String(b.dataset.tool === t)));
    renderCanvas();
  }
  document.querySelectorAll(".tool").forEach((b) => b.addEventListener("click", () => setTool(b.dataset.tool)));

  window.addEventListener("keydown", (e) => {
    const mod = e.ctrlKey || e.metaKey;
    if (mod && e.key === "Enter") { e.preventDefault(); run(); return; }
    if (mod && (e.key === "s" || e.key === "S")) { e.preventDefault(); save(); return; }
    if (mod && (e.key === "o" || e.key === "O")) { e.preventDefault(); $("#file-input").click(); return; }
    if (isTyping(e)) return;
    if (mod && (e.key === "z" || e.key === "Z")) { e.preventDefault(); (e.shiftKey ? redo : undo)(); return; }
    if (mod && (e.key === "y" || e.key === "Y")) { e.preventDefault(); redo(); return; }
    if (mod) return;
    if (e.key === " ") { spaceHeld = true; return; }
    const keys = { s: "select", v: "select", d: "dot", w: "wire", n: "note", x: "delete" };
    if (keys[e.key.toLowerCase()]) { setTool(keys[e.key.toLowerCase()]); return; }
    if (e.key === "f" || e.key === "F") { fitView(); return; }
    if (e.key === "Escape") {
      drag = null; $("#rubber").setAttribute("visibility", "hidden");
      if (pointing) { setPointing(null); return; }
      selection = null; setTool("select"); renderProps(); renderPulses(); return;
    }
    if (e.key === "Delete" || e.key === "Backspace") { e.preventDefault(); deleteSelection(); return; }
    const nudge = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1] }[e.key];
    if (nudge && selection && selection.kind === "dot") {
      e.preventDefault();
      checkpoint();
      const d = M.findDot(state, selection.id);
      d.x += nudge[0] * M.SNAP; d.y += nudge[1] * M.SNAP;
      changed();
    }
  });
  window.addEventListener("keyup", (e) => { if (e.key === " ") spaceHeld = false; });
  window.addEventListener("resize", updateViewBox);

  // -- form helpers --------------------------------------------------------------------------------
  function numberField(panel, label, value, apply, opts = {}) {
    const id = `f-${panel}-${label.replace(/\W+/g, "-")}`;
    const input = h("input", { id, type: "number", step: opts.step || "any", min: opts.min, value: value === null || value === undefined ? "" : fmt(value, 8),
                               placeholder: opts.placeholder || "" });
    input.addEventListener("change", () => {
      const raw = input.value.trim();
      const v = raw === "" ? null : Number(raw);
      if (raw === "" && !opts.optional) { input.value = fmt(value, 8); return; }
      if (v !== null && (!Number.isFinite(v) || (opts.min !== undefined && v < opts.min))) { input.value = fmt(value, 8); return; }
      checkpoint();
      apply(v);
      changed(panel);
    });
    return [h("label", { for: id, text: label }), input];
  }
  function textField(panel, label, value, apply, opts = {}) {
    const id = `f-${panel}-${label.replace(/\W+/g, "-")}`;
    const input = h("input", { id, type: "text", value, placeholder: opts.placeholder || "", spellcheck: "false" });
    input.addEventListener("change", () => {
      try { checkpoint(); apply(input.value); changed(panel); } catch (err) { setStatus(err.message, "error"); input.value = value; }
    });
    return [h("label", { for: id, text: label }), input];
  }
  function readout(label, text) { return [h("label", { text: label }), h("span", { class: "readout", text })]; }

  // -- properties panel ----------------------------------------------------------------------------
  function renderProps() {
    const box = $("#props");
    box.replaceChildren();
    if (selection && selection.kind === "dot" && M.findDot(state, selection.id)) {
      const d = M.findDot(state, selection.id);
      box.append(h("h2", { text: `Dot ${d.id}` }));
      const form = h("div", { class: "form" },
        textField("props", "Name", d.id, (v) => { if (M.renameDot(state, d.id, v)) selection = { kind: "dot", id: v.trim() }; }),
        numberField("props", "x (nm)", d.x, (v) => { d.x = v; }),
        numberField("props", "y (nm)", d.y, (v) => { d.y = v; }),
        d.gRaw ? readout("g", "tensor (from file)") : numberField("props", "g-factor", d.g, (v) => { d.g = v; }),
        numberField("props", "Local Bz (mT)", d.bz, (v) => { d.bz = v; }),
        numberField("props", "Frequency offset (MHz)", d.offset, (v) => { d.offset = v; }),
        numberField("props", "Charge sensitivity (MHz/µeV)", d.sens, (v) => { d.sens = v; }),
        readout("Larmor frequency", `${fmt(M.larmor(state, d), 7)} GHz`));
      const partner = singletPartners().get(d.id);
      if (partner) {
        form.append(...readout("Initial state", `singlet with ${partner}`));
      } else if (state.mode === "pulses") {
        const seg = h("div", { class: "segmented", role: "group", "aria-label": "Initial spin" });
        M.SPINS.forEach((s) => seg.append(h("button", { "aria-pressed": String(d.spin === s), title: `Start ${SPIN_NAMES[s]}`,
          on: { click: () => { checkpoint(); d.spin = s; changed(); } } }, `${{ d: "↓", u: "↑", "+": "→", "-": "←" }[s]} ${SPIN_NAMES[s]}`)));
        form.append(h("span", { class: "subhead", text: "Initial spin" }), seg);
      }
      box.append(form, h("div", { class: "row" },
        h("button", { on: { click: () => addPulse("drive", d.id) } }, "Add drive"),
        h("button", { on: { click: () => addPulse("detuning", d.id) } }, "Add detuning"),
        h("button", { class: "danger", on: { click: deleteSelection } }, "Delete dot")));
      return;
    }
    if (selection && selection.kind === "note" && findNote(selection.id)) {
      const n = findNote(selection.id);
      const ta = h("textarea", { id: "f-note-text", class: "note-text", rows: "5", spellcheck: "false",
                                 placeholder: "Text with LaTeX: $T_2^* = 1\\,\\mu s$, or $$H = J\\,\\mathbf{S}_1\\cdot\\mathbf{S}_2$$" });
      ta.value = n.text;
      let editing = false;
      ta.addEventListener("focus", () => { editing = false; });
      ta.addEventListener("input", () => {
        if (!editing) { checkpoint(); editing = true; }
        n.text = ta.value;
        persist();
        renderNotes();
      });
      const targets = h("ul", { class: "targets" }, ...n.targets.map((t) => h("li", {},
        h("span", { text: Array.isArray(t) ? `Coupling ${t[0]}–${t[1]}` : `Dot ${t}` }),
        h("button", { title: "Stop pointing here", "aria-label": "Remove", on: { click: () => { checkpoint(); M.toggleNoteTarget(n, t); changed(); } } }, "✕"))));
      box.append(h("h2", { text: "Note" }), h("label", { for: "f-note-text", class: "note-label", text: "Text (LaTeX between $…$ or $$…$$)" }), ta,
        h("span", { class: "subhead note-subhead", text: n.targets.length ? "Points to" : "Points to nothing yet" }), targets,
        h("div", { class: "row" },
          h("button", { "aria-pressed": String(pointing === n.id), on: { click: () => setPointing(pointing === n.id ? null : n.id) } },
            pointing === n.id ? "Done" : "Point to dots and couplings"),
          h("button", { class: "danger", on: { click: deleteSelection } }, "Delete note")));
      return;
    }
    if (pointing) pointing = null;
    if (selection && selection.kind === "coupling" && state.couplings[selection.index]) {
      const c = state.couplings[selection.index];
      const single = h("input", { id: "f-singlet", type: "checkbox", checked: c.singlet ? true : null });
      single.addEventListener("change", () => {
        checkpoint();
        c.singlet = single.checked;
        if (c.singlet) {                               // a dot can be in one singlet only
          const cleared = state.couplings.filter((o) => o !== c && o.singlet && [o.a, o.b].some((x) => x === c.a || x === c.b));
          cleared.forEach((o) => { o.singlet = false; });
          if (cleared.length) setStatus(`A dot is in one singlet at a time: cleared ${cleared.map((o) => `${o.a}–${o.b}`).join(", ")}`);
        }
        changed();
      });
      box.append(h("h2", { text: `Coupling ${c.a}–${c.b}` }),
        h("div", { class: "form" },
          numberField("props", "Static J (MHz)", c.J, (v) => { c.J = v; }),
          numberField("props", "Charge sensitivity d ln J/dε (1/µeV)", c.sens, (v) => { c.sens = v; })),
        state.mode === "pulses" ? h("label", { class: "check", for: "f-singlet" }, single, " Start the run with these dots in a singlet") : null,
        h("div", { class: "row" },
          h("button", { on: { click: () => addPulse("exchange", [c.a, c.b]) } }, "Add exchange pulse"),
          h("button", { class: "danger", on: { click: deleteSelection } }, "Delete coupling")));
      return;
    }
    selection = selection && selection.kind === "pulse" ? selection : null;
    const n = state.dots.length;
    const grad = h("input", { id: "f-gradient", type: "number", step: "any", value: "1" });
    const mat = materialCatalog.find((m) => m.id === state.material) || null;
    const matSelect = h("select", { id: "f-material" },
      h("option", { value: "", selected: state.material ? null : true, text: "Generic (g = 2)" }),
      ...materialCatalog.map((m) => h("option", { value: m.id, selected: state.material === m.id ? true : null,
                                                    text: `${m.id} (g = ${fmt(m.g_factor, 3)})` })));
    if (state.material && !mat) matSelect.append(h("option", { value: state.material, selected: true, text: state.material }));
    matSelect.addEventListener("change", () => {
      const m = materialCatalog.find((x) => x.id === matSelect.value);
      checkpoint();
      M.setMaterial(state, m ? m.id : null, m ? m.g_factor : 2.0);
      changed();
      setStatus(m ? `${m.name}: g = ${fmt(m.g_factor, 3)} on ${n} dots (${fmt(m.larmor_per_tesla, 4)} GHz/T)`
                  : `Generic material: g = 2 on ${n} dots`, "ok");
    });
    const form = h("div", { class: "form" },
      textField("props", "Name", state.name, (v) => { state.name = v.trim() || "untitled"; }),
      h("label", { for: "f-material", text: "Material" }), matSelect,
      numberField("props", "Field Bz (T)", state.field, (v) => { state.field = v; }),
      h("label", { for: "f-gradient", text: "Gradient (mT per 100 nm)" }), grad,
      h("button", { class: "wide", on: { click: () => {
        const g = Number(grad.value);
        if (!Number.isFinite(g) || !n) return;
        checkpoint(); M.applyGradient(state, g); changed();
        setStatus(`Set a ${g} mT per 100 nm gradient on ${n} dots`, "ok");
      } } }, "Apply gradient to dot fields"),
      readout("Dots", String(n)), readout("Couplings", String(state.couplings.length)),
      readout("State size", n ? `2^${n} = ${Math.pow(2, n).toLocaleString()}` : "–"));
    box.append(h("h2", { text: "Device" }), form);
    if (mat) {
      const rows = h("div", { class: "form" }, h("span", { class: "subhead", text: `${mat.name}` }),
        readout("Larmor per tesla", `${fmt(mat.larmor_per_tesla, 4)} GHz/T`),
        ...mat.rows.filter((r) => r.label !== "Electron g-factor").flatMap((r) =>
          readout(r.label, `${fmt(r.value, 5)}${r.unit === "1" ? "" : " " + r.unit.replace("angstrom", "Å")}${r.temperature !== null && r.temperature !== undefined ? ` (${r.temperature} K)` : ""}`)));
      const refs = h("details", { class: "sources" }, h("summary", { text: "Sources" }),
        h("ul", {}, ...Object.values(mat.sources).map((c) => h("li", { text: c }))));
      box.append(rows, refs);
      if (mat.g_factor < 0) box.append(h("p", { class: "note", text: "g < 0: spin up is the ground state, so |0⟩ = |↓⟩ is the excited state." }));
    }
    if (n > 12) box.append(h("p", { class: "note", text: "More than 12 dots: runs get slow, and noise with many realizations even more so." }));
  }

  // -- run setup panel -----------------------------------------------------------------------------
  function renderSetup() {
    const box = $("#setup");
    box.replaceChildren(h("h2", { text: "Run" }));
    const seg = h("div", { class: "segmented", role: "group", "aria-label": "What to run" },
      h("button", { "aria-pressed": String(state.mode === "pulses"), on: { click: () => setMode("pulses") } }, "Pulses"),
      h("button", { "aria-pressed": String(state.mode === "circuit"), on: { click: () => setMode("circuit") } }, "Circuit"));
    const n = state.noise;
    const form = h("div", { class: "form" }, seg);
    if (state.mode === "pulses") {
      form.append(...numberField("setup", "Duration (ns)", state.duration, (v) => { state.duration = v; }, { min: 1 }));
    } else {
      form.append(...numberField("setup", "Extra time after circuit (ns)", state.tail, (v) => { state.tail = v; }, { min: 0 }));
    }
    form.append(...numberField("setup", "Output points", state.points, (v) => { state.points = Math.round(v); }, { min: 2, step: 1 }));
    form.append(h("span", { class: "subhead", text: "Noise" }));
    const chk = h("input", { type: "checkbox", id: "f-charge", checked: n.charge ? true : null });
    chk.addEventListener("change", () => { checkpoint(); n.charge = chk.checked; changed(); });
    form.append(h("label", { class: "check", for: "f-charge" }, chk, "Charge noise (1/f)"));
    if (n.charge) {
      form.append(
        ...numberField("setup", "√S at 1 Hz (µeV/√Hz)", n.sqrtPsd, (v) => { n.sqrtPsd = v; }, { min: 0 }),
        ...numberField("setup", "Exponent α", n.exponent, (v) => { n.exponent = v; }),
        ...numberField("setup", "Upper frequency (MHz)", n.fMax, (v) => { n.fMax = v; }, { min: 0 }),
        ...numberField("setup", "Correlation length (nm)", n.corrLength, (v) => { n.corrLength = v; }, { optional: true, min: 0, placeholder: "independent" }));
    }
    form.append(
      ...numberField("setup", "Hyperfine T2* (ns)", n.t2star, (v) => { n.t2star = v; }, { optional: true, min: 0, placeholder: "off" }),
      ...numberField("setup", "Relaxation T1 (ns)", n.t1, (v) => { n.t1 = v; }, { optional: true, min: 0, placeholder: "off" }),
      ...numberField("setup", "Dephasing Tφ (ns)", n.tphi, (v) => { n.tphi = v; }, { optional: true, min: 0, placeholder: "off" }),
      ...numberField("setup", "Realizations", n.realizations, (v) => { n.realizations = Math.round(v); }, { min: 1, step: 1 }),
      ...numberField("setup", "Seed", n.seed, (v) => { n.seed = Math.round(v); }, { min: 0, step: 1 }));
    box.append(form,
      h("p", { class: "note", text: "Charge noise and T2* are sampled once per realization; T1 and Tφ need none." }),
      h("div", { class: "row" }, h("button", { on: { click: check } }, "Check setup")));
  }
  function setMode(mode) {
    if (state.mode === mode) return;
    checkpoint();
    state.mode = mode;
    changed();
    selectTab(mode === "circuit" ? "circuit" : "pulses");
  }

  // -- pulses tab ----------------------------------------------------------------------------------
  function addPulse(type, target) {
    checkpoint();
    const p = M.newPulse(state, type, target);
    state.pulses.push(p);
    selection = { kind: "pulse", id: p.id };
    selectTab("pulses");
    changed();
    setStatus(`Added a ${type} pulse. ${M.pulseEffect(p)}.`, "ok");
  }
  function laneName(p) { return Array.isArray(p.target) ? p.target.join("–") : p.target; }

  let timelineHolder = null;
  function redrawTimeline() { if (timelineHolder) { timelineHolder.replaceChildren(); renderTimeline(timelineHolder); } }
  function renderTimeline(container) {
    const own = state.pulses.map((p) => ({ lane: laneName(p), t0: p.t0, dur: p.duration, type: p.type, id: p.id }));
    const comp = (info && info.compiled && state.mode === "circuit" ? info.compiled : []).map((ins) => ({
      lane: ins.type === "exchange" ? ins.dots.join("–") : ins.type === "drive" ? Object.keys(ins.targets).join("+") : ins.dot,
      t0: ins.t0 || 0, dur: ins.waveform.reduce((s, seg) => s + (seg.duration || seg.dt * seg.values.length), 0), type: ins.type, compiled: true }));
    const bars = own.concat(comp);
    if (!bars.length) return;
    const lanes = [...new Set(bars.map((b) => b.lane))];
    const tmax = Math.max(1, ...bars.map((b) => b.t0 + b.dur), state.mode === "pulses" ? state.duration : 0);
    const W = 900, left = 70, lh = 18, H = lanes.length * lh + 22;
    const svg = svgEl("svg", { class: "timeline", viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Pulse timeline" });
    const x = (t) => left + ((W - left - 10) * t) / tmax;
    niceTicks(0, tmax, 8).forEach((t) => {
      svgEl("line", { class: "tick", x1: x(t), x2: x(t), y1: 0, y2: H - 18 }, svg);
      svgEl("text", { class: "axis", x: x(t), y: H - 5, "text-anchor": "middle" }, svg).textContent = `${fmt(t, 4)}`;
    });
    svgEl("text", { class: "axis", x: W - 10, y: H - 5, "text-anchor": "end" }, svg).textContent = "ns";
    lanes.forEach((ln, k) => { svgEl("text", { class: "lane-label", x: 4, y: k * lh + 13 }, svg).textContent = ln; });
    bars.forEach((b) => {
      const sel = selection && selection.kind === "pulse" && selection.id === b.id;
      const r = svgEl("rect", { class: `bar bar-${b.type}${b.compiled ? " compiled" : ""}${sel ? " selected" : ""}`,
        x: x(b.t0), y: lanes.indexOf(b.lane) * lh + 3, width: Math.max(1.5, x(b.t0 + b.dur) - x(b.t0)), height: lh - 6, rx: 2 }, svg);
      if (!b.compiled) r.addEventListener("click", () => { selection = { kind: "pulse", id: b.id }; renderPulses(); });
    });
    container.append(svg);
  }

  function renderPulses() {
    const box = $("#tab-pulses");
    box.replaceChildren();
    const selDot = selection && selection.kind === "dot" ? selection.id : null;
    const selC = selection && selection.kind === "coupling" ? state.couplings[selection.index] : null;
    box.append(h("div", { class: "toolbar" },
      h("button", { disabled: !selC, on: { click: () => addPulse("exchange", [selC.a, selC.b]) } }, "Add exchange pulse"),
      h("button", { disabled: !selDot, on: { click: () => addPulse("drive", selDot) } }, "Add drive"),
      h("button", { disabled: !selDot, on: { click: () => addPulse("detuning", selDot) } }, "Add detuning"),
      !selDot && !selC ? h("span", { class: "empty", text: "Select a coupling or a dot to add a pulse to it." }) : null));
    if (state.mode === "circuit") {
      box.append(h("p", { class: "note", text: info && info.compiled
        ? "Faded bars are the pulses compiled from the circuit. Pulses listed below run only in pulses mode."
        : "In circuit mode the compiler generates the pulses; check the setup to see them here. Pulses listed below run only in pulses mode." }));
    }
    timelineHolder = h("div");
    box.append(timelineHolder);
    renderTimeline(timelineHolder);
    if (!state.pulses.length) {
      box.append(h("p", { class: "empty", text: state.mode === "pulses" ? "No pulses yet. With only static exchange, the run shows free Heisenberg dynamics." : "" }));
      return;
    }
    const table = h("table", { class: "pulses" });
    table.append(h("thead", {}, h("tr", {}, ...["Type", "On", "Start (ns)", "Shape", "Length (ns)", "Amplitude (MHz)", "Frequency (GHz)", "Phase (°)", "Effect", ""].map((t) => h("th", { text: t })))));
    const tbody = h("tbody");
    state.pulses.forEach((p) => {
      const sel = selection && selection.kind === "pulse" && selection.id === p.id;
      const cell = (key, value, opts = {}) => {
        const input = h("input", { type: "number", step: "any", value: value === null || value === undefined ? "" : fmt(value, 8),
                                   placeholder: opts.placeholder || "", "aria-label": `${key} of ${p.type} on ${laneName(p)}` });
        input.addEventListener("change", () => {
          const raw = input.value.trim();
          if (raw === "" && opts.optional) { checkpoint(); p[key] = null; changed("pulses"); redrawTimeline(); return; }
          const v = Number(raw);
          if (!Number.isFinite(v) || (opts.min !== undefined && v < opts.min)) { input.value = fmt(value, 8); return; }
          checkpoint(); p[key] = v; changed("pulses");
          effect.textContent = M.pulseEffect(p);
          redrawTimeline();
        });
        return h("td", {}, input);
      };
      const effect = h("td", { class: "effect", text: p.raw ? "custom pulse from file" : M.pulseEffect(p) });
      const shape = h("select", { "aria-label": `Shape of ${p.type} on ${laneName(p)}` },
        ...["square", "hann", "gaussian", "ramp"].map((s) => h("option", { value: s, selected: p.shape === s ? true : null, text: s })));
      shape.addEventListener("change", () => {
        checkpoint(); p.shape = shape.value;
        if (p.shape === "ramp" && !Number.isFinite(p.start)) p.start = 0;
        changed("pulses"); renderPulses();
      });
      const remove = h("button", { class: "danger", "aria-label": `Remove ${p.type} on ${laneName(p)}`,
        on: { click: () => { checkpoint(); state.pulses = state.pulses.filter((q) => q !== p); changed(); } } }, "Remove");
      const row = h("tr", { class: sel ? "selected" : "", on: { click: (ev) => {
        if (sel || ev.target.closest("input, select, button")) return;
        selection = { kind: "pulse", id: p.id }; renderPulses(); } } },
        h("td", { text: p.type }), h("td", { text: laneName(p) }), cell("t0", p.t0, { min: 0 }));
      if (p.raw) {
        row.append(h("td", { text: "custom" }), h("td", { text: fmt(p.duration, 5) }), h("td"), h("td"), h("td"), effect, h("td", {}, remove));
      } else {
        const amp = cell("amplitude", p.amplitude);
        if (p.shape === "ramp") {                       // from -> to
          const from = cell("start", p.start).firstChild;
          from.setAttribute("aria-label", `Ramp start of ${p.type} on ${laneName(p)}`);
          amp.firstChild.setAttribute("aria-label", `Ramp end of ${p.type} on ${laneName(p)}`);
          amp.classList.add("ramp");
          amp.prepend(from, h("span", { text: "→" }));
        }
        row.append(h("td", {}, shape), cell("duration", p.duration, { min: 0.001 }), amp);
        if (p.type === "drive") row.append(cell("frequency", p.frequency, { optional: true, placeholder: "resonant" }), cell("phase", p.phase));
        else row.append(h("td"), h("td"));
        row.append(effect, h("td", {}, remove));
      }
      tbody.append(row);
    });
    table.append(tbody);
    box.append(table);
  }

  // -- circuit tab ---------------------------------------------------------------------------------
  function renderCircuit() {
    const box = $("#tab-circuit");
    box.replaceChildren();
    const c = state.circuit;
    if (state.mode !== "circuit") {
      box.append(h("div", { class: "toolbar" }, h("span", { class: "empty", text: "The run is set to pulses, so this circuit is not used." }),
        h("button", { on: { click: () => setMode("circuit") } }, "Run this circuit instead")));
    }
    const area = h("textarea", { class: "qasm", spellcheck: "false", "aria-label": "OpenQASM circuit" });
    area.value = c.qasm;
    area.addEventListener("change", () => { checkpoint(); c.qasm = area.value; changed("circuit"); });
    const enc = h("select", { id: "f-encoding" }, ...ENCODINGS.map(([v, t]) => h("option", { value: v, selected: c.encoding === v ? true : null, text: t })));
    enc.addEventListener("change", () => { checkpoint(); c.encoding = enc.value; changed("circuit"); renderCircuit(); });
    const side = h("div", {},
      h("div", { class: "form" },
        h("label", { for: "f-encoding", text: "Qubit type" }), enc,
        ...textField("circuit", "Qubit dots", c.qubits, (v) => { c.qubits = v; }, { placeholder: "dots in order" }),
        ...textField("circuit", "Input bits", c.bits, (v) => {
          if (v.trim() && !/^[01]+$/.test(v.trim())) throw new Error("input bits are 0s and 1s, one per qubit");
          c.bits = v.trim();
        }, { placeholder: "all 0" })),
      h("p", { class: "note", text: "Separate qubits with ; and the dots of one qubit with commas, e.g. d0, d1; d2, d3." }),
      h("p", { class: "note", text: { ld: "Two-qubit gates need neighbouring dots with different Larmor frequencies (apply a gradient).",
                                      st: "Each qubit needs a Zeeman difference between its two dots; set a gradient.",
                                      eo: "Use a uniform field. Two-qubit gates need the qubits in a line: a1 a2 a3 then b1 b2 b3." }[c.encoding] }),
      h("div", { class: "row" }, h("button", { on: { click: check } }, "Compile")));
    const groups = displayGroups();
    brokenGroups(groups).forEach(({ k, missing }) => {
      side.append(h("p", { class: "note warn", text: `Qubit q${k} uses ${missing.map((m) => m.join(" and ")).join(", ")}, which are not coupled. ` +
        "Couple them or list the qubit dots yourself." }));
    });
    if (info && info.groups && state.mode === "circuit") {
      const drives = info.compiled.filter((i) => i.type === "drive").length;
      side.append(h("dl", { class: "summary" },
        h("dt", { text: "Circuit length" }), h("dd", { text: `${fmt(info.end, 5)} ns` }),
        h("dt", { text: "Pulses" }), h("dd", { text: `${drives} drive, ${info.compiled.length - drives} exchange` }),
        h("dt", { text: "Qubits" }), h("dd", { text: info.groups.map((g, k) => `q${k}: ${g.join(", ")}`).join("; ") })));
    }
    box.append(h("div", { class: "circuit-grid" }, area, side));
  }

  // -- results tab ---------------------------------------------------------------------------------
  function niceTicks(lo, hi, count) {
    if (!(hi > lo)) return [lo];
    const raw = (hi - lo) / count, mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => s >= raw) || 10 * mag;
    const out = [];
    for (let t = Math.ceil(lo / step) * step; t <= hi + step * 1e-9; t += step) out.push(Number(t.toFixed(10)));
    return out;
  }
  const FAMILIES = {
    spins: { prefix: "sz[", button: "Spins ⟨Sz⟩", axis: "⟨Sz⟩", aria: "Spin expectation values over time" },
    bonds: { prefix: "PS[", button: "Bonds P(singlet)", axis: "P(singlet)", aria: "Singlet probability of each coupling over time" },
    qubits: { prefix: "P0[", button: "Qubits P(|0⟩)", axis: "P(|0⟩)", aria: "Qubit populations over time" },
  };
  function seriesList() {
    if (!results) return [];
    const ex = results.expectations, er = results.std_errors;
    const keys = Object.keys(ex).filter((k) => k.startsWith(FAMILIES[family].prefix));
    return keys.map((k, i) => {
      const name = k.slice(k.indexOf("[") + 1, -1);
      return { key: k, name, values: ex[k], errors: er[k], color: COLORS[i % COLORS.length], visible: !hidden.has(k), probed: probe === name };
    });
  }
  function drawChart(svg, times, series, yLabel, yMin, yMax) {
    svg.replaceChildren();
    const W = svg.clientWidth || 640, H = svg.clientHeight || 220;
    svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
    const m = { l: 50, r: 10, t: 22, b: 30 };
    const tmax = times[times.length - 1] || 1;
    const x = (t) => m.l + ((W - m.l - m.r) * t) / tmax;
    const y = (v) => m.t + ((H - m.t - m.b) * (yMax - v)) / (yMax - yMin);
    const axis = svgEl("g", { class: "axis" }, svg);
    niceTicks(0, tmax, 8).forEach((t) => {
      svgEl("line", { x1: x(t), x2: x(t), y1: m.t, y2: H - m.b }, axis);
      svgEl("text", { x: x(t), y: H - m.b + 14, "text-anchor": "middle" }, axis).textContent = fmt(t, 4);
    });
    niceTicks(yMin, yMax, 4).forEach((v) => {
      svgEl("line", { x1: m.l, x2: W - m.r, y1: y(v), y2: y(v) }, axis);
      svgEl("text", { x: m.l - 6, y: y(v) + 4, "text-anchor": "end" }, axis).textContent = fmt(v, 3);
    });
    svgEl("text", { x: W - m.r, y: H - 4, "text-anchor": "end" }, axis).textContent = "time (ns)";
    svgEl("text", { x: 4, y: 12 }, axis).textContent = yLabel;
    const anyProbe = series.some((s) => s.probed && s.visible);
    series.filter((s) => s.visible).forEach((s) => {
      if (s.errors && s.errors.some((e) => e > 0)) {
        const up = times.map((t, k) => `${x(t)},${y(s.values[k] + s.errors[k])}`);
        const dn = times.map((t, k) => `${x(t)},${y(s.values[k] - s.errors[k])}`).reverse();
        svgEl("polygon", { class: "band", points: up.concat(dn).join(" "), fill: s.color }, svg);
      }
      const cls = `series${s.probed ? " probed" : anyProbe ? " faded" : ""}`;
      svgEl("polyline", { class: cls, stroke: s.color, points: times.map((t, k) => `${x(t)},${y(s.values[k])}`).join(" ") }, svg);
    });
  }
  function renderResults() {
    const box = $("#tab-results");
    box.replaceChildren();
    if (!results) {
      box.append(h("p", { class: "empty", text: "Run the simulation (Ctrl+Enter) to see spin traces here. Then click a dot on the schematic to probe it." }));
      return;
    }
    const md = results.metadata || {};
    const metrics = h("p", { class: "metrics" });
    const add = (label, value) => metrics.append(label + " ", h("strong", { text: value }), "   ");
    if (results.circuit_fidelity !== null && results.circuit_fidelity !== undefined) {
      add("Circuit fidelity", fmt(results.circuit_fidelity, 6));
      add("Leakage", results.circuit_leakage.toExponential(1));
    }
    add("Realizations", String(md.n_realizations));
    add("Time", `${fmt(md.wall_time_s, 3)} s`);
    const present = Object.keys(FAMILIES).filter((f) => Object.keys(results.expectations).some((k) => k.startsWith(FAMILIES[f].prefix)));
    if (!present.includes(family)) family = "spins";
    const fam = present.length > 1 ? h("div", { class: "segmented", role: "group", "aria-label": "Quantity", style: "max-width:420px" },
      ...present.map((f) => h("button", { "aria-pressed": String(family === f), on: { click: () => { family = f; renderResults(); } } }, FAMILIES[f].button))) : null;
    const series = seriesList();
    const chart = svgEl("svg", { class: "chart", role: "img", "aria-label": FAMILIES[family].aria });
    const legend = h("ul", { class: "legend", "aria-label": "Series" });
    series.forEach((s) => {
      const box2 = h("input", { type: "checkbox", checked: s.visible ? true : null, "aria-label": `Show ${s.name}` });
      box2.addEventListener("change", () => { if (box2.checked) hidden.delete(s.key); else hidden.add(s.key); renderResults(); });
      legend.append(h("li", { class: s.visible ? "" : "off" }, box2, h("span", { class: "swatch", style: `background:${s.color}` }),
        h("button", { title: "Probe this trace", on: { click: () => { probe = probe === s.name ? null : s.name; renderResults(); renderCanvas(); } } }, s.name)));
    });
    const side = h("div", {}, metrics, fam, legend,
      h("div", { class: "row" }, h("button", { on: { click: exportCsv } }, "Export CSV")));
    box.append(h("div", { class: "results" }, chart, side));
    const range = family === "spins" ? [-0.5, 0.5] : [0, 1];
    drawChart(chart, results.times, series, FAMILIES[family].axis, range[0], range[1]);
  }
  function exportCsv() {
    if (!results) return;
    const keys = Object.keys(results.expectations);
    const lines = [["time_ns", ...keys.flatMap((k) => [k, `${k}_stderr`])].join(",")];
    results.times.forEach((t, i) => lines.push([t, ...keys.flatMap((k) => [results.expectations[k][i], results.std_errors[k][i]])].join(",")));
    download(`${state.name}.results.csv`, lines.join("\n"), "text/csv");
  }

  // -- tabs ----------------------------------------------------------------------------------------
  function selectTab(name) {
    ["pulses", "circuit", "results"].forEach((t) => {
      $(`#tab-btn-${t}`).setAttribute("aria-selected", String(t === name));
      $(`#tab-${t}`).hidden = t !== name;
    });
    if (name === "results") renderResults();
  }
  ["pulses", "circuit", "results"].forEach((t) => $(`#tab-btn-${t}`).addEventListener("click", () => selectTab(t)));

  // -- server --------------------------------------------------------------------------------------
  async function api(path, body) {
    const resp = await fetch(path, body === undefined ? {} : { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
    const data = await resp.json();
    if (!resp.ok) throw new Error(data.error || `request failed (${resp.status})`);
    return data;
  }
  async function check() {
    if (!state.dots.length) { setStatus("Place at least one dot first.", "error"); return null; }
    setStatus("Checking…");
    try {
      const data = await api("/api/prepare", { doc: M.toIR(state) });
      info = data.info;
      renderCanvas(); renderPulses(); renderCircuit();
      const n = data.doc.times.length;
      setStatus(info.groups ? `Ready: circuit compiles to ${fmt(info.end, 5)} ns on ${info.groups.length} qubits.`
                            : `Ready: ${state.dots.length} dots, ${n} output points.`, "ok");
      return data;
    } catch (err) {
      setStatus(err.message, "error");
      return null;
    }
  }
  async function run() {
    if (job) return;
    if (!state.dots.length) { setStatus("Place at least one dot first.", "error"); return; }
    setStatus("Starting…");
    let data;
    try { data = await api("/api/run", { doc: M.toIR(state) }); } catch (err) { setStatus(err.message, "error"); return; }
    info = data.info;
    job = data.job;
    resultsDoc = data.doc;
    $("#btn-run").disabled = true; $("#btn-stop").disabled = false;
    renderCanvas(); renderPulses(); renderCircuit();
    poll();
  }
  async function poll() {
    if (!job) return;
    let s;
    try { s = await api(`/api/jobs/${job}`); } catch (err) { finish(); setStatus(err.message, "error"); return; }
    if (s.state === "running") {
      setStatus(s.total > 1 ? `Running: ${s.done} of ${s.total} realizations` : "Running…");
      setTimeout(poll, 300);
      return;
    }
    finish();
    if (s.state === "done") {
      results = s.result;
      hidden = new Set();
      selectTab("results");
      const f = results.circuit_fidelity;
      setStatus(f !== null && f !== undefined ? `Done: circuit fidelity ${fmt(f, 6)}` : `Done in ${fmt(results.metadata.wall_time_s, 3)} s`, "ok");
      renderCanvas();
    } else if (s.state === "cancelled") {
      setStatus("Stopped.");
    } else {
      setStatus(s.error || "The run failed.", "error");
    }
  }
  function finish() { job = null; $("#btn-run").disabled = false; $("#btn-stop").disabled = true; }
  async function stop() { if (job) { try { await api(`/api/jobs/${job}/cancel`, {}); } catch (err) { setStatus(err.message, "error"); } } }

  function download(name, text, type) {
    const url = URL.createObjectURL(new Blob([text], { type }));
    const a = h("a", { href: url, download: name });
    document.body.append(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }
  async function save() {
    let doc;
    try { doc = (await api("/api/prepare", { doc: M.toIR(state) })).doc; setStatus(`Saved ${state.name}.qdraw.json`, "ok"); }
    catch (err) { doc = M.toIR(state); setStatus(`Saved, but the setup does not run yet: ${err.message}`, "error"); }
    download(`${state.name}.qdraw.json`, JSON.stringify(doc, null, 1), "application/json");
  }
  async function openFile(file) {
    let raw;
    try { raw = JSON.parse(await file.text()); } catch (err) { setStatus(`${file.name} is not a JSON file`, "error"); return; }
    checkpoint();
    try {
      const doc = (await api("/api/load", { doc: raw })).doc;
      state = M.fromIR({ ...doc, layout: raw.layout || doc.layout });
      setStatus(`Opened ${file.name}`, "ok");
    } catch (err) {
      state = M.fromIR(raw);
      setStatus(`Opened ${file.name}, with a problem to fix: ${err.message}`, "error");
    }
    selection = null; results = null; info = null;
    refreshAll();                                       // draw first: fitting the view measures the notes
    if (!(raw.layout && raw.layout.gui && raw.layout.gui.view)) fitView();
  }

  $("#btn-run").addEventListener("click", run);
  $("#btn-stop").addEventListener("click", stop);
  $("#btn-save").addEventListener("click", save);
  $("#btn-open").addEventListener("click", () => $("#file-input").click());
  $("#file-input").addEventListener("change", (e) => { const f = e.target.files[0]; if (f) openFile(f); e.target.value = ""; });
  $("#btn-undo").addEventListener("click", undo);
  $("#btn-redo").addEventListener("click", redo);
  $("#btn-new").addEventListener("click", () => {
    if (state.dots.length && !window.confirm("Start a new schematic? Anything not saved is lost.")) return;
    checkpoint();
    state = M.blankState(); selection = null; results = null; info = null; probe = null;
    fitView(); refreshAll(); setStatus("New schematic");
  });

  // -- lattice dialog ------------------------------------------------------------------------------
  const dialog = $("#stamp-dialog"), stampForm = $("#stamp-form");
  function syncStampFields() {
    const kind = stampForm.elements.kind.value;
    stampForm.querySelectorAll("[data-for]").forEach((l) => { l.hidden = !l.dataset.for.split(" ").includes(kind); });
  }
  stampForm.elements.kind.addEventListener("change", syncStampFields);
  $("#btn-stamp").addEventListener("click", () => {
    syncStampFields();
    if (typeof dialog.showModal === "function") dialog.showModal(); else dialog.setAttribute("open", "");
  });
  dialog.addEventListener("close", () => {
    if (dialog.returnValue !== "ok") return;
    const f = stampForm.elements;
    const opts = { n: f.n.value, rows: f.rows.value, cols: f.cols.value, spacing: f.spacing.value, J: f.J.value };
    const { w, h: hh } = viewSize(), v = state.view;
    const cx = v.x + w / (2 * v.scale) - 100, cy = v.y + hh / (2 * v.scale) - 50;
    checkpoint();
    const placed = M.stamp(state, f.kind.value, opts, M.snap(cx), M.snap(cy));
    state.dots.push(...placed.dots);
    state.couplings.push(...placed.couplings);
    selection = null;
    changed();
    setStatus(`Placed ${placed.dots.length} dots and ${placed.couplings.length} couplings`, "ok");
  });

  // -- start ---------------------------------------------------------------------------------------
  if (!state.view || !Number.isFinite(state.view.scale)) state.view = M.blankState().view;
  if (!localStorage.getItem || !restore()) fitView();
  refreshAll();
  selectTab("pulses");
  api("/api/info").then((i) => setStatus(`QDraw ${i.version}`)).catch(() => setStatus("Cannot reach the QDraw server. Start it with: qdraw gui", "error"));
  api("/api/materials").then((r) => {
    materialCatalog = r.materials || [];
    const m = materialCatalog.find((x) => x.id === state.material);
    if (m && !Number.isFinite(state.materialG)) state.materialG = m.g_factor;
    renderProps();
  }).catch(() => {});
  window.QDrawApp = { get state() { return state; }, get materials() { return materialCatalog; }, run, check, setTool, selectTab, addPulse };
})();
