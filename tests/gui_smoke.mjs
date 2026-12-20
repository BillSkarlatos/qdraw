// End-to-end smoke test of the editor in jsdom against a running server.
// Usage: qdraw gui --no-browser --port 8799 &   then   node tests/gui_smoke.mjs http://127.0.0.1:8799/
// (needs `npm install jsdom`). Exits non-zero on the first failed check or uncaught page error.
import { JSDOM, VirtualConsole } from "jsdom";

const base = process.argv[2] || "http://127.0.0.1:8799/";
const errors = [];
const vc = new VirtualConsole();
vc.on("jsdomError", (e) => { if (!/navigation|Not implemented/i.test(String(e.message))) errors.push(String(e.message)); });
const dom = await JSDOM.fromURL(base, {
  runScripts: "dangerously", resources: "usable", pretendToBeVisual: true, virtualConsole: vc,
  beforeParse(window) {
    window.fetch = (url, opts) => fetch(new URL(url, base), opts);
    window.URL.createObjectURL = () => "blob:qdraw";
    window.URL.revokeObjectURL = () => {};
    window.confirm = () => true;
    window.addEventListener("error", (e) => errors.push(e.message));
  },
});
const { window } = dom;
const { document } = window;
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
await new Promise((r) => window.addEventListener("load", r));
await sleep(300);

let passed = 0;
function check(cond, what) {
  if (!cond) { console.error(`FAIL: ${what}`); console.error("page errors:", errors); process.exit(1); }
  passed += 1;
  console.log(`ok   ${what}`);
}
const app = () => window.QDrawApp.state;
const mouse = (target, type, x = 0, y = 0) =>
  target.dispatchEvent(new window.MouseEvent(type, { bubbles: true, clientX: x, clientY: y, button: 0 }));
const click = (el) => el.dispatchEvent(new window.MouseEvent("click", { bubbles: true }));
const status = () => document.querySelector("#status").textContent;
async function waitFor(pred, ms = 60000) {
  const t0 = Date.now();
  while (Date.now() - t0 < ms) { if (pred()) return true; await sleep(100); }
  return false;
}
const canvas = document.querySelector("#canvas");
const dotEl = (id) => document.querySelector(`[data-dot="${id}"] circle`);

check(/QDraw \d/.test(status()), "page loads and reaches the server");
window.localStorage.clear();
click(document.querySelector("#btn-new"));
check(!document.querySelector("#hint").hidden, "empty canvas shows the hint");

// place two dots with the dot tool (view starts centred on the origin, 800 x 500 fallback size)
click(document.querySelector('[data-tool="dot"]'));
mouse(canvas, "mousedown", 400, 250); mouse(window, "mouseup", 400, 250);
mouse(canvas, "mousedown", 500, 250); mouse(window, "mouseup", 500, 250);
check(app().dots.length === 2 && app().dots[1].x - app().dots[0].x === 100, "dot tool places snapped dots");

// couple them by dragging
click(document.querySelector('[data-tool="wire"]'));
mouse(dotEl("d0"), "mousedown", 400, 250); mouse(window, "mousemove", 450, 250); mouse(dotEl("d1"), "mouseup", 500, 250);
check(app().couplings.length === 1, "couple tool connects two dots");

// select the coupling, set J, add a SWAP pulse
click(document.querySelector('[data-tool="select"]'));
mouse(document.querySelector('[data-coupling="0"] .hit'), "mousedown", 450, 250); mouse(window, "mouseup", 450, 250);
check(/Coupling d0–d1/.test(document.querySelector("#props h2").textContent), "selecting a coupling shows its properties");
const jInput = document.querySelector("#f-props-Static-J-MHz-");
jInput.value = "0"; jInput.dispatchEvent(new window.Event("change"));
click([...document.querySelectorAll("#props button")].find((b) => b.textContent === "Add exchange pulse"));
check(app().pulses.length === 1 && /SWAP at 180/.test(document.querySelector("#tab-pulses").textContent), "exchange pulse added with its effect shown");
check(document.querySelectorAll("#tab-pulses .timeline rect.bar").length === 1, "timeline draws the pulse");

// initial spins: d0 down, d1 up. A double-click on a dot cycles its spin: the browser reports it as a
// second press (detail 2), because the first press redraws the dot and no dblclick event follows
const press2 = (el) => { el.dispatchEvent(new window.MouseEvent("mousedown", { bubbles: true, button: 0, detail: 2 }));
                         window.dispatchEvent(new window.MouseEvent("mouseup", { bubbles: true })); };
press2(dotEl("d0"));
check(app().dots[0].spin === "u", "double-clicking a dot cycles its initial spin");
press2(dotEl("d0")); press2(dotEl("d0")); press2(dotEl("d0"));
check(app().dots[0].spin === "d", "four double-clicks bring it back");
mouse(dotEl("d1"), "mousedown", 500, 250); mouse(window, "mouseup", 500, 250);
click([...document.querySelectorAll("#props .segmented button")].find((b) => /up/.test(b.textContent)));
check(app().dots.map((d) => d.spin).join("") === "du", "initial spin set from the properties panel");

// run and probe
click(document.querySelector("#btn-run"));
check(await waitFor(() => /^Done/.test(status())), `run finishes (status: ${status()})`);
const lines = document.querySelectorAll("#tab-results polyline.series");
check(lines.length === 2, "results chart shows one trace per dot");
mouse(dotEl("d0"), "mousedown", 400, 250); mouse(window, "mouseup", 400, 250);
check(document.querySelectorAll("#tab-results polyline.probed").length === 1, "clicking a dot probes its trace");

// delete and undo
click(document.querySelector('[data-tool="delete"]'));
mouse(document.querySelector('[data-coupling="0"] .hit'), "mousedown", 450, 250);
check(app().couplings.length === 0 && app().pulses.length === 0, "delete removes the coupling and its pulses");
click(document.querySelector("#btn-undo"));
check(app().couplings.length === 1 && app().pulses.length === 1, "undo restores them");

// lattice stamp
const dialog = document.querySelector("#stamp-dialog");
click(document.querySelector("#btn-stamp"));
const f = document.querySelector("#stamp-form").elements;
f.kind.value = "chain"; f.n.value = "4"; f.J.value = "0";
dialog.returnValue = "ok";
dialog.dispatchEvent(new window.Event("close"));
check(app().dots.length === 6 && app().couplings.length === 4, "lattice dialog places a 4-dot chain");

// circuit mode: Bell circuit on d0, d1 needs a gradient
document.dispatchEvent(new window.KeyboardEvent("keydown", { key: "Escape", bubbles: true }));
click([...document.querySelectorAll("#setup .segmented button")].find((b) => b.textContent === "Circuit"));
check(app().mode === "circuit" && !document.querySelector("#tab-circuit").hidden, "switching to circuit mode opens the circuit tab");
check(document.querySelectorAll("#layer-groups .qubit-group").length === 2, "circuit qubits are outlined on the schematic");
const grad = document.querySelector("#f-gradient");
grad.value = "5";
click([...document.querySelectorAll("#props button")].find((b) => /Apply gradient/.test(b.textContent)));
check(Math.abs(app().dots[1].bz - app().dots[0].bz - 5) < 1e-9, "gradient applied to dot fields");
click(document.querySelector("#btn-run"));
check(await waitFor(() => /circuit fidelity/.test(status())), `circuit run finishes (status: ${status()})`);
const fid = Number(status().match(/fidelity ([\d.]+)/)[1]);
check(fid > 0.999, `Bell circuit fidelity ${fid}`);
check(document.querySelectorAll("#tab-pulses .timeline rect.compiled").length > 0, "compiled pulses appear on the timeline");

// save goes through the server
click(document.querySelector("#btn-save"));
check(await waitFor(() => /^Saved/.test(status()), 10000), `save reports success (status: ${status()})`);

// GaAs: choose the material, then the same Bell circuit with a gradient large enough for g = -0.44
click([...document.querySelectorAll("#setup .segmented button")].find((b) => b.textContent === "Circuit"));
document.dispatchEvent(new window.KeyboardEvent("keydown", { key: "Escape", bubbles: true }));
check(window.QDrawApp.materials.some((m) => m.id === "GaAs"), "material catalog loaded from the server");
const matSelect = document.querySelector("#f-material");
matSelect.value = "InGaAs(x=0.53)";
matSelect.dispatchEvent(new window.Event("change"));
check(app().material === "InGaAs(x=0.53)" && app().dots.every((d) => d.g === -4.07),
      "choosing In0.53Ga0.47As sets g = -4.07 on every dot");
matSelect.value = "GaAs";
matSelect.dispatchEvent(new window.Event("change"));
check(app().material === "GaAs" && app().dots.every((d) => d.g === -0.44), "choosing GaAs sets g = -0.44 on every dot");
check(/GHz\/T/.test(document.querySelector("#props").textContent) && document.querySelector("details.sources"),
      "material values and sources are shown");
const grad2 = document.querySelector("#f-gradient");
grad2.value = "20";
click([...document.querySelectorAll("#props button")].find((b) => /Apply gradient/.test(b.textContent)));
click(document.querySelector("#btn-run"));
check(await waitFor(() => /circuit fidelity/.test(status())), `GaAs circuit run finishes (status: ${status()})`);
const fidGaAs = Number(status().match(/fidelity ([\d.]+)/)[1]);
check(fidGaAs > 0.999, `GaAs Bell circuit fidelity ${fidGaAs}`);
click(document.querySelector('[data-tool="dot"]'));
mouse(canvas, "mousedown", 300, 100); mouse(window, "mouseup", 300, 100);
check(app().dots[app().dots.length - 1].g === -0.44, "new dots take the material g");

// notes: text boxes with LaTeX that point at dots and couplings
const key = (k) => document.dispatchEvent(new window.KeyboardEvent("keydown", { key: k, bubbles: true }));
key("Escape");
click(document.querySelector('[data-tool="note"]'));
mouse(dotEl("d0"), "mousedown"); mouse(window, "mouseup");
check(app().notes.length === 1 && JSON.stringify(app().notes[0].targets) === '["d0"]' && document.querySelector("#f-note-text"),
      "the note tool on a dot makes a note pointing at it");
const ta = document.querySelector("#f-note-text");
ta.value = "Edge spin $T_2^* = 1\\,\\mu s$";
ta.dispatchEvent(new window.Event("input"));
check(document.querySelector(".annotation-box .katex") && !document.querySelector(".annotation-box .katex-error"),
      "LaTeX in a note is rendered by KaTeX");
click([...document.querySelectorAll("#props button")].find((b) => /Point to/.test(b.textContent)));
const pair = app().couplings.findIndex((c) => [c.a, c.b].sort().join() === "d0,d1");
mouse(document.querySelector(`[data-coupling="${pair}"] .hit`), "mousedown"); mouse(window, "mouseup");
mouse(dotEl("d1"), "mousedown"); mouse(window, "mouseup");
check(app().notes[0].targets.length === 3 && document.querySelectorAll("#layer-leaders line.leader").length === 3,
      "one note points at two dots and a coupling");
mouse(dotEl("d1"), "mousedown"); mouse(window, "mouseup");
check(app().notes[0].targets.length === 2, "clicking a target again stops pointing at it");
key("Escape");
const saved = window.QDrawModel.toIR(app());
check(saved.layout.gui.notes[0].text.includes("\\mu") &&
      JSON.stringify(window.QDrawModel.fromIR(saved).notes[0].targets) === JSON.stringify(app().notes[0].targets),
      "notes are saved in the file and load back");
click(document.querySelector('[data-tool="select"]'));
mouse(dotEl("d0"), "mousedown"); mouse(window, "mouseup");
const nameInput = document.querySelector("#f-props-Name");
nameInput.value = "qA";
nameInput.dispatchEvent(new window.Event("change"));
check(JSON.stringify(app().notes[0].targets) === '["qA",["qA","d1"]]', "renaming a dot updates the notes pointing at it");
click(document.querySelector('[data-tool="delete"]'));
mouse(dotEl("qA"), "mousedown"); mouse(window, "mouseup");
check(app().notes.length === 1 && app().notes[0].targets.length === 0, "deleting a dot removes it from notes, the note stays");
click(document.querySelector("#btn-undo"));
check(app().notes[0].targets.length === 2, "undo restores the note's targets");
click(document.querySelector('[data-tool="select"]'));
mouse(document.querySelector("[data-note] .annotation-box"), "mousedown"); mouse(window, "mouseup");
key("Delete");
check(app().notes.length === 0 && !document.querySelector("[data-note]"), "a selected note is deleted with the Delete key");

// singlet start, ramp pulse, bond traces
click(document.querySelector("#btn-new"));
click(document.querySelector('[data-tool="dot"]'));
mouse(canvas, "mousedown", 400, 250); mouse(window, "mouseup", 400, 250);
mouse(canvas, "mousedown", 500, 250); mouse(window, "mouseup", 500, 250);
click(document.querySelector('[data-tool="wire"]'));
mouse(dotEl("d0"), "mousedown", 400, 250); mouse(window, "mousemove", 450, 250); mouse(dotEl("d1"), "mouseup", 500, 250);
click(document.querySelector('[data-tool="select"]'));
mouse(document.querySelector('[data-coupling="0"] .hit'), "mousedown", 450, 250); mouse(window, "mouseup", 450, 250);
const sing = document.querySelector("#f-singlet");
sing.checked = true; sing.dispatchEvent(new window.Event("change"));
check(app().couplings[0].singlet && document.querySelector(".coupling.singlet") &&
      [...document.querySelectorAll(".dot .qlabel")].every((t) => t.textContent === "S"), "a coupling can start in a singlet");
click([...document.querySelectorAll("#props button")].find((b) => b.textContent === "Add exchange pulse"));
const shapeSel = document.querySelector("#tab-pulses table select");
shapeSel.value = "ramp"; shapeSel.dispatchEvent(new window.Event("change"));
check(document.querySelectorAll("#tab-pulses td.ramp input").length === 2 && app().pulses[0].start === 0,
      "a ramp pulse has a start and an end value");
check(window.QDrawModel.toIR(app()).initial_state.type === "singlets", "the file starts from the singlet");
click(document.querySelector("#btn-run"));
check(await waitFor(() => /^Done/.test(status())), `singlet run finishes (status: ${status()})`);
click([...document.querySelectorAll("#tab-results .segmented button")].find((b) => /Bonds/.test(b.textContent)));
check(document.querySelectorAll("#tab-results polyline.series").length === 1 &&
      /d0–d1/.test(document.querySelector("#tab-results .legend").textContent), "results show the singlet probability of the bond");

check(errors.length === 0, `no page errors (${errors.join("; ")})`);
console.log(`\n${passed} checks passed`);
window.close();
process.exit(0);
