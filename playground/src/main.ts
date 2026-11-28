// The NURBS playground: curves, and surfaces, to pull about and learn on.
// Every number comes from the `nurbs` crate, compiled to WebAssembly: the
// page draws, the library computes.

import init from "./pkg/nurbs";
import { startCurves } from "./curves";
import { startSurfaces } from "./surfaces";
import "./style.css";

await init();

const curves = startCurves();
const surfaces = startSurfaces();
let surfacesSeen = false;

/** Show one mode and hide the other. A canvas hidden has no size, so the
 *  one shown is framed and drawn again. */
function show(mode: "curves" | "surfaces") {
  for (const m of ["curves", "surfaces"] as const) {
    document.getElementById(m)!.hidden = m !== mode;
    document.getElementById(`tab-${m}`)!.setAttribute("aria-selected", String(m === mode));
    document.getElementById(`hint-${m}`)!.hidden = m !== mode;
  }
  if (mode === "surfaces") {
    if (!surfacesSeen) surfaces.fit();
    surfacesSeen = true;
    surfaces.draw();
  } else {
    curves.draw();
  }
  try {
    localStorage.setItem("nurbs-mode", mode);
  } catch {
    // A private window: the mode is simply not remembered.
  }
}

document.getElementById("tab-curves")!.addEventListener("click", () => show("curves"));
document.getElementById("tab-surfaces")!.addEventListener("click", () => show("surfaces"));
let start: "curves" | "surfaces" = "curves";
try {
  if (localStorage.getItem("nurbs-mode") === "surfaces") start = "surfaces";
} catch {
  // As above.
}
show(start);
