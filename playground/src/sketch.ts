// A Babylon.js scene for the playground's two views: lines a few pixels
// thick, points a few pixels across, and shaded surfaces — rebuilt whenever
// what they show changes, and drawn every frame while their view is shown.
//
// The same conventions as gecko-rs's viewer: a thick line is a GreasedLine,
// since WebGL draws one-pixel lines whatever is asked, and its width is in
// screen pixels — `sizeAttenuation` on, against the render resolution — so
// a line is as thick near as far.

import { Engine } from "@babylonjs/core/Engines/engine";
import { Scene } from "@babylonjs/core/scene";
import { Camera } from "@babylonjs/core/Cameras/camera";
import { TargetCamera } from "@babylonjs/core/Cameras/targetCamera";
import { ArcRotateCamera } from "@babylonjs/core/Cameras/arcRotateCamera";
import { HemisphericLight } from "@babylonjs/core/Lights/hemisphericLight";
import { DirectionalLight } from "@babylonjs/core/Lights/directionalLight";
import { Color3, Color4 } from "@babylonjs/core/Maths/math.color";
import { Matrix, Vector2, Vector3 } from "@babylonjs/core/Maths/math.vector";
import { Plane } from "@babylonjs/core/Maths/math.plane";
import { Mesh } from "@babylonjs/core/Meshes/mesh";
import { VertexData } from "@babylonjs/core/Meshes/mesh.vertexData";
import { CreateSphere } from "@babylonjs/core/Meshes/Builders/sphereBuilder";
import { CreateGreasedLine } from "@babylonjs/core/Meshes/Builders/greasedLineBuilder";
import { GreasedLineMeshMaterialType } from "@babylonjs/core/Materials/GreasedLine/greasedLineMaterialInterfaces";
import type { GreasedLineMesh } from "@babylonjs/core/Meshes/GreasedLine/greasedLineMesh";
import type { GreasedLineSimpleMaterial } from "@babylonjs/core/Materials/GreasedLine/greasedLineSimpleMaterial";
import { StandardMaterial } from "@babylonjs/core/Materials/standardMaterial";
import { RawTexture } from "@babylonjs/core/Materials/Textures/rawTexture";
import type { AbstractMesh } from "@babylonjs/core/Meshes/abstractMesh";
import "@babylonjs/core/Culling/ray";

export type V3 = [number, number, number];

/** Drawn over everything else, whatever is in front: the control net and
 *  what is being explained. Then the rings round points, then the points:
 *  each group is drawn after the depth of the one before is cleared. */
export const ON_TOP = 1;
const RINGS = 2;
const POINTS = 3;

/** A CSS colour — `#rrggbb` or `hsl(h s% l%)`, which is what the page
 *  uses — as Babylon wants it. */
export function color3(css: string): Color3 {
  const c = css.trim();
  if (c.startsWith("#")) return Color3.FromHexString(c.length === 4 ? `#${c[1]}${c[1]}${c[2]}${c[2]}${c[3]}${c[3]}` : c);
  const m = c.match(/hsl\(\s*([\d.]+)[ ,]+([\d.]+)%[ ,]+([\d.]+)%/);
  if (m) {
    const [h, s, l] = [Number(m[1]) / 360, Number(m[2]) / 100, Number(m[3]) / 100];
    const q = l < 0.5 ? l * (1 + s) : l + s - l * s;
    const p = 2 * l - q;
    const f = (t: number) => {
      t = (t + 1) % 1;
      if (t < 1 / 6) return p + (q - p) * 6 * t;
      if (t < 1 / 2) return q;
      if (t < 2 / 3) return p + (q - p) * (2 / 3 - t) * 6;
      return p;
    };
    return new Color3(f(h + 1 / 3), f(h), f(h - 1 / 3));
  }
  return Color3.Gray();
}

export const cssVar = (name: string) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();

export interface LineStyle {
  color: string;
  /** In CSS pixels. */
  width: number;
  dash?: boolean;
  alpha?: number;
  /** Drawn over everything, or depth-tested with the surfaces. */
  onTop?: boolean;
}

interface Batch {
  meshes: AbstractMesh[];
  /** Its points, each kept a fixed number of pixels across. */
  dots: { mesh: Mesh; radius: number }[];
}

/** Each mesh with its material and the colours texture it was given. */
function dispose(batch: Batch) {
  for (const m of batch.meshes) m.dispose(false, true);
}

export class Sketch {
  readonly engine: Engine;
  readonly scene: Scene;
  readonly camera: TargetCamera;
  /**
   * What has been drawn, oldest first: the picture on screen, then those
   * built since, hidden until every mesh in them is ready to draw.
   *
   * A redraw builds new meshes with new materials, and a material is not
   * ready the frame it is made: shown at once, a picture would be missing
   * whatever was not, and a drag — a redraw at every move — flickered,
   * half its frames blank. So the last whole picture stays up until the
   * newest one is whole, and then they change places in one frame.
   */
  private batches: Batch[] = [{ meshes: [], dots: [] }];

  constructor(
    readonly canvas: HTMLCanvasElement,
    kind: "flat" | "orbit",
  ) {
    this.engine = new Engine(canvas, true, { preserveDrawingBuffer: true, stencil: true }, true);
    this.scene = new Scene(this.engine);
    this.scene.clearColor = Color4.FromColor3(color3(cssVar("--panel")), 1);
    if (kind === "flat") {
      const camera = new TargetCamera("flat", new Vector3(0, 0, -10), this.scene);
      camera.setTarget(Vector3.Zero());
      camera.mode = Camera.ORTHOGRAPHIC_CAMERA;
      camera.minZ = 0.01;
      camera.maxZ = 100;
      this.camera = camera;
    } else {
      const camera = new ArcRotateCamera("orbit", -0.9, 1.05, 12, Vector3.Zero(), this.scene);
      camera.upVector = new Vector3(0, 0, 1);
      camera.minZ = 0.05;
      camera.wheelDeltaPercentage = 0.01;
      camera.panningSensibility = 400;
      camera.lowerRadiusLimit = 0.5;
      camera.attachControl(canvas, true);
      this.camera = camera;
      // A light from the eye, so whatever is looked at is lit; and a soft
      // one from everywhere, so its back is not black.
      const sun = new DirectionalLight("sun", new Vector3(0, 0, -1), this.scene);
      sun.intensity = 0.75;
      const sky = new HemisphericLight("sky", new Vector3(0, 0, 1), this.scene);
      sky.intensity = 0.45;
      sky.groundColor = new Color3(0.35, 0.35, 0.38);
      this.scene.onBeforeRenderObservable.add(() => {
        sun.direction = camera.getForwardRay().direction;
      });
    }
    this.scene.onBeforeRenderObservable.add(() => {
      this.swap();
      this.keepDotsSized();
    });
    this.engine.runRenderLoop(() => {
      // Only the view being shown: a hidden canvas has no size.
      if (canvas.offsetParent !== null) this.scene.render();
    });
    new ResizeObserver(() => {
      this.engine.resize();
      // A line's width is in pixels of the resolution it was made for.
      const resolution = this.width(1).resolution;
      for (const batch of this.batches) {
        for (const m of batch.meshes) {
          if (m.name === "line") (m.material as GreasedLineSimpleMaterial).resolution = resolution;
        }
      }
    }).observe(canvas);
  }

  /** The canvas's size in CSS pixels. */
  size() {
    const r = this.canvas.getBoundingClientRect();
    return { w: r.width || 1, h: r.height || 1 };
  }

  /** For the flat view: the model rectangle the canvas shows. */
  frame(cx: number, cy: number, scale: number) {
    const { w, h } = this.size();
    const cam = this.camera;
    // The bounds are the camera's own, about where it stands — not the
    // model's: the camera moves to the centre, and they stay round it.
    cam.orthoLeft = -w / (2 * scale);
    cam.orthoRight = w / (2 * scale);
    cam.orthoBottom = -h / (2 * scale);
    cam.orthoTop = h / (2 * scale);
    cam.position = new Vector3(cx, cy, -10);
    cam.setTarget(new Vector3(cx, cy, 0));
    // The view changed with nothing rebuilt: the points have to be
    // measured against it again.
    this.keepDotsSized();
  }

  /** How big one CSS pixel is, in model units, at `p`. */
  private pixel(p: Vector3): number {
    const { h } = this.size();
    const cam = this.camera;
    if (cam.mode === Camera.ORTHOGRAPHIC_CAMERA) return ((cam.orthoTop ?? 1) - (cam.orthoBottom ?? -1)) / h;
    const depth = Vector3.Dot(p.subtract(cam.position), cam.getForwardRay().direction);
    return (2 * Math.max(depth, 1e-3) * Math.tan(cam.fov / 2)) / h;
  }

  private keepDotsSized() {
    for (const batch of this.batches) {
      for (const { mesh, radius } of batch.dots) mesh.scaling.setAll(2 * radius * this.pixel(mesh.position));
    }
  }

  /** The batch being built. */
  private get open(): Batch {
    return this.batches[this.batches.length - 1];
  }

  private add(mesh: AbstractMesh) {
    mesh.isVisible = false;
    this.open.meshes.push(mesh);
  }

  /** Before a frame: the newest picture whose meshes are all ready, if it
   *  is not the one on screen, takes its place, and the older go. */
  private swap() {
    for (let k = this.batches.length - 1; k > 0; k--) {
      const batch = this.batches[k];
      if (!batch.meshes.every((m) => m.isReady(true))) continue;
      for (const m of batch.meshes) m.isVisible = true;
      for (const old of this.batches.splice(0, k)) dispose(old);
      return;
    }
  }

  /** Whether what was last drawn is what is on screen — or there is no
   *  screen: a view hidden is not drawn, and waits for nothing. */
  get settled(): boolean {
    return this.batches.length === 1 || this.canvas.offsetParent === null;
  }

  /** Start drawing everything again. What is on screen stays there until
   *  the new picture is ready to take its place. */
  clear() {
    // Measured now, not when the observer next says so: a view drawn the
    // moment it is first shown still has the size it had hidden — 300 by
    // 150, a canvas's default — and its lines would be made a third as
    // thick as asked.
    this.engine.resize();
    // Pictures built but never shown, when the next comes before they are
    // ready, past a couple: none is ever going to be looked at.
    while (this.batches.length > 3) dispose(this.batches.splice(1, 1)[0]);
    this.batches.push({ meshes: [], dots: [] });
  }

  private width(px: number) {
    const engine = this.engine;
    return {
      width: px / engine.getHardwareScalingLevel(),
      sizeAttenuation: true,
      resolution: new Vector2(engine.getRenderWidth(), engine.getRenderHeight()),
    };
  }

  /** Several polylines in one style, as one mesh. */
  lines(polylines: V3[][], style: LineStyle) {
    const points = polylines.filter((l) => l.length > 1).map((l) => l.flat());
    if (!points.length) return;
    const mesh = CreateGreasedLine(
      "line",
      { points },
      {
        color: color3(style.color),
        materialType: GreasedLineMeshMaterialType.MATERIAL_TYPE_SIMPLE,
        // A colours texture of its own, unused but required. Left out, every
        // line shares one static texture — made for whichever engine came
        // first, and disposed with the first line disposed — and every line
        // after that never becomes ready to draw.
        colorsTexture: new RawTexture(
          new Uint8Array(4),
          1,
          1,
          Engine.TEXTUREFORMAT_RGBA,
          this.scene,
          false,
          false,
          RawTexture.NEAREST_NEAREST,
        ),
        ...this.width(style.width),
        ...(style.dash ? { useDash: true, dashCount: 40, dashRatio: 0.5 } : {}),
      },
      this.scene,
    ) as GreasedLineMesh;
    const material = mesh.material as GreasedLineSimpleMaterial;
    if (style.alpha !== undefined && style.alpha < 1) material.alpha = style.alpha;
    if (style.onTop) mesh.renderingGroupId = ON_TOP;
    else material.zOffset = -2;
    mesh.isPickable = false;
    this.add(mesh);
  }

  line(points: V3[], style: LineStyle) {
    this.lines([points], style);
  }

  /** A point, `radius` CSS pixels, with a ring round it if asked. */
  dot(p: V3, radius: number, fill: string, ring?: string) {
    const make = (r: number, c: string, group: number) => {
      const s = CreateSphere("dot", { diameter: 1, segments: 8 }, this.scene);
      s.position = new Vector3(p[0], p[1], p[2]);
      const m = new StandardMaterial("dot", this.scene);
      m.emissiveColor = color3(c);
      m.disableLighting = true;
      s.material = m;
      s.renderingGroupId = group;
      s.isPickable = false;
      this.add(s);
      this.open.dots.push({ mesh: s, radius: r });
    };
    if (ring) make(radius + 2, ring, RINGS);
    make(radius, fill, POINTS);
    this.keepDotsSized();
  }

  /** A surface from a grid of points, `rows × cols`, row by row; a colour
   *  per quad if `colors` is given, flat across it. */
  surface(grid: V3[], rows: number, cols: number, color: string, colors?: (i: number, j: number) => number) {
    const positions: number[] = [];
    const indices: number[] = [];
    const vertexColors: number[] = [];
    const base = color3(color);
    const at = (i: number, j: number) => grid[i * cols + j];
    for (let i = 0; i < rows - 1; i++) {
      for (let j = 0; j < cols - 1; j++) {
        const k = positions.length / 3;
        for (const p of [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)]) positions.push(...p);
        indices.push(k, k + 1, k + 2, k, k + 2, k + 3);
        const shade = colors ? colors(i, j) : 1;
        for (let n = 0; n < 4; n++) vertexColors.push(base.r * shade, base.g * shade, base.b * shade, 1);
      }
    }
    const normals: number[] = [];
    VertexData.ComputeNormals(positions, indices, normals);
    const data = new VertexData();
    data.positions = positions;
    data.indices = indices;
    data.normals = normals;
    data.colors = vertexColors;
    const mesh = new Mesh("surface", this.scene);
    data.applyToMesh(mesh);
    const material = new StandardMaterial("surface", this.scene);
    material.diffuseColor = Color3.White();
    material.specularColor = new Color3(0.15, 0.15, 0.15);
    material.backFaceCulling = false;
    material.twoSidedLighting = true;
    mesh.material = material;
    mesh.isPickable = false;
    this.add(mesh);
  }

  /** Where `p` is on the canvas, in CSS pixels, and how far in front. */
  project(p: V3): [number, number, number] {
    const { w, h } = this.size();
    const v = Vector3.Project(
      new Vector3(p[0], p[1], p[2]),
      Matrix.Identity(),
      this.scene.getTransformMatrix(),
      this.camera.viewport.toGlobal(w, h),
    );
    return [v.x, v.y, v.z];
  }

  /** Where the pointer at `(x, y)` meets the plane through `through`
   *  square to the eye: how a point is dragged in 3D. */
  dragTo(x: number, y: number, through: V3): V3 | null {
    // In CSS pixels, as a pointer event gives them: Babylon applies the
    // hardware scaling itself.
    const ray = this.scene.createPickingRay(x, y, Matrix.Identity(), this.camera);
    const at = new Vector3(through[0], through[1], through[2]);
    const plane = Plane.FromPositionAndNormal(at, this.camera.getForwardRay().direction);
    const d = ray.intersectsPlane(plane);
    if (d === null) return null;
    const p = ray.origin.add(ray.direction.scale(d));
    return [p.x, p.y, p.z];
  }

  /** The way the eye looks. */
  forward(): V3 {
    const d = this.camera.getForwardRay().direction;
    return [d.x, d.y, d.z];
  }
}
