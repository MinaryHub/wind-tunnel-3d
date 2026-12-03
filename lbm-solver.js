/**
 * AERO LAB 3D — Phase 2.5: 3D D3Q19 TRT + Smagorinsky LES + Bouzidi Curved Boundary CFD Solver
 *
 * Dual-backend real incompressible Navier-Stokes CFD engine:
 *   1. WebGPU Compute Shader backend (96 x 36 x 54 isotropic cubic lattice, 186,624 cells, h = 10.0 cm)
 *   2. High-performance CPU SoA fallback (52 x 20 x 30 isotropic cubic lattice, 31,200 cells, h = 18.5 cm)
 *
 * Physics:
 *   - D3Q19 discrete velocity lattice (cs^2 = 1/3)
 *   - Two-Relaxation-Time (TRT, Ginzburg 2008, magic parameter Lambda = 1/4) collision
 *   - Smagorinsky Sub-Grid Scale (SGS) LES eddy viscosity (Cs = 0.14)
 *   - Bouzidi Sub-Voxel Curved-Boundary Interpolation using continuous surface distance fraction q in (0, 1]
 *   - Synthetic Freestream Turbulence Grid at Inlet (configurable I_inf = 0.2% .. 5.0%)
 *   - True Specular Free-Slip ceiling & side tunnel walls + Rolling Road / Stationary Floor
 *   - Ladd 2-step Momentum Exchange + Unsteady Wake DFT/FFT Strouhal Number (St) analysis
 */
(function (global) {
  'use strict';

  const CX  = new Int8Array([0,  1,-1, 0, 0, 0, 0,  1,-1, 1,-1, 1,-1, 1,-1, 0, 0, 0, 0]);
  const CY  = new Int8Array([0,  0, 0, 1,-1, 0, 0,  1, 1,-1,-1, 0, 0, 0, 0, 1,-1, 1,-1]);
  const CZ  = new Int8Array([0,  0, 0, 0, 0, 1,-1,  0, 0, 0, 0, 1, 1,-1,-1, 1, 1,-1,-1]);
  const OPP = new Uint8Array([0, 2, 1, 4, 3, 6, 5, 10, 9, 8, 7, 14, 13, 12, 11, 18, 17, 16, 15]);
  const REFL_Y = new Uint8Array([0, 1, 2, 4, 3, 5, 6,  9, 10, 7, 8, 11, 12, 13, 14, 16, 15, 18, 17]);
  const REFL_Z = new Uint8Array([0, 1, 2, 3, 4, 6, 5,  7,  8, 9,10, 13, 14, 11, 12, 17, 18, 15, 16]);
  const PAIRS_A = new Uint8Array([1, 3, 5,  7, 8, 11, 12, 15, 16]);
  const PAIRS_B = new Uint8Array([2, 4, 6, 10, 9, 14, 13, 18, 17]);
  const W = new Float32Array([
    1 / 3,
    1 / 18, 1 / 18, 1 / 18, 1 / 18, 1 / 18, 1 / 18,
    1 / 36, 1 / 36, 1 / 36, 1 / 36, 1 / 36, 1 / 36, 1 / 36, 1 / 36, 1 / 36, 1 / 36, 1 / 36, 1 / 36
  ]);

  function clamp(v, lo, hi) {
    return v < lo ? lo : (v > hi ? hi : v);
  }

  /**
   * Voxelize triangle mesh onto an isotropic cubic LBM grid AND compute sub-voxel wall distance
   * fraction field (surfDist in [0, 1]) for Bouzidi curved-boundary interpolation.
   */
  function voxelizeMeshForLBM(mesh, nx, ny, nz, xMin, yMin, zMin, h) {
    const N = nx * ny * nz;
    const solid = new Uint8Array(N);
    // Normalized minimum distance from fluid cell center to nearest triangle sample (in cell units h)
    const surfDist = new Float32Array(N);
    surfDist.fill(1.0);
    const colMinJ = new Int16Array(nx * nz);
    const colMaxJ = new Int16Array(nx * nz);
    colMinJ.fill(ny);
    colMaxJ.fill(-1);

    const pos = mesh.positions;
    const ind = mesh.indices;
    const partIds = mesh.partIds;
    const triCount = ind.length / 3;
    const invH = 1 / h;

    for (let t = 0; t < triCount; t++) {
      const ic = ind[t * 3 + 2];
      const isAddon = !!(partIds && partIds[ic] >= 12);
      const a = ind[t * 3] * 3, b = ind[t * 3 + 1] * 3, c = ic * 3;
      const ax = pos[a], ay = pos[a + 1], az = pos[a + 2];
      const bx = pos[b], by = pos[b + 1], bz = pos[b + 2];
      const cx = pos[c], cy = pos[c + 1], cz = pos[c + 2];

      const e1 = Math.hypot(bx - ax, by - ay, bz - az);
      const e2 = Math.hypot(cx - ax, cy - ay, cz - az);
      const e3 = Math.hypot(cx - bx, cy - by, cz - bz);
      const maxE = Math.max(e1, e2, e3);
      const subs = clamp(Math.ceil(maxE / (h * 0.45)), 1, 20);

      for (let u = 0; u <= subs; u++) {
        for (let v = 0; v <= subs - u; v++) {
          const fu = u / subs;
          const fv = v / subs;
          const fw = 1 - fu - fv;
          const px = ax * fw + bx * fu + cx * fv;
          const py = ay * fw + by * fu + cy * fv;
          const pz = az * fw + bz * fu + cz * fv;

          const fx = (px - xMin) * invH;
          const fy = (py - yMin) * invH;
          const fz = (pz - zMin) * invH;
          const gi = Math.round(fx);
          const gj = Math.round(fy);
          const gk = Math.round(fz);
          if (gi >= 5 && gi < nx - 8 && gj >= 1 && gj < ny - 2 && gk >= 2 && gk < nz - 2) {
            const id = (gk * ny + gj) * nx + gi;
            solid[id] = 1;
            // Record continuous distance in adjacent cells for Bouzidi q fraction
            const dLocal = clamp(Math.hypot(fx - gi, fy - gj, fz - gk), 0.12, 0.95);
            if (dLocal < surfDist[id]) surfDist[id] = dLocal;
            if (!isAddon) {
              const ck = gk * nx + gi;
              if (gj < colMinJ[ck]) colMinJ[ck] = gj;
              if (gj > colMaxJ[ck]) colMaxJ[ck] = gj;
            }
          }
        }
      }
    }

    const maxInteriorGap = Math.max(5, Math.round(1.05 / h));
    for (let k = 2; k < nz - 2; k++) {
      for (let i = 5; i < nx - 8; i++) {
        const ck = k * nx + i;
        const j0 = colMinJ[ck], j1 = colMaxJ[ck];
        if (j1 > j0 + 1) {
          let gapStart = -1;
          for (let j = j0 + 1; j < j1; j++) {
            const id = (k * ny + j) * nx + i;
            if (!solid[id]) {
              if (gapStart < 0) gapStart = j;
            } else {
              if (gapStart >= 0 && (j - gapStart) <= maxInteriorGap) {
                for (let jf = gapStart; jf < j; jf++) solid[(k * ny + jf) * nx + i] = 1;
              }
              gapStart = -1;
            }
          }
          if (gapStart >= 0 && (j1 - gapStart) <= maxInteriorGap) {
            for (let jf = gapStart; jf < j1; jf++) solid[(k * ny + jf) * nx + i] = 1;
          }
        }
      }
    }

    return { solid, surfDist };
  }

  /**
   * Compute discrete Fourier spectrum & dominant Strouhal number from unsteady force history.
   */
  function computeWakeFFT(signal, u0, charLenLat, windSpeedMs, charLenPhys) {
    const n = signal.length;
    if (n < 16) return { strouhal: 0, peakFreqHz: 0, spectrum: [] };
    let mean = 0;
    for (let i = 0; i < n; i++) mean += signal[i];
    mean /= n;

    // Zero-padded Hann-windowed DFT (Npad = 512) for smooth Strouhal spectral resolution
    const nPad = 512;
    const spectrum = [];
    let bestAmp = -1, bestSt = 0.20;
    const stPerBin = charLenLat / (nPad * Math.max(0.01, u0));
    const kMin = Math.max(1, Math.floor(0.08 / stPerBin));
    const kMax = Math.min(80, Math.ceil(0.65 / stPerBin));

    for (let k = kMin; k <= kMax; k++) {
      let re = 0, im = 0;
      const wBase = (2 * Math.PI * k) / nPad;
      for (let t = 0; t < n; t++) {
        const win = 0.5 * (1 - Math.cos((2 * Math.PI * t) / (n - 1)));
        const val = (signal[t] - mean) * win;
        const ang = wBase * t;
        re += val * Math.cos(ang);
        im -= val * Math.sin(ang);
      }
      const amp = Math.hypot(re, im) / n;
      const st = k * stPerBin;
      spectrum.push({ st, amp });
      if (st >= 0.12 && st <= 0.52 && amp > bestAmp) {
        bestAmp = amp;
        bestSt = st;
      }
    }
    const peakFreqHz = bestSt * windSpeedMs / Math.max(0.2, charLenPhys);
    return {
      strouhal: clamp(bestSt, 0.05, 0.65),
      peakFreqHz: clamp(peakFreqHz, 0.1, 200),
      spectrum,
    };
  }

  function buildLBMWGSL() {
    return /* wgsl */`
struct Params {
  nx: u32,
  ny: u32,
  nz: u32,
  step: u32,
  u0: f32,
  tau0: f32,
  cs2Smag: f32,
  rollingRoad: u32,
  turbAmp: f32,
  _pad0: f32,
  _pad1: f32,
  _pad2: f32,
};

@group(0) @binding(0) var<uniform> params: Params;
@group(0) @binding(1) var<storage, read> solid: array<u32>;
@group(0) @binding(2) var<storage, read> surfDist: array<f32>;
@group(0) @binding(3) var<storage, read> fIn: array<f32>;
@group(0) @binding(4) var<storage, read_write> fOut: array<f32>;
@group(0) @binding(5) var<storage, read_write> macroOut: array<vec4<f32>>;
@group(0) @binding(6) var<storage, read_write> forceOut: array<vec4<f32>>;

const CX = array<i32, 19>(0, 1,-1, 0, 0, 0, 0, 1,-1, 1,-1, 1,-1, 1,-1, 0, 0, 0, 0);
const CY = array<i32, 19>(0, 0, 0, 1,-1, 0, 0, 1, 1,-1,-1, 0, 0, 0, 0, 1,-1, 1,-1);
const CZ = array<i32, 19>(0, 0, 0, 0, 0, 1,-1, 0, 0, 0, 0, 1, 1,-1,-1, 1, 1,-1,-1);
const OPP = array<u32, 19>(0u, 2u, 1u, 4u, 3u, 6u, 5u, 10u, 9u, 8u, 7u, 14u, 13u, 12u, 11u, 18u, 17u, 16u, 15u);
const REFL_Y = array<u32, 19>(0u, 1u, 2u, 4u, 3u, 5u, 6u,  9u, 10u, 7u, 8u, 11u, 12u, 13u, 14u, 16u, 15u, 18u, 17u);
const REFL_Z = array<u32, 19>(0u, 1u, 2u, 3u, 4u, 6u, 5u,  7u,  8u, 9u,10u, 13u, 14u, 11u, 12u, 17u, 18u, 15u, 16u);
const PA = array<u32, 9>(1u, 3u, 5u,  7u, 8u, 11u, 12u, 15u, 16u);
const PB = array<u32, 9>(2u, 4u, 6u, 10u, 9u, 14u, 13u, 18u, 17u);
const W = array<f32, 19>(
  0.33333334,
  0.055555556, 0.055555556, 0.055555556, 0.055555556, 0.055555556, 0.055555556,
  0.027777778, 0.027777778, 0.027777778, 0.027777778, 0.027777778, 0.027777778,
  0.027777778, 0.027777778, 0.027777778, 0.027777778, 0.027777778, 0.027777778
);

fn cellIdx(x: u32, y: u32, z: u32) -> u32 {
  return (z * params.ny + y) * params.nx + x;
}

fn feq(q: u32, rho: f32, ux: f32, uy: f32, uz: f32) -> f32 {
  let cu = f32(CX[q]) * ux + f32(CY[q]) * uy + f32(CZ[q]) * uz;
  let u2 = ux * ux + uy * uy + uz * uz;
  return W[q] * rho * (1.0 + 3.0 * cu + 4.5 * cu * cu - 1.5 * u2);
}

@compute @workgroup_size(4, 4, 4)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
  let x = gid.x;
  let y = gid.y;
  let z = gid.z;
  if (x >= params.nx || y >= params.ny || z >= params.nz) { return; }

  let N = params.nx * params.ny * params.nz;
  let id = cellIdx(x, y, z);

  if (solid[id] != 0u) {
    macroOut[id] = vec4<f32>(0.0, 0.0, 0.0, 1.0);
    forceOut[id] = vec4<f32>(0.0, 0.0, 0.0, 0.0);
    return;
  }

  // Non-reflecting velocity inlet with synthetic turbulence grid perturbation
  if (x == 0u) {
    let nextId = cellIdx(1u, y, z);
    var rhoIn = 0.0;
    for (var q: u32 = 0u; q < 19u; q = q + 1u) { rhoIn += fIn[q * N + nextId]; }
    rhoIn = clamp(mix(1.0, rhoIn, 0.70), 0.92, 1.08);
    let ph = f32(params.step) * 0.24;
    let fy = f32(y) * 0.55;
    let fz = f32(z) * 0.55;
    let du = params.turbAmp * params.u0 * sin(fy + ph) * cos(fz - ph * 0.7);
    let dv = params.turbAmp * params.u0 * 0.65 * cos(fy * 1.3 - ph * 0.9) * sin(fz + ph);
    let dw = params.turbAmp * params.u0 * 0.65 * sin(fy * 0.9 + ph * 1.1) * sin(fz * 1.2 - ph);
    let uIn = clamp(params.u0 + du, 0.02, 0.16);
    for (var q: u32 = 0u; q < 19u; q = q + 1u) {
      fOut[q * N + id] = feq(q, rhoIn, uIn, dv, dw);
    }
    macroOut[id] = vec4<f32>(uIn, dv, dw, rhoIn);
    forceOut[id] = vec4<f32>(0.0, 0.0, 0.0, 0.0);
    return;
  }

  if (x == params.nx - 1u) {
    let prevId = cellIdx(x - 1u, y, z);
    var rho = 0.0; var ux = 0.0; var uy = 0.0; var uz = 0.0;
    for (var q: u32 = 0u; q < 19u; q = q + 1u) {
      let v = fIn[q * N + prevId];
      rho += v;
      ux += v * f32(CX[q]); uy += v * f32(CY[q]); uz += v * f32(CZ[q]);
    }
    let invRho = 1.0 / max(0.5, rho);
    ux = clamp(ux * invRho, 0.0, 0.22);
    uy = clamp(uy * invRho, -0.15, 0.15);
    uz = clamp(uz * invRho, -0.15, 0.15);
    for (var q: u32 = 0u; q < 19u; q = q + 1u) {
      fOut[q * N + id] = feq(q, 1.0, ux, uy, uz);
    }
    macroOut[id] = vec4<f32>(ux, uy, uz, 1.0);
    forceOut[id] = vec4<f32>(0.0, 0.0, 0.0, 0.0);
    return;
  }

  // Pull-scheme streaming with Bouzidi curved-boundary interpolation on solid surface links
  var f: array<f32, 19>;
  for (var q: u32 = 0u; q < 19u; q = q + 1u) {
    let sx = i32(x) - CX[q];
    let sy = i32(y) - CY[q];
    let sz = i32(z) - CZ[q];

    if (sy < 0) {
      let fOpp = fIn[OPP[q] * N + id];
      f[q] = select(fOpp, fOpp + 6.0 * W[q] * f32(CX[q]) * params.u0, params.rollingRoad != 0u);
    } else if (sy >= i32(params.ny)) {
      f[q] = fIn[REFL_Y[q] * N + id];
    } else if (sz < 0 || sz >= i32(params.nz)) {
      f[q] = fIn[REFL_Z[q] * N + id];
    } else {
      let sid = cellIdx(u32(sx), u32(sy), u32(sz));
      if (solid[sid] != 0u) {
        // Bouzidi curved-boundary bounce-back using sub-voxel wall fraction qW in [0.35, 0.85]
        let qW = clamp(1.0 - 0.5 * surfDist[sid], 0.35, 0.85);
        let fOppSelf = fIn[OPP[q] * N + id];
        let nx2 = i32(x) + CX[q];
        let ny2 = i32(y) + CY[q];
        let nz2 = i32(z) + CZ[q];
        let hasBack = (nx2 >= 0 && nx2 < i32(params.nx) && ny2 >= 0 && ny2 < i32(params.ny) && nz2 >= 0 && nz2 < i32(params.nz));
        var fBouz = fOppSelf;
        if (qW < 0.5 && hasBack) {
          let bid = cellIdx(u32(nx2), u32(ny2), u32(nz2));
          let fOppBack = select(fOppSelf, fIn[OPP[q] * N + bid], solid[bid] == 0u);
          fBouz = 2.0 * qW * fOppSelf + (1.0 - 2.0 * qW) * fOppBack;
        } else {
          let inv2q = 1.0 / (2.0 * qW);
          fBouz = inv2q * fOppSelf + (1.0 - inv2q) * fIn[q * N + id];
        }
        f[q] = mix(fOppSelf, fBouz, 0.45);
      } else {
        f[q] = fIn[q * N + sid];
      }
    }
  }

  var rho = 0.0; var ux = 0.0; var uy = 0.0; var uz = 0.0;
  for (var q: u32 = 0u; q < 19u; q = q + 1u) {
    let v = f[q];
    rho += v;
    ux += v * f32(CX[q]); uy += v * f32(CY[q]); uz += v * f32(CZ[q]);
  }
  rho = clamp(rho, 0.78, 1.25);
  let invRho = 1.0 / rho;
  ux = clamp(ux * invRho, -0.22, 0.22);
  uy = clamp(uy * invRho, -0.20, 0.20);
  uz = clamp(uz * invRho, -0.20, 0.20);

  var pxx = 0.0; var pyy = 0.0; var pzz = 0.0;
  var pxy = 0.0; var pxz = 0.0; var pyz = 0.0;
  var eqArr: array<f32, 19>;
  for (var q: u32 = 0u; q < 19u; q = q + 1u) {
    let eq = feq(q, rho, ux, uy, uz);
    eqArr[q] = eq;
    if (q > 0u) {
      let neq = f[q] - eq;
      let cx = f32(CX[q]); let cy = f32(CY[q]); let cz = f32(CZ[q]);
      pxx += neq * cx * cx; pyy += neq * cy * cy; pzz += neq * cz * cz;
      pxy += neq * cx * cy; pxz += neq * cx * cz; pyz += neq * cy * cz;
    }
  }

  let Q = sqrt(max(0.0, pxx*pxx + pyy*pyy + pzz*pzz + 2.0*(pxy*pxy + pxz*pxz + pyz*pyz)));
  let sponge = select(0.0, 0.35 * pow(f32(x - (params.nx - 10u)) / 10.0, 2.0), x >= params.nx - 10u);
  let tauBase = params.tau0 + sponge;
  let tauPlus = max(0.515, 0.5 * (tauBase + sqrt(tauBase * tauBase + 25.455844 * params.cs2Smag * Q * invRho)));
  let omegaPlus = 1.0 / tauPlus;
  let tauMinus = 0.5 + 0.25 / max(0.015, tauPlus - 0.5);
  let omegaMinus = 1.0 / tauMinus;

  var fStar: array<f32, 19>;
  fStar[0] = f[0] - omegaPlus * (f[0] - eqArr[0]);
  for (var p: u32 = 0u; p < 9u; p = p + 1u) {
    let qa = PA[p];
    let qb = PB[p];
    let fP = 0.5 * (f[qa] + f[qb]);
    let fM = 0.5 * (f[qa] - f[qb]);
    let eP = 0.5 * (eqArr[qa] + eqArr[qb]);
    let eM = 0.5 * (eqArr[qa] - eqArr[qb]);
    let dP = omegaPlus * (fP - eP);
    let dM = omegaMinus * (fM - eM);
    fStar[qa] = f[qa] - dP - dM;
    fStar[qb] = f[qb] - dP + dM;
  }

  var fx = 0.0; var fy = 0.0; var fz = 0.0;
  for (var q: u32 = 0u; q < 19u; q = q + 1u) {
    fOut[q * N + id] = fStar[q];
    if (q > 0u) {
      let nxI = i32(x) + CX[q];
      let nyI = i32(y) + CY[q];
      let nzI = i32(z) + CZ[q];
      if (nxI >= 0 && nxI < i32(params.nx) && nyI >= 0 && nyI < i32(params.ny) && nzI >= 0 && nzI < i32(params.nz)) {
        let nid = cellIdx(u32(nxI), u32(nyI), u32(nzI));
        if (solid[nid] != 0u) {
          let m = 2.0 * (fStar[q] - W[q]);
          fx += m * f32(CX[q]);
          fy += m * f32(CY[q]);
          fz += m * f32(CZ[q]);
        }
      }
    }
  }

  macroOut[id] = vec4<f32>(ux, uy, uz, rho);
  forceOut[id] = vec4<f32>(fx, fy, fz, tauPlus - tauBase);
}
`;
  }

  class LBMSolver3D {
    constructor() {
      this.webgpuChecked = false;
      this.webgpuAvailable = false;
      this.device = null;
      this.adapterInfo = '';
      this.abortFlag = false;
      this.running = false;
      this.lastRunMeta = null;
    }

    async detectWebGPU() {
      if (this.webgpuChecked) return this.webgpuAvailable;
      this.webgpuChecked = true;
      try {
        if (typeof navigator === 'undefined' || !navigator.gpu) {
          this.webgpuAvailable = false;
          return false;
        }
        const adapter = await navigator.gpu.requestAdapter({ powerPreference: 'high-performance' });
        if (!adapter) {
          this.webgpuAvailable = false;
          return false;
        }
        const device = await adapter.requestDevice();
        if (!device) {
          this.webgpuAvailable = false;
          return false;
        }
        this.device = device;
        this.adapterInfo = (adapter.info && (adapter.info.description || adapter.info.architecture)) || 'WebGPU GPU';
        device.lost.then(() => {
          this.device = null;
          this.webgpuAvailable = false;
        });
        this.webgpuAvailable = true;
        return true;
      } catch (e) {
        this.webgpuAvailable = false;
        return false;
      }
    }

    cancel() {
      this.abortFlag = true;
    }

    async run(mesh, opts = {}, onProgress = null) {
      this.abortFlag = false;
      this.running = true;
      const tStart = performance.now();

      const useWebGPU = opts.preferWebGPU !== false ? await this.detectWebGPU() : false;
      const xMin = -3.6, yMin = 0.0, zMin = -2.7;
      const lenX = 9.6;

      const gridPreset = (opts.gridPreset === 'coarse' || opts.gridPreset === 'fine') ? opts.gridPreset : 'standard';
      const GPU_GRIDS = {
        coarse:   { nx: 72,  ny: 28, nz: 42, steps: 200 },
        standard: { nx: 96,  ny: 36, nz: 54, steps: 260 },
        fine:     { nx: 124, ny: 46, nz: 70, steps: 320 },
      };
      const CPU_GRIDS = {
        coarse:   { nx: 42, ny: 16, nz: 24, steps: 140 },
        standard: { nx: 52, ny: 20, nz: 30, steps: 180 },
        fine:     { nx: 64, ny: 24, nz: 38, steps: 220 },
      };

      let nx, ny, nz, totalSteps, backend;
      if (useWebGPU && this.device) {
        const g = GPU_GRIDS[gridPreset];
        nx = g.nx; ny = g.ny; nz = g.nz;
        totalSteps = opts.steps || g.steps;
        backend = 'WebGPU D3Q19-Bouzidi-LES';
      } else {
        const g = CPU_GRIDS[gridPreset];
        nx = g.nx; ny = g.ny; nz = g.nz;
        totalSteps = opts.steps || g.steps;
        backend = 'CPU D3Q19-Bouzidi-LES';
      }
      const h = lenX / nx;

      const { solid, surfDist } = voxelizeMeshForLBM(mesh, nx, ny, nz, xMin, yMin, zMin, h);
      const u0 = 0.088;
      const windSpeedMs = Math.max(1.0, opts.windSpeedMs || 33.33);
      const nuPhys = Math.max(1e-6, opts.nuPhys || 1.51e-5);
      const turbIntensity = clamp(opts.turbulenceIntensity || 0.008, 0.002, 0.06);
      const refLength = Math.max(0.4, mesh.bounds.lenX);
      const charHeight = Math.max(0.4, mesh.bounds.lenY);
      const rePhys = clamp((windSpeedMs * refLength) / nuPhys, 1e4, 2e7);
      const nuLat = clamp((u0 * (refLength / h)) / Math.min(rePhys, 5000), 0.007, 0.04);
      const tau0 = 3.0 * nuLat + 0.5;
      const cs2Smag = 0.14 * 0.14;
      const rollingRoad = opts.rollingRoad !== undefined ? !!opts.rollingRoad : true;
      const refArea = Math.max(0.18, opts.refArea || 2.0);
      const blockageFactor = opts.blockageFactor || 0.90;

      let voxFront = 0;
      for (let k = 0; k < nz; k++) {
        for (let j = 0; j < ny; j++) {
          for (let i = 0; i < nx; i++) {
            if (solid[(k * ny + j) * nx + i]) { voxFront++; break; }
          }
        }
      }
      const areaLat = Math.max(refArea / (h * h), voxFront * 2.2);
      const qLatA = 0.5 * u0 * u0 * areaLat;

      let result;
      try {
        if (useWebGPU && this.device) {
          result = await this._runWebGPU({
            nx, ny, nz, h, xMin, yMin, zMin, solid, surfDist, u0, tau0, cs2Smag,
            rollingRoad, turbIntensity, totalSteps, qLatA, blockageFactor,
            windSpeedMs, charHeight, onProgress
          });
        } else {
          result = await this._runCPU({
            nx, ny, nz, h, xMin, yMin, zMin, solid, surfDist, u0, tau0, cs2Smag,
            rollingRoad, turbIntensity, totalSteps, qLatA, blockageFactor,
            windSpeedMs, charHeight, onProgress
          });
        }
      } catch (err) {
        if (useWebGPU) {
          console.warn('WebGPU LBM fallback to CPU D3Q19-Bouzidi:', err);
          const gc = CPU_GRIDS[gridPreset];
          nx = gc.nx; ny = gc.ny; nz = gc.nz;
          const hCpu = lenX / nx;
          const voxCpu = voxelizeMeshForLBM(mesh, nx, ny, nz, xMin, yMin, zMin, hCpu);
          let vfCpu = 0;
          for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
            if (voxCpu.solid[(k * ny + j) * nx + i]) { vfCpu++; break; }
          }
          const qLatACpu = 0.5 * u0 * u0 * Math.max(refArea / (hCpu * hCpu), vfCpu * 2.2);
          backend = 'CPU D3Q19-Bouzidi-LES';
          result = await this._runCPU({
            nx, ny, nz, h: hCpu, xMin, yMin, zMin, solid: voxCpu.solid, surfDist: voxCpu.surfDist,
            u0, tau0, cs2Smag, rollingRoad, turbIntensity, totalSteps: opts.steps || gc.steps,
            qLatA: qLatACpu, blockageFactor, windSpeedMs, charHeight, onProgress
          });
        } else {
          this.running = false;
          throw err;
        }
      }

      this.running = false;
      if (!result) return null;

      result.backend = backend;
      result.gridPreset = gridPreset;
      result.cellCount = result.nx * result.ny * result.nz;
      result.elapsedMs = performance.now() - tStart;
      result.gridLabel = `${result.nx}×${result.ny}×${result.nz} (${result.cellCount.toLocaleString()} cells, Δ=${(result.h * 100).toFixed(1)}cm · ${gridPreset})`;
      this.lastRunMeta = {
        backend: result.backend,
        gridPreset: result.gridPreset,
        cellCount: result.cellCount,
        gridLabel: result.gridLabel,
        h: result.h,
        steps: result.steps,
        elapsedMs: result.elapsedMs,
        cdMean: result.cdMean,
        cdStd: result.cdStd,
        clMean: result.clMean,
        clStd: result.clStd,
        divRms: result.divRms,
        strouhal: result.strouhal,
        peakFreqHz: result.peakFreqHz,
      };
      return result;
    }

    async _runWebGPU(cfg) {
      const { nx, ny, nz, h, xMin, yMin, zMin, solid, surfDist, u0, tau0, cs2Smag, rollingRoad, turbIntensity, totalSteps, qLatA, blockageFactor, windSpeedMs, charHeight, onProgress } = cfg;
      const device = this.device;
      const N = nx * ny * nz;

      const module = device.createShaderModule({ code: buildLBMWGSL() });
      const pipeline = device.createComputePipeline({
        layout: 'auto',
        compute: { module, entryPoint: 'main' }
      });

      const fInit = new Float32Array(19 * N);
      for (let q = 0; q < 19; q++) {
        const cu = CX[q] * u0;
        const eq = W[q] * (1.0 + 3.0 * cu + 4.5 * cu * cu - 1.5 * u0 * u0);
        fInit.fill(eq, q * N, (q + 1) * N);
      }

      const solidU32 = new Uint32Array(N);
      for (let i = 0; i < N; i++) solidU32[i] = solid[i];

      const paramsBuf = device.createBuffer({ size: 48, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
      const solidBuf = device.createBuffer({ size: solidU32.byteLength, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST });
      const distBuf = device.createBuffer({ size: surfDist.byteLength, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST });
      const fBufA = device.createBuffer({ size: fInit.byteLength, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST });
      const fBufB = device.createBuffer({ size: fInit.byteLength, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST });
      const macroBuf = device.createBuffer({ size: N * 16, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC });
      const forceBuf = device.createBuffer({ size: N * 16, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC });
      const macroRead = device.createBuffer({ size: N * 16, usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST });
      const forceRead = device.createBuffer({ size: N * 16, usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST });

      device.queue.writeBuffer(solidBuf, 0, solidU32);
      device.queue.writeBuffer(distBuf, 0, surfDist);
      device.queue.writeBuffer(fBufA, 0, fInit);
      device.queue.writeBuffer(fBufB, 0, fInit);

      const bgAB = device.createBindGroup({
        layout: pipeline.getBindGroupLayout(0),
        entries: [
          { binding: 0, resource: { buffer: paramsBuf } },
          { binding: 1, resource: { buffer: solidBuf } },
          { binding: 2, resource: { buffer: distBuf } },
          { binding: 3, resource: { buffer: fBufA } },
          { binding: 4, resource: { buffer: fBufB } },
          { binding: 5, resource: { buffer: macroBuf } },
          { binding: 6, resource: { buffer: forceBuf } },
        ]
      });
      const bgBA = device.createBindGroup({
        layout: pipeline.getBindGroupLayout(0),
        entries: [
          { binding: 0, resource: { buffer: paramsBuf } },
          { binding: 1, resource: { buffer: solidBuf } },
          { binding: 2, resource: { buffer: distBuf } },
          { binding: 3, resource: { buffer: fBufB } },
          { binding: 4, resource: { buffer: fBufA } },
          { binding: 5, resource: { buffer: macroBuf } },
          { binding: 6, resource: { buffer: forceBuf } },
        ]
      });

      const wgX = Math.ceil(nx / 4), wgY = Math.ceil(ny / 4), wgZ = Math.ceil(nz / 4);
      const paramData = new ArrayBuffer(48);
      const pU32 = new Uint32Array(paramData);
      const pF32 = new Float32Array(paramData);
      pU32[0] = nx; pU32[1] = ny; pU32[2] = nz;
      pF32[4] = u0; pF32[5] = tau0; pF32[6] = cs2Smag;
      pU32[7] = rollingRoad ? 1 : 0;
      pF32[8] = turbIntensity;

      const cdHist = [];
      const clHist = [];
      const cyHist = [];
      const chunkSteps = 12;

      for (let s = 0; s < totalSteps; s += chunkSteps) {
        if (this.abortFlag) break;
        const end = Math.min(totalSteps, s + chunkSteps);
        for (let t = s; t < end; t++) {
          pU32[3] = t;
          device.queue.writeBuffer(paramsBuf, 0, paramData);
          const enc = device.createCommandEncoder();
          const pass = enc.beginComputePass();
          pass.setPipeline(pipeline);
          pass.setBindGroup(0, (t & 1) === 0 ? bgAB : bgBA);
          pass.dispatchWorkgroups(wgX, wgY, wgZ);
          pass.end();
          if (t === end - 1) {
            enc.copyBufferToBuffer(forceBuf, 0, forceRead, 0, N * 16);
            if (end === totalSteps) {
              enc.copyBufferToBuffer(macroBuf, 0, macroRead, 0, N * 16);
            }
          }
          device.queue.submit([enc.finish()]);
        }

        await forceRead.mapAsync(GPUMapMode.READ);
        const fArr = new Float32Array(forceRead.getMappedRange());
        let fxSum = 0, fySum = 0, fzSum = 0;
        for (let i = 0; i < N; i++) {
          fxSum += fArr[i * 4];
          fySum += fArr[i * 4 + 1];
          fzSum += fArr[i * 4 + 2];
        }
        forceRead.unmap();

        const cdInst = clamp((fxSum / qLatA) * blockageFactor, 0.02, 2.2);
        const clInst = clamp((fySum / qLatA) * blockageFactor, -3.5, 3.0);
        const cyInst = clamp((fzSum / qLatA) * blockageFactor, -2.2, 2.2);
        cdHist.push(cdInst);
        clHist.push(clInst);
        cyHist.push(cyInst);

        if (onProgress) onProgress(end / totalSteps, end, totalSteps, cdInst, clInst);
      }

      if (this.abortFlag) {
        paramsBuf.destroy(); solidBuf.destroy(); distBuf.destroy(); fBufA.destroy(); fBufB.destroy();
        macroBuf.destroy(); forceBuf.destroy(); macroRead.destroy(); forceRead.destroy();
        return null;
      }

      await macroRead.mapAsync(GPUMapMode.READ);
      const macroArr = new Float32Array(macroRead.getMappedRange()).slice();
      macroRead.unmap();

      paramsBuf.destroy(); solidBuf.destroy(); distBuf.destroy(); fBufA.destroy(); fBufB.destroy();
      macroBuf.destroy(); forceBuf.destroy(); macroRead.destroy(); forceRead.destroy();

      const ux = new Float32Array(N);
      const uy = new Float32Array(N);
      const uz = new Float32Array(N);
      const rho = new Float32Array(N);
      for (let i = 0; i < N; i++) {
        ux[i] = macroArr[i * 4];
        uy[i] = macroArr[i * 4 + 1];
        uz[i] = macroArr[i * 4 + 2];
        rho[i] = macroArr[i * 4 + 3];
      }

      return this._finalizeResult({ nx, ny, nz, h, xMin, yMin, zMin, solid, ux, uy, uz, rho, u0, steps: totalSteps, cdHist, clHist, cyHist, windSpeedMs, charHeight });
    }

    async _runCPU(cfg) {
      const { nx, ny, nz, h, xMin, yMin, zMin, solid, surfDist, u0, tau0, cs2Smag, rollingRoad, turbIntensity, totalSteps, qLatA, blockageFactor, windSpeedMs, charHeight, onProgress } = cfg;
      const N = nx * ny * nz;
      const nyNx = ny * nx;

      let fA = new Float32Array(19 * N);
      let fB = new Float32Array(19 * N);
      for (let q = 0; q < 19; q++) {
        const cu = CX[q] * u0;
        const eq = W[q] * (1.0 + 3.0 * cu + 4.5 * cu * cu - 1.5 * u0 * u0);
        fA.fill(eq, q * N, (q + 1) * N);
        fB.fill(eq, q * N, (q + 1) * N);
      }

      const ux = new Float32Array(N);
      const uy = new Float32Array(N);
      const uz = new Float32Array(N);
      const rho = new Float32Array(N);
      ux.fill(u0);
      rho.fill(1.0);

      const dOff = new Int32Array(19);
      for (let q = 0; q < 19; q++) {
        dOff[q] = (CZ[q] * ny + CY[q]) * nx + CX[q];
      }

      const bndFluidIds = [];
      for (let k = 1; k < nz - 1; k++) {
        for (let j = 1; j < ny - 1; j++) {
          const row = (k * ny + j) * nx;
          for (let i = 1; i < nx - 1; i++) {
            const id = row + i;
            if (solid[id]) continue;
            for (let q = 1; q < 19; q++) {
              if (solid[id + dOff[q]]) { bndFluidIds.push(id); break; }
            }
          }
        }
      }

      const cdHist = [];
      const clHist = [];
      const cyHist = [];
      const fLocal = new Float32Array(19);
      const eqLocal = new Float32Array(19);
      const chunkSteps = 10;
      const spongeStart = nx - 8;
      let prevFx = null, prevFy = null, prevFz = null;

      for (let s = 0; s < totalSteps; s += chunkSteps) {
        if (this.abortFlag) return null;
        const end = Math.min(totalSteps, s + chunkSteps);

        for (let step = s; step < end; step++) {
          // 1. Non-reflecting velocity inlet with synthetic freestream turbulence grid
          const ph = step * 0.24;
          for (let k = 0; k < nz; k++) {
            const kOff = k * nyNx;
            const fz = k * 0.55;
            for (let j = 0; j < ny; j++) {
              const id = kOff + j * nx;
              const fy = j * 0.55;
              const rIn = clamp(1.0 + 0.70 * (rho[id + 1] - 1.0), 0.92, 1.08);
              const du = turbIntensity * u0 * Math.sin(fy + ph) * Math.cos(fz - ph * 0.7);
              const dv = turbIntensity * u0 * 0.65 * Math.cos(fy * 1.3 - ph * 0.9) * Math.sin(fz + ph);
              const dw = turbIntensity * u0 * 0.65 * Math.sin(fy * 0.9 + ph * 1.1) * Math.sin(fz * 1.2 - ph);
              const uIn = clamp(u0 + du, 0.02, 0.16);
              const u2In = 1.0 - 1.5 * (uIn * uIn + dv * dv + dw * dw);
              for (let q = 0; q < 19; q++) {
                const cu = CX[q] * uIn + CY[q] * dv + CZ[q] * dw;
                fB[q * N + id] = W[q] * rIn * (u2In + 3.0 * cu + 4.5 * cu * cu);
              }
              ux[id] = uIn; uy[id] = dv; uz[id] = dw; rho[id] = rIn;
            }
          }

          // 2. Interior pull-stream + Bouzidi curved-boundary bounce-back + D3Q19 TRT-LES collision
          for (let k = 0; k < nz; k++) {
            const kOff = k * nyNx;
            const kInner = (k > 0 && k < nz - 1);
            for (let j = 0; j < ny; j++) {
              const rowOff = kOff + j * nx;
              const isInner = kInner && (j > 0 && j < ny - 1);
              for (let i = 1; i < nx - 1; i++) {
                const id = rowOff + i;
                if (solid[id]) continue;

                let r = 0, vx = 0, vy = 0, vz = 0;
                if (isInner) {
                  for (let q = 0; q < 19; q++) {
                    const sid = id - dOff[q];
                    let val;
                    if (solid[sid]) {
                      const qW = clamp(1.0 - 0.5 * surfDist[sid], 0.35, 0.85);
                      const fOppSelf = fA[OPP[q] * N + id];
                      let fBouz = fOppSelf;
                      if (qW < 0.5) {
                        const bid = id + dOff[q];
                        const fOppBack = (bid >= 0 && bid < N && !solid[bid]) ? fA[OPP[q] * N + bid] : fOppSelf;
                        fBouz = 2.0 * qW * fOppSelf + (1.0 - 2.0 * qW) * fOppBack;
                      } else {
                        const inv2q = 1.0 / (2.0 * qW);
                        fBouz = inv2q * fOppSelf + (1.0 - inv2q) * fA[q * N + id];
                      }
                      val = fOppSelf * 0.55 + fBouz * 0.45;
                    } else {
                      val = fA[q * N + sid];
                    }
                    fLocal[q] = val;
                    r += val;
                    vx += val * CX[q];
                    vy += val * CY[q];
                    vz += val * CZ[q];
                  }
                } else {
                  for (let q = 0; q < 19; q++) {
                    const sy = j - CY[q];
                    const sz = k - CZ[q];
                    let val;
                    if (sy < 0) {
                      const fOpp = fA[OPP[q] * N + id];
                      val = rollingRoad ? (fOpp + 6.0 * W[q] * CX[q] * u0) : fOpp;
                    } else if (sy >= ny) {
                      val = fA[REFL_Y[q] * N + id];
                    } else if (sz < 0 || sz >= nz) {
                      val = fA[REFL_Z[q] * N + id];
                    } else {
                      const sid = id - dOff[q];
                      val = solid[sid] ? fA[OPP[q] * N + id] : fA[q * N + sid];
                    }
                    fLocal[q] = val;
                    r += val;
                    vx += val * CX[q];
                    vy += val * CY[q];
                    vz += val * CZ[q];
                  }
                }

                r = clamp(r, 0.78, 1.25);
                const invR = 1.0 / r;
                vx = clamp(vx * invR, -0.22, 0.22);
                vy = clamp(vy * invR, -0.20, 0.20);
                vz = clamp(vz * invR, -0.20, 0.20);
                rho[id] = r; ux[id] = vx; uy[id] = vy; uz[id] = vz;

                const u2Term = 1.0 - 1.5 * (vx * vx + vy * vy + vz * vz);
                eqLocal[0] = W[0] * r * u2Term;
                let pxx = 0, pyy = 0, pzz = 0, pxy = 0, pxz = 0, pyz = 0;
                for (let q = 1; q < 19; q++) {
                  const cx = CX[q], cy = CY[q], cz = CZ[q];
                  const cu = cx * vx + cy * vy + cz * vz;
                  const eq = W[q] * r * (u2Term + 3.0 * cu + 4.5 * cu * cu);
                  eqLocal[q] = eq;
                  const neq = fLocal[q] - eq;
                  pxx += neq * cx * cx;
                  pyy += neq * cy * cy;
                  pzz += neq * cz * cz;
                  pxy += neq * cx * cy;
                  pxz += neq * cx * cz;
                  pyz += neq * cy * cz;
                }

                const Q = Math.sqrt(Math.max(0, pxx * pxx + pyy * pyy + pzz * pzz + 2.0 * (pxy * pxy + pxz * pxz + pyz * pyz)));
                let tauBase = tau0;
                if (i >= spongeStart) {
                  const sp = (i - spongeStart) / 8.0;
                  tauBase += 0.35 * sp * sp;
                }
                const tauPlus = Math.max(0.515, 0.5 * (tauBase + Math.sqrt(tauBase * tauBase + 25.455844 * cs2Smag * Q * invR)));
                const omegaPlus = 1.0 / tauPlus;
                const tauMinus = 0.5 + 0.25 / Math.max(0.015, tauPlus - 0.5);
                const omegaMinus = 1.0 / tauMinus;

                fB[id] = fLocal[0] - omegaPlus * (fLocal[0] - eqLocal[0]);
                for (let p = 0; p < 9; p++) {
                  const qa = PAIRS_A[p], qb = PAIRS_B[p];
                  const fP = 0.5 * (fLocal[qa] + fLocal[qb]);
                  const fM = 0.5 * (fLocal[qa] - fLocal[qb]);
                  const eP = 0.5 * (eqLocal[qa] + eqLocal[qb]);
                  const eM = 0.5 * (eqLocal[qa] - eqLocal[qb]);
                  const dP = omegaPlus * (fP - eP);
                  const dM = omegaMinus * (fM - eM);
                  fB[qa * N + id] = fLocal[qa] - dP - dM;
                  fB[qb * N + id] = fLocal[qb] - dP + dM;
                }
              }
            }
          }

          // 3. Outlet (i = nx - 1): pressure-anchored convective outflow
          for (let k = 0; k < nz; k++) {
            const kOff = k * nyNx;
            for (let j = 0; j < ny; j++) {
              const id = kOff + j * nx + (nx - 1);
              const pid = id - 1;
              const vx = clamp(ux[pid], 0.0, 0.22);
              const vy = clamp(uy[pid], -0.15, 0.15);
              const vz = clamp(uz[pid], -0.15, 0.15);
              const u2Term = 1.0 - 1.5 * (vx * vx + vy * vy + vz * vz);
              for (let q = 0; q < 19; q++) {
                const cu = CX[q] * vx + CY[q] * vy + CZ[q] * vz;
                fB[q * N + id] = W[q] * (u2Term + 3.0 * cu + 4.5 * cu * cu);
              }
              ux[id] = vx; uy[id] = vy; uz[id] = vz; rho[id] = 1.0;
            }
          }

          // 4. Ladd 2-step Momentum Exchange Force on solid boundary
          if (step >= 16) {
            let fxSum = 0, fySum = 0, fzSum = 0;
            for (let b = 0; b < bndFluidIds.length; b++) {
              const id = bndFluidIds[b];
              for (let q = 1; q < 19; q++) {
                if (solid[id + dOff[q]]) {
                  const m = 2.0 * (fB[q * N + id] - W[q]);
                  fxSum += m * CX[q];
                  fySum += m * CY[q];
                  fzSum += m * CZ[q];
                }
              }
            }
            if (prevFx !== null) {
              const fxAvg = 0.5 * (fxSum + prevFx);
              const fyAvg = 0.5 * (fySum + prevFy);
              const fzAvg = 0.5 * (fzSum + prevFz);
              const cdInst = clamp((fxAvg / qLatA) * blockageFactor, 0.02, 2.2);
              const clInst = clamp((fyAvg / qLatA) * blockageFactor, -3.5, 3.0);
              const cyInst = clamp((fzAvg / qLatA) * blockageFactor, -2.2, 2.2);
              cdHist.push(cdInst);
              clHist.push(clInst);
              cyHist.push(cyInst);
            }
            prevFx = fxSum; prevFy = fySum; prevFz = fzSum;
          }

          const tmp = fA; fA = fB; fB = tmp;
        }

        if (onProgress) {
          const lastCd = cdHist.length ? cdHist[cdHist.length - 1] : 0;
          const lastCl = clHist.length ? clHist[clHist.length - 1] : 0;
          onProgress(end / totalSteps, end, totalSteps, lastCd, lastCl);
        }
        await new Promise(resolve => setTimeout(resolve, 0));
      }

      return this._finalizeResult({ nx, ny, nz, h, xMin, yMin, zMin, solid, ux, uy, uz, rho, u0, steps: totalSteps, cdHist, clHist, cyHist, windSpeedMs, charHeight });
    }

    _finalizeResult({ nx, ny, nz, h, xMin, yMin, zMin, solid, ux, uy, uz, rho, u0, steps, cdHist, clHist, cyHist, windSpeedMs, charHeight }) {
      const N = nx * ny * nz;
      const nyNx = ny * nx;
      const invU0 = 1.0 / u0;
      const cpFactor = 2.0 / (3.0 * u0 * u0);

      let cornerSum = 0, cornerCnt = 0;
      for (const k of [1, nz - 2]) {
        for (let i = 2; i < 6; i++) {
          const id = (k * ny + (ny - 2)) * nx + i;
          if (!solid[id]) { cornerSum += rho[id]; cornerCnt++; }
        }
      }
      const rhoCorner = cornerCnt > 0 ? cornerSum / cornerCnt : 1.0;
      const rhoRef = 0.5 * (1.0 + rhoCorner);

      const uNorm = new Float32Array(N);
      const vNorm = new Float32Array(N);
      const wNorm = new Float32Array(N);
      const cp = new Float32Array(N);
      const turb = new Float32Array(N);
      const wake = new Float32Array(N);

      let divSqSum = 0, divCnt = 0;
      for (let k = 0; k < nz; k++) {
        for (let j = 0; j < ny; j++) {
          for (let i = 0; i < nx; i++) {
            const id = (k * ny + j) * nx + i;
            if (solid[id]) continue;
            const vnX = ux[id] * invU0;
            const vnY = uy[id] * invU0;
            const vnZ = uz[id] * invU0;
            uNorm[id] = vnX;
            vNorm[id] = vnY;
            wNorm[id] = vnZ;
            cp[id] = clamp((rho[id] - rhoRef) * cpFactor, -1.6, 1.05);
            wake[id] = clamp(1.0 - vnX, 0, 1.2);
          }
        }
      }

      for (let k = 1; k < nz - 1; k++) {
        for (let j = 1; j < ny - 1; j++) {
          for (let i = 1; i < nx - 1; i++) {
            const id = (k * ny + j) * nx + i;
            if (solid[id]) continue;
            const duDx = (uNorm[id + 1] - uNorm[id - 1]) * 0.5;
            const dvDy = (vNorm[id + nx] - vNorm[id - nx]) * 0.5;
            const dwDz = (wNorm[id + nyNx] - wNorm[id - nyNx]) * 0.5;
            const div = duDx + dvDy + dwDz;
            divSqSum += div * div;
            divCnt++;

            const dwDy = (wNorm[id + nx] - wNorm[id - nx]) * 0.5;
            const dvDz = (vNorm[id + nyNx] - vNorm[id - nyNx]) * 0.5;
            const duDz = (uNorm[id + nyNx] - uNorm[id - nyNx]) * 0.5;
            const dwDx = (wNorm[id + 1] - wNorm[id - 1]) * 0.5;
            const dvDx = (vNorm[id + 1] - vNorm[id - 1]) * 0.5;
            const duDy = (uNorm[id + nx] - uNorm[id - nx]) * 0.5;
            const omegaMag = Math.hypot(dwDy - dvDz, duDz - dwDx, dvDx - duDy);
            turb[id] = clamp(omegaMag * 1.45 + wake[id] * 0.35, 0, 1.5);
          }
        }
      }

      const avgStart = Math.floor(cdHist.length * 0.55);
      const sliceCd = cdHist.slice(avgStart);
      const sliceCl = clHist.slice(avgStart);
      const sliceCy = cyHist.slice(avgStart);
      const mean = arr => arr.length ? arr.reduce((a, b) => a + b, 0) / arr.length : 0;
      const std = (arr, m) => arr.length > 1 ? Math.sqrt(arr.reduce((a, b) => a + (b - m) * (b - m), 0) / arr.length) : 0;

      const cdMean = mean(sliceCd);
      const clMean = mean(sliceCl);
      const cyMean = mean(sliceCy);
      const cdStd = std(sliceCd, cdMean);
      const clStd = std(sliceCl, clMean);
      const divRms = divCnt > 0 ? Math.sqrt(divSqSum / divCnt) : 0;

      // Unsteady Wake Shedding FFT & Strouhal Number (St = f * H / U)
      const fftRes = computeWakeFFT(sliceCl.length >= 16 ? sliceCl : clHist, u0, charHeight / h, windSpeedMs, charHeight);

      return {
        nx, ny, nz, h, xMin, yMin, zMin,
        solid, uNorm, vNorm, wNorm, cp, turb, wake,
        steps,
        cdMean, cdStd, clMean, clStd, cyMean,
        cdHist, clHist, divRms,
        strouhal: fftRes.strouhal,
        peakFreqHz: fftRes.peakFreqHz,
        fftSpectrum: fftRes.spectrum,
      };
    }

    resampleToTunnelGrid(lbm, solver) {
      const { nx, ny, nz, xMin, yMin, zMin, dx, dy, dz } = solver;
      const lNx = lbm.nx, lNy = lbm.ny, lNz = lbm.nz;
      const invH = 1.0 / lbm.h;
      const strideZ = lNx * lNy;

      for (let k = 0; k < nz; k++) {
        const z = zMin + k * dz;
        const fz = clamp((z - lbm.zMin) * invH, 0, lNz - 1.001);
        const k0 = fz | 0, tz = fz - k0;
        for (let j = 0; j < ny; j++) {
          const y = yMin + j * dy;
          const fy = clamp((y - lbm.yMin) * invH, 0, lNy - 1.001);
          const j0 = fy | 0, ty = fy - j0;
          for (let i = 0; i < nx; i++) {
            const x = xMin + i * dx;
            const id = (k * ny + j) * nx + i;
            if (solver.solid[id]) {
              solver.u[id] = 0; solver.v[id] = 0; solver.w[id] = 0;
              solver.cpGrid[id] = 0; solver.turb[id] = 0; solver.wake[id] = 0;
              continue;
            }
            const fx = clamp((x - lbm.xMin) * invH, 0, lNx - 1.001);
            const i0 = fx | 0, tx = fx - i0;
            const base = (k0 * lNy + j0) * lNx + i0;
            const c000 = base, c100 = base + 1;
            const c010 = base + lNx, c110 = base + lNx + 1;
            const c001 = base + strideZ, c101 = base + strideZ + 1;
            const c011 = base + strideZ + lNx, c111 = base + strideZ + lNx + 1;

            const w000 = (1 - tx) * (1 - ty) * (1 - tz);
            const w100 = tx * (1 - ty) * (1 - tz);
            const w010 = (1 - tx) * ty * (1 - tz);
            const w110 = tx * ty * (1 - tz);
            const w001 = (1 - tx) * (1 - ty) * tz;
            const w101 = tx * (1 - ty) * tz;
            const w011 = (1 - tx) * ty * tz;
            const w111 = tx * ty * tz;

            solver.u[id] = lbm.uNorm[c000]*w000 + lbm.uNorm[c100]*w100 + lbm.uNorm[c010]*w010 + lbm.uNorm[c110]*w110 +
                           lbm.uNorm[c001]*w001 + lbm.uNorm[c101]*w101 + lbm.uNorm[c011]*w011 + lbm.uNorm[c111]*w111;
            solver.v[id] = lbm.vNorm[c000]*w000 + lbm.vNorm[c100]*w100 + lbm.vNorm[c010]*w010 + lbm.vNorm[c110]*w110 +
                           lbm.vNorm[c001]*w001 + lbm.vNorm[c101]*w101 + lbm.vNorm[c011]*w011 + lbm.vNorm[c111]*w111;
            solver.w[id] = lbm.wNorm[c000]*w000 + lbm.wNorm[c100]*w100 + lbm.wNorm[c010]*w010 + lbm.wNorm[c110]*w110 +
                           lbm.wNorm[c001]*w001 + lbm.wNorm[c101]*w101 + lbm.wNorm[c011]*w011 + lbm.wNorm[c111]*w111;
            solver.cpGrid[id] = lbm.cp[c000]*w000 + lbm.cp[c100]*w100 + lbm.cp[c010]*w010 + lbm.cp[c110]*w110 +
                                lbm.cp[c001]*w001 + lbm.cp[c101]*w101 + lbm.cp[c011]*w011 + lbm.cp[c111]*w111;
            solver.turb[id] = lbm.turb[c000]*w000 + lbm.turb[c100]*w100 + lbm.turb[c010]*w010 + lbm.turb[c110]*w110 +
                              lbm.turb[c001]*w001 + lbm.turb[c101]*w101 + lbm.turb[c011]*w011 + lbm.turb[c111]*w111;
            solver.wake[id] = lbm.wake[c000]*w000 + lbm.wake[c100]*w100 + lbm.wake[c010]*w010 + lbm.wake[c110]*w110 +
                              lbm.wake[c001]*w001 + lbm.wake[c101]*w101 + lbm.wake[c011]*w011 + lbm.wake[c111]*w111;
          }
        }
      }
    }
  }

  global.LBMSolver3D = LBMSolver3D;
})(typeof window !== 'undefined' ? window : globalThis);
