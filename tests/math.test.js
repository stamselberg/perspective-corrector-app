import { describe, it, expect } from 'vitest';
import { computeHomography, solveCorrection } from '../assets/math.js';

// ── Helpers ──

function vnorm(v) {
  const l = Math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
  return [v[0] / l, v[1] / l, v[2] / l];
}
function vdot(a, b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
function vsub(a, b) {
  return [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
}
function vscale(v, s) {
  return [v[0] * s, v[1] * s, v[2] * s];
}
function vcross(a, b) {
  return [
    a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2],
    a[0] * b[1] - a[1] * b[0],
  ];
}

function transpose(M) {
  return [
    [M[0][0], M[1][0], M[2][0]],
    [M[0][1], M[1][1], M[2][1]],
    [M[0][2], M[1][2], M[2][2]],
  ];
}

function cleanRotation(M) {
  let c0 = [M[0][0], M[1][0], M[2][0]];
  let c1 = [M[0][1], M[1][1], M[2][1]];
  let c2 = [M[0][2], M[1][2], M[2][2]];
  c0 = vnorm(c0);
  c1 = vsub(c1, vscale(c0, vdot(c1, c0)));
  c1 = vnorm(c1);
  c2 = vcross(c0, c1);
  const R = [
    [c0[0], c1[0], c2[0]],
    [c0[1], c1[1], c2[1]],
    [c0[2], c1[2], c2[2]],
  ];
  const det =
    c0[0] * (c1[1] * c2[2] - c1[2] * c2[1]) -
    c1[0] * (c0[1] * c2[2] - c0[2] * c2[1]) +
    c2[0] * (c0[1] * c1[2] - c0[2] * c1[1]);
  if (det < 0) {
    R[0][2] = -R[0][2];
    R[1][2] = -R[1][2];
    R[2][2] = -R[2][2];
  }
  return R;
}

function matMul(A, B) {
  const R = [
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
  ];
  for (let i = 0; i < 3; i++)
    for (let j = 0; j < 3; j++)
      for (let k = 0; k < 3; k++) R[i][j] += A[i][k] * B[k][j];
  return R;
}

function applyHomography(H, pt) {
  const x = H[0][0] * pt[0] + H[0][1] * pt[1] + H[0][2];
  const y = H[1][0] * pt[0] + H[1][1] * pt[1] + H[1][2];
  const w = H[2][0] * pt[0] + H[2][1] * pt[1] + H[2][2];
  return [x / w, y / w];
}

const W = 4000,
  H = 3000;
const rect = [
  [1000, 750],
  [3000, 750],
  [3000, 2250],
  [1000, 2250],
];

describe('cleanRotation', () => {
  it('produces orthogonal matrix with det=+1 from noisy input', () => {
    const M = [
      [1.01, 0.02, 0],
      [-0.01, 0.99, 0.01],
      [0, -0.01, 1.02],
    ];
    const R = cleanRotation(M);

    const RtR = matMul(transpose(R), R);
    for (let i = 0; i < 3; i++)
      for (let j = 0; j < 3; j++)
        expect(RtR[i][j]).toBeCloseTo(i === j ? 1 : 0, 8);

    const det =
      R[0][0] * (R[1][1] * R[2][2] - R[1][2] * R[2][1]) -
      R[0][1] * (R[1][0] * R[2][2] - R[1][2] * R[2][0]) +
      R[0][2] * (R[1][0] * R[2][1] - R[1][1] * R[2][0]);
    expect(det).toBeCloseTo(1, 8);
  });
});

describe('computeHomography', () => {
  it('maps src points to dst points', () => {
    const src = [
      [-200, -150],
      [200, -150],
      [200, 150],
      [-200, 150],
    ];
    const dst = [
      [-180, -140],
      [210, -160],
      [190, 160],
      [-210, 140],
    ];
    const H = computeHomography(src, dst);
    expect(H).not.toBeNull();

    for (let i = 0; i < 4; i++) {
      const mapped = applyHomography(H, src[i]);
      expect(mapped[0]).toBeCloseTo(dst[i][0], 4);
      expect(mapped[1]).toBeCloseTo(dst[i][1], 4);
    }
  });
});

describe('solveCorrection', () => {
  it('returns near-zero angles for a perfect rectangle', () => {
    const result = solveCorrection(W, H, rect);
    expect(result).not.toBeNull();
    expect(result.roll).toBeCloseTo(0, 1);
    expect(result.tiltAngle).toBeCloseTo(0, 1);
  });

  it('returns null for collinear points', () => {
    const pts = [
      [100, 100],
      [200, 200],
      [300, 300],
      [400, 400],
    ];
    expect(solveCorrection(W, H, pts)).toBeNull();
  });
});

describe('synthetic round-trip', () => {
  it('corrected corners form an axis-aligned rectangle', () => {
    const distorted = pdnSrcToDst(W, H, 3, 30, 8, rect, false);
    const result = solveCorrection(W, H, distorted);
    expect(result).not.toBeNull();

    const cc = result.correctedCorners;
    const scale =
      Math.max(Math.abs(cc[1][0] - cc[0][0]), Math.abs(cc[3][1] - cc[0][1])) ||
      1;
    expect(Math.abs(cc[1][1] - cc[0][1]) / scale).toBeLessThan(0.03);
    expect(Math.abs(cc[2][1] - cc[3][1]) / scale).toBeLessThan(0.03);
    expect(Math.abs(cc[3][0] - cc[0][0]) / scale).toBeLessThan(0.03);
    expect(Math.abs(cc[2][0] - cc[1][0]) / scale).toBeLessThan(0.03);
  });
});

// ── Paint.NET ground-truth tests ──
// W=800 H=600, original rectangle: TL=(228,170) BR=(706,445)
// How to add a case: apply RotateZoom in Paint.NET, measure distorted corners,
// run solveCorrection, enter result back into Paint.NET to verify it corrects.

describe('Paint.NET W800×H600 cases', () => {
  const caseW = 800,
    caseH = 600;

  it('case 1: pure roll=10 → correction roll≈-10', () => {
    const distorted = [
      [208, 202],
      [679, 119],
      [728, 389],
      [256, 473],
    ];
    const result = solveCorrection(caseW, caseH, distorted);
    expect(result).not.toBeNull();
    expect(result.roll).toBeCloseTo(-10, 0);
    expect(result.tiltAngle).toBeLessThan(2);
  });

  it('case 3: pure tiltAngle=5.67 → correction tiltAngle≈5.67', () => {
    const distorted = [
      [225, 167],
      [693, 175],
      [693, 440],
      [225, 449],
    ];
    const result = solveCorrection(caseW, caseH, distorted);
    expect(result).not.toBeNull();
    expect(Math.abs(result.roll)).toBeLessThan(1);
    expect(result.tiltAngle).toBeCloseTo(5.67, 0);
  });

  it('case 5: roll=-5 tiltAngle=3.45 → correction roll≈5 tiltAngle≈3.45', () => {
    const distorted = [
      [238, 154],
      [709, 199],
      [686, 467],
      [213, 432],
    ];
    const result = solveCorrection(caseW, caseH, distorted);
    expect(result).not.toBeNull();
    expect(result.roll).toBeCloseTo(5, 0);
    expect(result.tiltAngle).toBeCloseTo(3.45, 0);
  });

  it('case 6: tiltDir=-35 tiltAngle=3.74 → correction tiltAngle≈3.74', () => {
    const distorted = [
      [227, 170],
      [697, 174],
      [702, 443],
      [225, 447],
    ];
    const result = solveCorrection(caseW, caseH, distorted);
    expect(result).not.toBeNull();
    expect(Math.abs(result.roll)).toBeLessThan(1);
    expect(result.tiltAngle).toBeCloseTo(3.74, 0);
  });
});

// ── Paint.NET forward/inverse model (from OpenPDN v3.36.7 source) ──
// RotateZoom Transform: ZYZ decomposition with 1/cos²(r) pseudo-tilt.
// Maps DST → SRC. Focal length = 0.5 * sqrt(W² + H²).
// Tilt mapping: internal_tilt = asin(UI_tiltAmount / 90).

function pdnDstToSrc(W, H, rollDeg, tiltDirDeg, tiltAmountDeg, dstPt) {
  const angle = (tiltDirDeg * Math.PI) / 180;
  const rb = angle; // preRotateZ
  const ra = -angle - (rollDeg * Math.PI) / 180; // postRotateZ
  const tilt = Math.asin(tiltAmountDeg / 90);
  const r = -tilt;

  const crb = Math.cos(rb),
    srb = Math.sin(rb);
  const cr = Math.cos(r),
    sr = Math.sin(r);
  const cra = Math.cos(ra),
    sra = Math.sin(ra);

  const cx = W / 2,
    cy = H / 2;
  const divZ = 0.5 * Math.sqrt(W * W + H * H);

  const x = dstPt[0] - cx,
    y = dstPt[1] - cy;

  let sx = (x * crb + y * srb) / cr;
  let sy = -x * srb + y * crb;
  const sz = sx * sr;
  sx = sx / cr;

  const rx = sx * cra + sy * sra;
  const ry = -sx * sra + sy * cra;

  const div = divZ / (divZ + sz);
  return [rx * div + cx, ry * div + cy];
}

function invert3x3(M) {
  const [a, b, c] = M[0],
    [d, e, f] = M[1],
    [g, h, i] = M[2];
  const det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
  if (Math.abs(det) < 1e-20) return null;
  const inv = 1 / det;
  return [
    [(e * i - f * h) * inv, (c * h - b * i) * inv, (b * f - c * e) * inv],
    [(f * g - d * i) * inv, (a * i - c * g) * inv, (c * d - a * f) * inv],
    [(d * h - e * g) * inv, (b * g - a * h) * inv, (a * e - b * d) * inv],
  ];
}

function pdnSrcToDst(
  W,
  H,
  rollDeg,
  tiltDirDeg,
  tiltAmountDeg,
  srcCorners,
  round = true,
) {
  const angle = (tiltDirDeg * Math.PI) / 180;
  const rb = angle;
  const ra = -angle - (rollDeg * Math.PI) / 180;
  const tilt = Math.asin(tiltAmountDeg / 90);
  const r = -tilt;

  const crb = Math.cos(rb),
    srb = Math.sin(rb);
  const cr = Math.cos(r),
    sr = Math.sin(r);
  const cra = Math.cos(ra),
    sra = Math.sin(ra);

  const cx = W / 2,
    cy = H / 2;
  const divZ = 0.5 * Math.sqrt(W * W + H * H);
  const cr2 = cr * cr;

  const M11 = (crb * cra) / cr2 - srb * sra;
  const M12 = (srb * cra) / cr2 + crb * sra;
  const M21 = (-crb * sra) / cr2 - srb * cra;
  const M22 = (-srb * sra) / cr2 + crb * cra;
  const M31 = (crb * sr) / cr;
  const M32 = (srb * sr) / cr;

  const Hd2s = [
    [divZ * M11, divZ * M12, 0],
    [divZ * M21, divZ * M22, 0],
    [M31, M32, divZ],
  ];

  const Hs2d = invert3x3(Hd2s);

  return srcCorners.map(([ox, oy]) => {
    const sx = ox - cx,
      sy = oy - cy;
    const dx = Hs2d[0][0] * sx + Hs2d[0][1] * sy + Hs2d[0][2];
    const dy = Hs2d[1][0] * sx + Hs2d[1][1] * sy + Hs2d[1][2];
    const dw = Hs2d[2][0] * sx + Hs2d[2][1] * sy + Hs2d[2][2];
    const px = dx / dw + cx,
      py = dy / dw + cy;
    return round ? [Math.round(px), Math.round(py)] : [px, py];
  });
}

describe('Paint.NET W2000×H3000 ground truth', () => {
  // W=2000, H=3000
  // Original rectangle: TL=(358,334) TR=(1597,334) BR=(1597,2267) BL=(358,2267)
  // Applied: roll=-0.034, tiltDir=34.56, tiltAngle=1.23
  // Measured distorted: TL=(360,321) TR=(1604,337) BR=(1588,2264) BL=(353,2264)
  // User-verified correction: roll≈0.29, tiltDir≈-150.24, tiltAngle≈1.24

  const gtW = 2000,
    gtH = 3000;
  const original = [
    [358, 334],
    [1597, 334],
    [1597, 2267],
    [358, 2267],
  ];
  const pdnRoll = -0.034,
    pdnTiltDir = 34.56,
    pdnTiltAngle = 1.23;
  const distorted = [
    [360, 321],
    [1604, 337],
    [1588, 2264],
    [353, 2264],
  ];

  it('forward model (src→dst) matches Paint.NET within ±8px', () => {
    const computed = pdnSrcToDst(
      gtW,
      gtH,
      pdnRoll,
      pdnTiltDir,
      pdnTiltAngle,
      original,
    );
    for (let i = 0; i < 4; i++) {
      expect(Math.abs(computed[i][0] - distorted[i][0])).toBeLessThanOrEqual(8);
      expect(Math.abs(computed[i][1] - distorted[i][1])).toBeLessThanOrEqual(8);
    }
  });

  it('inverse model (dst→src) recovers original within ±8px', () => {
    for (let i = 0; i < 4; i++) {
      const src = pdnDstToSrc(
        gtW,
        gtH,
        pdnRoll,
        pdnTiltDir,
        pdnTiltAngle,
        distorted[i],
      );
      expect(Math.abs(src[0] - original[i][0])).toBeLessThan(8);
      expect(Math.abs(src[1] - original[i][1])).toBeLessThan(8);
    }
  });

  it('solveCorrection outputs user-verified correction values', () => {
    const result = solveCorrection(gtW, gtH, distorted);
    expect(result).not.toBeNull();
    expect(result.roll).toBeCloseTo(0.29, 0);
    expect(result.tiltDir).toBeCloseTo(-150.24, 0);
    expect(result.tiltAngle).toBeCloseTo(1.24, 0);
  });
});
