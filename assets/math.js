// Pure math functions for perspective correction.

/**
 * @typedef {[number, number]} Point2D
 * @typedef {number[][]} Matrix3x3
 */

/**
 * Solve for Paint.NET RotateZoom correction parameters from distorted corners.
 * Uses homography decomposition for an initial estimate, then refines with
 * Nelder-Mead optimization to minimize axis-aligned rectangle error.
 * @param {number} W - Image width in pixels.
 * @param {number} H - Image height in pixels.
 * @param {Point2D[]} pts - Four corners [TL, TR, BR, BL] of the distorted painting.
 * @returns {{ roll: number, tiltDir: number, tiltAngle: number, correctedCorners: Point2D[] } | null}
 *   Correction values in degrees to enter into Paint.NET, or null if unsolvable.
 */
export function solveCorrection(W, H, pts) {
  const init = initialEstimate(W, H, pts);
  if (!init) return null;

  const objective = (params) => {
    const cc = pdnCorrectedCorners(W, H, params[0], params[1], params[2], pts);
    if (!cc) return 1e10;
    return axisAlignedRectError(cc);
  };

  const refined = nelderMead(
    objective,
    [init.roll, init.tiltDir, init.tiltAngle],
    { step: [2, 10, 2], maxIter: 500, tol: 1e-14 },
  );

  const rollDeg = normAngle(refined[0]);
  const tiltDirDeg = normAngle(refined[1]);
  const tiltAngleDeg = Math.abs(refined[2]);

  const cc = pdnCorrectedCorners(W, H, rollDeg, tiltDirDeg, tiltAngleDeg, pts);
  if (!cc) return null;

  return {
    roll: rollDeg,
    tiltDir: tiltDirDeg,
    tiltAngle: tiltAngleDeg,
    correctedCorners: cc,
  };
}

/**
 * Get an initial estimate of Paint.NET params by decomposing the homography
 * between the distorted corners and a centered axis-aligned rectangle.
 * @param {number} W
 * @param {number} H
 * @param {Point2D[]} pts
 * @returns {{ roll: number, tiltDir: number, tiltAngle: number } | null}
 */
function initialEstimate(W, H, pts) {
  const topW = dist(pts[0], pts[1]);
  const botW = dist(pts[3], pts[2]);
  const leftH = dist(pts[0], pts[3]);
  const rightH = dist(pts[1], pts[2]);
  const avgW = (topW + botW) / 2;
  const avgH = (leftH + rightH) / 2;

  const cx = (pts[0][0] + pts[1][0] + pts[2][0] + pts[3][0]) / 4;
  const cy = (pts[0][1] + pts[1][1] + pts[2][1] + pts[3][1]) / 4;

  const dst = [
    [cx - avgW / 2, cy - avgH / 2],
    [cx + avgW / 2, cy - avgH / 2],
    [cx + avgW / 2, cy + avgH / 2],
    [cx - avgW / 2, cy + avgH / 2],
  ];

  const srcC = pts.map((p) => [p[0] - W / 2, p[1] - H / 2]);
  const dstC = dst.map((p) => [p[0] - W / 2, p[1] - H / 2]);

  const Hmat = computeHomography(dstC, srcC);
  if (!Hmat) return null;

  const f = 0.5 * Math.sqrt(W * W + H * H);

  const M31 = Hmat[2][0] * f;
  const M32 = Hmat[2][1] * f;
  const tanRmag = Math.sqrt(M31 * M31 + M32 * M32);

  let rollDeg, tiltDirDeg, tiltAngleDeg;

  if (tanRmag < 1e-8) {
    rollDeg = normAngle((-Math.atan2(Hmat[0][1], Hmat[0][0]) * 180) / Math.PI);
    tiltDirDeg = 0;
    tiltAngleDeg = 0;
  } else {
    const rb = Math.atan2(-M32, -M31);
    const crb = Math.cos(rb),
      srb = Math.sin(rb);
    const tilt = Math.atan(tanRmag);
    const cr = Math.cos(tilt);
    const cr2 = cr * cr;
    const cra = (crb * Hmat[0][0] + srb * Hmat[0][1]) * cr2;
    const sra = -srb * Hmat[0][0] + crb * Hmat[0][1];
    const ra = Math.atan2(sra, cra);

    tiltDirDeg = normAngle((rb * 180) / Math.PI);
    tiltAngleDeg = Math.sin(tilt) * 90;
    rollDeg = normAngle((-(ra + rb) * 180) / Math.PI);
  }

  return { roll: rollDeg, tiltDir: tiltDirDeg, tiltAngle: tiltAngleDeg };
}

/**
 * Apply the inverse of Paint.NET's RotateZoom transform to distorted corners.
 * Builds the dst→src homography from Paint.NET's Transform coefficients
 * (OpenPDN v3.36.7), inverts it, and maps each corner to its corrected position.
 * @param {number} W
 * @param {number} H
 * @param {number} rollDeg
 * @param {number} tiltDirDeg
 * @param {number} tiltAngleDeg
 * @param {Point2D[]} pts
 * @returns {Point2D[] | null}
 */
function pdnCorrectedCorners(W, H, rollDeg, tiltDirDeg, tiltAngleDeg, pts) {
  const angle = (tiltDirDeg * Math.PI) / 180;
  const rb = angle;
  const ra = -angle - (rollDeg * Math.PI) / 180;
  const tiltClamped = Math.max(0, Math.min(89.9, Math.abs(tiltAngleDeg)));
  const tilt = Math.asin(tiltClamped / 90);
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
  if (!Hs2d) return null;

  return pts.map(([ox, oy]) => {
    const sx = ox - cx,
      sy = oy - cy;
    const dx = Hs2d[0][0] * sx + Hs2d[0][1] * sy + Hs2d[0][2];
    const dy = Hs2d[1][0] * sx + Hs2d[1][1] * sy + Hs2d[1][2];
    const dw = Hs2d[2][0] * sx + Hs2d[2][1] * sy + Hs2d[2][2];
    return [dx / dw + cx, dy / dw + cy];
  });
}

/**
 * Measure how far 4 corners are from forming an axis-aligned rectangle.
 * Returns sum of squared deviations: horizontal edges should have equal y,
 * vertical edges should have equal x. Provides 4 constraints for 3 DOF,
 * uniquely determining the correction.
 * @param {Point2D[]} cc - Four corners [TL, TR, BR, BL].
 * @returns {number} Error (0 = perfect axis-aligned rectangle).
 */
function axisAlignedRectError(cc) {
  const w = Math.abs(cc[1][0] - cc[0][0]) || 1;
  const h = Math.abs(cc[3][1] - cc[0][1]) || 1;
  const scale = Math.max(w, h);

  const topDy = (cc[1][1] - cc[0][1]) / scale;
  const botDy = (cc[2][1] - cc[3][1]) / scale;
  const leftDx = (cc[3][0] - cc[0][0]) / scale;
  const rightDx = (cc[2][0] - cc[1][0]) / scale;

  return topDy * topDy + botDy * botDy + leftDx * leftDx + rightDx * rightDx;
}

/**
 * Nelder-Mead simplex optimization.
 * @param {(x: number[]) => number} f - Objective function to minimize.
 * @param {number[]} x0 - Initial guess.
 * @param {{ step?: number[], maxIter?: number, tol?: number }} [options]
 * @returns {number[]} Parameters that minimize f.
 */
function nelderMead(f, x0, options = {}) {
  const n = x0.length;
  const maxIter = options.maxIter ?? 200;
  const tol = options.tol ?? 1e-10;
  const step = options.step ?? new Array(n).fill(1);

  const simplex = [{ x: [...x0], fx: f(x0) }];
  for (let i = 0; i < n; i++) {
    const xi = [...x0];
    xi[i] += step[i];
    simplex.push({ x: xi, fx: f(xi) });
  }

  for (let iter = 0; iter < maxIter; iter++) {
    simplex.sort((a, b) => a.fx - b.fx);
    if (simplex[n].fx - simplex[0].fx < tol) break;

    const c = new Array(n).fill(0);
    for (let i = 0; i < n; i++)
      for (let j = 0; j < n; j++) c[j] += simplex[i].x[j];
    for (let j = 0; j < n; j++) c[j] /= n;

    const worst = simplex[n];

    const xr = c.map((cj, j) => cj + (cj - worst.x[j]));
    const fr = f(xr);

    if (fr < simplex[0].fx) {
      const xe = c.map((cj, j) => cj + 2 * (xr[j] - cj));
      const fe = f(xe);
      simplex[n] = fe < fr ? { x: xe, fx: fe } : { x: xr, fx: fr };
    } else if (fr < simplex[n - 1].fx) {
      simplex[n] = { x: xr, fx: fr };
    } else {
      const xc = c.map((cj, j) => cj + 0.5 * (worst.x[j] - cj));
      const fc = f(xc);
      if (fc < worst.fx) {
        simplex[n] = { x: xc, fx: fc };
      } else {
        for (let i = 1; i <= n; i++) {
          const xs = simplex[0].x.map(
            (x0j, j) => x0j + 0.5 * (simplex[i].x[j] - x0j),
          );
          simplex[i] = { x: xs, fx: f(xs) };
        }
      }
    }
  }

  simplex.sort((a, b) => a.fx - b.fx);
  return simplex[0].x;
}

/**
 * Invert a 3×3 matrix.
 * @param {Matrix3x3} M
 * @returns {Matrix3x3 | null} Inverse, or null if singular.
 */
export function invert3x3(M) {
  const [a, b, c] = M[0],
    [d, e, ff] = M[1],
    [g, h, ii] = M[2];
  const det =
    a * (e * ii - ff * h) - b * (d * ii - ff * g) + c * (d * h - e * g);
  if (Math.abs(det) < 1e-20) return null;
  const inv = 1 / det;
  return [
    [(e * ii - ff * h) * inv, (c * h - b * ii) * inv, (b * ff - c * e) * inv],
    [(ff * g - d * ii) * inv, (a * ii - c * g) * inv, (c * d - a * ff) * inv],
    [(d * h - e * g) * inv, (b * g - a * h) * inv, (a * e - b * d) * inv],
  ];
}

/**
 * Normalize an angle to the range (-180, 180].
 * @param {number} deg
 * @returns {number}
 */
export function normAngle(deg) {
  while (deg > 180) deg -= 360;
  while (deg <= -180) deg += 360;
  return deg;
}

/**
 * Euclidean distance between two 2D points.
 * @param {Point2D} a
 * @param {Point2D} b
 * @returns {number}
 */
export function dist(a, b) {
  return Math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2);
}

/**
 * Compute a 3×3 homography mapping four src points to four dst points.
 * Solves the DLT (Direct Linear Transform) system.
 * @param {Point2D[]} src - Four source points.
 * @param {Point2D[]} dst - Four destination points.
 * @returns {Matrix3x3 | null}
 */
export function computeHomography(src, dst) {
  const A = [];
  for (let i = 0; i < 4; i++) {
    const [xs, ys] = src[i];
    const [xd, yd] = dst[i];
    A.push([-xs, -ys, -1, 0, 0, 0, xd * xs, xd * ys, xd]);
    A.push([0, 0, 0, -xs, -ys, -1, yd * xs, yd * ys, yd]);
  }

  const A8 = [];
  const b8 = [];
  for (let i = 0; i < 8; i++) {
    A8.push(A[i].slice(0, 8));
    b8.push(-A[i][8]);
  }

  const h8 = solveLinear8(A8, b8);
  if (!h8) return null;

  const h = [...h8, 1];
  return [
    [h[0], h[1], h[2]],
    [h[3], h[4], h[5]],
    [h[6], h[7], h[8]],
  ];
}

/**
 * Solve an 8×8 linear system Ax = b using Gaussian elimination with
 * partial pivoting.
 * @param {number[][]} A - 8×8 coefficient matrix.
 * @param {number[]} b - 8-element right-hand side.
 * @returns {number[] | null} Solution vector, or null if singular.
 */
export function solveLinear8(A, b) {
  const n = 8;
  const M = A.map((row, i) => [...row, b[i]]);

  for (let col = 0; col < n; col++) {
    let maxVal = Math.abs(M[col][col]);
    let maxRow = col;
    for (let row = col + 1; row < n; row++) {
      if (Math.abs(M[row][col]) > maxVal) {
        maxVal = Math.abs(M[row][col]);
        maxRow = row;
      }
    }
    if (maxVal < 1e-12) return null;

    [M[col], M[maxRow]] = [M[maxRow], M[col]];

    for (let row = col + 1; row < n; row++) {
      const factor = M[row][col] / M[col][col];
      for (let j = col; j <= n; j++) {
        M[row][j] -= factor * M[col][j];
      }
    }
  }

  const x = new Array(n);
  for (let row = n - 1; row >= 0; row--) {
    let sum = M[row][n];
    for (let col = row + 1; col < n; col++) {
      sum -= M[row][col] * x[col];
    }
    x[row] = sum / M[row][row];
  }

  return x;
}
