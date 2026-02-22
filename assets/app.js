import { solveCorrection } from './math.js';

/** @type {[string, string][]} Element IDs for [x, y] inputs per corner. */
const cornerIds = [
  ['tlx', 'tly'],
  ['trx', 'try2'],
  ['brx', 'bry'],
  ['blx', 'bly'],
];

/** Read inputs, run the solver, and display results or an error. */
function compute() {
  const errEl = document.getElementById('errorMsg');
  const resEl = document.getElementById('results');
  errEl.classList.remove('visible');
  resEl.classList.remove('visible');

  const W = parseFloat(document.getElementById('imgW').value);
  const H = parseFloat(document.getElementById('imgH').value);
  if (!W || !H || W <= 0 || H <= 0) {
    showError('Please enter valid image dimensions.');
    return;
  }

  const pts = [];
  for (let i = 0; i < 4; i++) {
    const x = parseFloat(document.getElementById(cornerIds[i][0]).value);
    const y = parseFloat(document.getElementById(cornerIds[i][1]).value);
    if (isNaN(x) || isNaN(y)) {
      showError(`Corner ${i + 1} has invalid coordinates.`);
      return;
    }
    pts.push([x, y]);
  }

  const result = solveCorrection(W, H, pts);
  if (!result) {
    showError(
      'Could not compute homography. Check that the points form a valid quadrilateral.',
    );
    return;
  }

  document.getElementById('resRoll').textContent =
    result.roll.toFixed(2) + '\u00B0';
  document.getElementById('resDir').textContent =
    result.tiltDir.toFixed(2) + '\u00B0';
  document.getElementById('resTilt').textContent =
    result.tiltAngle.toFixed(2) + '\u00B0';

  const cornerLabels = ['resTL', 'resTR', 'resBR', 'resBL'];
  for (let i = 0; i < 4; i++) {
    const x = Math.round(result.correctedCorners[i][0] * 10) / 10;
    const y = Math.round(result.correctedCorners[i][1] * 10) / 10;
    document.getElementById(cornerLabels[i]).textContent = x + ', ' + y;
  }

  resEl.classList.add('visible');
}

/**
 * Display an error message to the user.
 * @param {string} msg
 */
function showError(msg) {
  const el = document.getElementById('errorMsg');
  el.textContent = msg;
  el.classList.add('visible');
}

document.getElementById('computeBtn').addEventListener('click', compute);
