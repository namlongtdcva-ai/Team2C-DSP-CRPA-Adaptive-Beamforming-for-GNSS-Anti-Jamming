const kindEl = document.getElementById("jammerKind");
const jnrSlider = document.getElementById("jnrSlider");
const aoaSlider = document.getElementById("aoaSlider");
const bwSlider = document.getElementById("bwSlider");
const mismatchToggle = document.getElementById("mismatchToggle");

const jnrVal = document.getElementById("jnrVal");
const aoaVal = document.getElementById("aoaVal");
const bwVal = document.getElementById("bwVal");
const bwLabel = document.getElementById("bwLabel");
const resultBox = document.getElementById("resultBox");

const ANT_ANGLES_DEG = [90, 0, 270, 180];
const R_OVER_LAMBDA = 1 / (2 * Math.SQRT2);
const FS_HZ = 1e6;
const NUM_SAMPLES_K = 1024;
const NOISE_VAR = 1.0;
const CHIRP_CENTER_KHZ = 100;

function setJammerOption(targetPrefix) {
  if (!kindEl) return;
  const match = Array.from(kindEl.options).find((o) =>
    o.value.toLowerCase().includes(targetPrefix.toLowerCase())
  );
  if (match) kindEl.value = match.value;
}

function isCwKind(kind) {
  return kind.startsWith("CW");
}

function syncLabels() {
  const kind = kindEl ? kindEl.value : "CW (+100 kHz)";
  if (jnrVal && jnrSlider) jnrVal.textContent = `${jnrSlider.value} dB`;
  if (aoaVal && aoaSlider) aoaVal.textContent = `${Number(aoaSlider.value).toFixed(1)}°`;
  if (bwVal && bwSlider) bwVal.textContent = `${bwSlider.value} kHz`;
  if (bwLabel) {
    bwLabel.innerHTML = isCwKind(kind)
      ? "Tần số CW (f<sub>J</sub>)"
      : "Băng thông Chirp (B)";
  }
}

kindEl?.addEventListener("change", syncLabels);
jnrSlider?.addEventListener("input", syncLabels);
aoaSlider?.addEventListener("input", syncLabels);
bwSlider?.addEventListener("input", syncLabels);

const cAdd = (a, b) => ({ re: a.re + b.re, im: a.im + b.im });
const cSub = (a, b) => ({ re: a.re - b.re, im: a.im - b.im });
const cMul = (a, b) => ({
  re: a.re * b.re - a.im * b.im,
  im: a.re * b.im + a.im * b.re
});
const cConj = (a) => ({ re: a.re, im: -a.im });
const cScale = (a, s) => ({ re: a.re * s, im: a.im * s });
const cAbs2 = (a) => a.re * a.re + a.im * a.im;
const cAbs = (a) => Math.hypot(a.re, a.im);

function cDiv(x, y) {
  const d = cAbs2(y) || 1e-30;
  return {
    re: (x.re * y.re + x.im * y.im) / d,
    im: (x.im * y.re - x.re * y.im) / d
  };
}

function cDotConj(u, v) {
  let acc = { re: 0, im: 0 };
  for (let i = 0; i < u.length; i++) {
    acc = cAdd(acc, cMul(cConj(u[i]), v[i]));
  }
  return acc;
}

function vecNorm(v) {
  return Math.sqrt(v.reduce((sum, x) => sum + cAbs2(x), 0));
}

function normalizeVec(v) {
  const n = vecNorm(v) || 1;
  return v.map((x) => cScale(x, 1 / n));
}

function steeringVectorUCA4(thetaDeg) {
  const deg2rad = Math.PI / 180;
  return ANT_ANGLES_DEG.map((phiDeg) => {
    const phase = -2 * Math.PI * R_OVER_LAMBDA * Math.cos((thetaDeg - phiDeg) * deg2rad);
    return { re: Math.cos(phase), im: Math.sin(phase) };
  });
}

function solve4x4(A, b) {
  const n = 4;
  const aug = A.map((row, i) => [
    ...row.map((c) => ({ re: c.re, im: c.im })),
    { re: b[i].re, im: b[i].im }
  ]);

  for (let col = 0; col < n; col++) {
    let piv = col;
    let best = cAbs2(aug[col][col]);
    for (let r = col + 1; r < n; r++) {
      const m = cAbs2(aug[r][col]);
      if (m > best) {
        best = m;
        piv = r;
      }
    }
    if (piv !== col) {
      [aug[col], aug[piv]] = [aug[piv], aug[col]];
    }
    let diag = aug[col][col];
    if (cAbs2(diag) < 1e-24) {
      diag = { re: 1e-12, im: 0 };
    }
    for (let j = col; j <= n; j++) aug[col][j] = cDiv(aug[col][j], diag);

    for (let r = 0; r < n; r++) {
      if (r === col) continue;
      const factor = aug[r][col];
      for (let j = col; j <= n; j++) {
        aug[r][j] = cSub(aug[r][j], cMul(factor, aug[col][j]));
      }
    }
  }
  return aug.map((row) => row[n]);
}

function boxMullerNormal() {
  let u1 = 0;
  let u2 = 0;
  while (u1 === 0) u1 = Math.random();
  while (u2 === 0) u2 = Math.random();
  return Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
}

function getNyquistStatus(kind, bwKhz) {
  if (isCwKind(kind)) {
    const valid = bwKhz >= -500 && bwKhz < 500;
    return {
      inNyquist: valid,
      sweepRangeKhz: null,
      text: valid
        ? "Hợp lệ trong dải Nyquist [-500, 500) kHz"
        : `Cảnh báo: Tần số CW (${bwKhz} kHz) vượt dải Nyquist [-500, 500) kHz`
    };
  }

  const fLow = CHIRP_CENTER_KHZ - bwKhz / 2;
  const fHigh = CHIRP_CENTER_KHZ + bwKhz / 2;

  if (bwKhz <= 0) {
    return {
      inNyquist: false,
      sweepRangeKhz: null,
      text: `Cảnh báo: Băng thông Chirp (${bwKhz} kHz) phải > 0 kHz (mô phỏng đang kẹp về 20 kHz)`
    };
  }
  if (bwKhz >= 500) {
    return {
      inNyquist: false,
      sweepRangeKhz: [fLow, fHigh],
      text: `Cảnh báo: B = ${bwKhz} kHz vượt ngưỡng 500 kHz (dải quét quanh 100 kHz: [${fLow}, ${fHigh}] kHz)`
    };
  }
  if (fLow < -500 || fHigh >= 500) {
    return {
      inNyquist: false,
      sweepRangeKhz: [fLow, fHigh],
      text: `Cảnh báo: Dải quét [${fLow}, ${fHigh}] kHz vượt Nyquist [-500, 500) kHz`
    };
  }
  return {
    inNyquist: true,
    sweepRangeKhz: [fLow, fHigh],
    text: `Hợp lệ trong dải Nyquist [-500, 500) kHz (dải quét: [${fLow}, ${fHigh}] kHz)`
  };
}

function generateSnapshotMatrix(thetaJDeg, jnrDb, bwKhz, kind, withMismatch) {
  const pJ = Math.pow(10, jnrDb / 10);
  const ampJ = Math.sqrt(pJ);
  const aIdeal = steeringVectorUCA4(thetaJDeg);

  const aTrue = aIdeal.map((val) => {
    if (!withMismatch) return val;
    const gainErrDb = boxMullerNormal() * 0.5;
    const phaseErrRad = (boxMullerNormal() * 5 * Math.PI) / 180;
    const g = Math.pow(10, gainErrDb / 20);
    return cMul(val, { re: g * Math.cos(phaseErrRad), im: g * Math.sin(phaseErrRad) });
  });

  const X = Array.from({ length: 4 }, () => new Array(NUM_SAMPLES_K));
  const f0 = CHIRP_CENTER_KHZ * 1e3;
  const bwHz = Math.max(20e3, Math.abs(bwKhz) * 1e3);
  const sweepPeriod = 0.5e-3;
  const phi0 = 0.35;
  const noiseScale = Math.sqrt(NOISE_VAR / 2);
  const invSqrt2 = 1 / Math.SQRT2;

  for (let n = 0; n < NUM_SAMPLES_K; n++) {
    const t = n / FS_HZ;
    let sJ;

    if (isCwKind(kind)) {
      const freq = bwKhz * 1e3;
      const ph = 2 * Math.PI * freq * t + phi0;
      sJ = cScale({ re: Math.cos(ph), im: Math.sin(ph) }, ampJ);
    } else if (kind.startsWith("Chirp")) {
      const tMod = t % sweepPeriod;
      const kRate = bwHz / sweepPeriod;
      const ph = 2 * Math.PI * ((f0 - 0.5 * bwHz) * tMod + 0.5 * kRate * tMod * tMod) + phi0;
      sJ = cScale({ re: Math.cos(ph), im: Math.sin(ph) }, ampJ);
    } else {
      const phCw = 2 * Math.PI * f0 * t + phi0;
      const tMod = t % sweepPeriod;
      const kRate = bwHz / sweepPeriod;
      const phChirp = 2 * Math.PI * ((f0 - 0.5 * bwHz) * tMod + 0.5 * kRate * tMod * tMod) + 1.1;
      sJ = cScale(
        {
          re: (Math.cos(phCw) + Math.cos(phChirp)) * invSqrt2,
          im: (Math.sin(phCw) + Math.sin(phChirp)) * invSqrt2
        },
        ampJ
      );
    }

    for (let m = 0; m < 4; m++) {
      const nSample = {
        re: boxMullerNormal() * noiseScale,
        im: boxMullerNormal() * noiseScale
      };
      X[m][n] = cAdd(cMul(aTrue[m], sJ), nSample);
    }
  }

  return { X, aTrue, aIdeal };
}

function computeCovarianceMatrix(X) {
  const M = X.length;
  const K = X[0].length;
  const R = Array.from({ length: M }, () =>
    Array.from({ length: M }, () => ({ re: 0, im: 0 }))
  );

  for (let i = 0; i < M; i++) {
    for (let j = i; j < M; j++) {
      let acc = { re: 0, im: 0 };
      for (let n = 0; n < K; n++) {
        acc = cAdd(acc, cMul(X[i][n], cConj(X[j][n])));
      }
      const val = cScale(acc, 1 / K);
      if (i === j) {
        R[i][i] = { re: val.re, im: 0 };
      } else {
        R[i][j] = val;
        R[j][i] = cConj(val);
      }
    }
  }
  return R;
}

function quadFormReal(R, thetaDeg) {
  const a = steeringVectorUCA4(thetaDeg);
  const Ra = Array.from({ length: 4 }, (_, i) => {
    let acc = { re: 0, im: 0 };
    for (let j = 0; j < 4; j++) acc = cAdd(acc, cMul(R[i][j], a[j]));
    return acc;
  });
  return cDotConj(a, Ra).re;
}

function brentMaximize(fn, centerDeg, halfSpanDeg = 0.5, tolDeg = 1e-7, maxIter = 60) {
  let a = centerDeg - halfSpanDeg;
  let b = centerDeg + halfSpanDeg;
  const phi = 0.3819660112501051;

  let x = a + phi * (b - a);
  let w = x;
  let v = x;
  let fx = fn(x);
  let fw = fx;
  let fv = fx;
  let d = 0;
  let e = 0;

  for (let iter = 0; iter < maxIter; iter++) {
    const m = 0.5 * (a + b);
    const tol1 = tolDeg * Math.abs(x) + 1e-11;
    const tol2 = 2 * tol1;
    if (Math.abs(x - m) <= tol2 - 0.5 * (b - a)) break;

    let useGolden = true;
    if (Math.abs(e) > tol1) {
      const r = (x - w) * (fx - fv);
      let q = (x - v) * (fx - fw);
      let p = (x - v) * q - (x - w) * r;
      q = 2 * (q - r);
      if (q > 0) p = -p;
      q = Math.abs(q);
      const etemp = e;
      e = d;
      if (Math.abs(p) < Math.abs(0.5 * q * etemp) && p > q * (a - x) && p < q * (b - x)) {
        d = p / q;
        const u = x + d;
        if (u - a < tol2 || b - u < tol2) d = x < m ? tol1 : -tol1;
        useGolden = false;
      }
    }

    if (useGolden) {
      e = x >= m ? a - x : b - x;
      d = phi * e;
    }

    const u = Math.abs(d) >= tol1 ? x + d : x + (d >= 0 ? tol1 : -tol1);
    const fu = fn(u);

    if (fu >= fx) {
      if (u >= x) a = x;
      else b = x;
      v = w;
      fv = fw;
      w = x;
      fw = fx;
      x = u;
      fx = fu;
    } else {
      if (u < x) a = u;
      else b = u;
      if (fu >= fw || w === x) {
        v = w;
        fv = fw;
        w = u;
        fw = fu;
      } else if (fu >= fv || v === x || v === w) {
        v = u;
        fv = fu;
      }
    }
  }

  return ((x % 360) + 360) % 360;
}

function estimateJammerAoA(R) {
  let bestTheta0 = 0;
  let bestP = -Infinity;

  for (let idx = 0; idx < 720; idx++) {
    const deg = idx * 0.5;
    const p = quadFormReal(R, deg);
    if (p > bestP) {
      bestP = p;
      bestTheta0 = deg;
    }
  }

  const thetaEst = brentMaximize((d) => quadFormReal(R, d), bestTheta0, 0.5, 1e-7, 60);
  return { thetaEst, peakPower: bestP };
}

function eigHermitian4x4(H) {
  const n = 4;
  const A = H.map((row) => row.map((c) => ({ re: c.re, im: c.im })));
  const V = Array.from({ length: n }, (_, i) =>
    Array.from({ length: n }, (_, j) => ({ re: i === j ? 1 : 0, im: 0 }))
  );

  for (let sweep = 0; sweep < 60; sweep++) {
    let maxOff = 0;
    let maxDiag = 1;
    for (let i = 0; i < n; i++) {
      maxDiag = Math.max(maxDiag, Math.abs(A[i][i].re));
    }

    for (let p = 0; p < n; p++) {
      for (let q = p + 1; q < n; q++) {
        const apqAbs = cAbs(A[p][q]);
        if (apqAbs > maxOff) maxOff = apqAbs;

        const app = A[p][p].re;
        const aqq = A[q][q].re;
        if (apqAbs < 1e-13 * Math.max(1, Math.abs(app), Math.abs(aqq))) continue;

        const tau = (aqq - app) / (2 * apqAbs);
        const t =
          tau >= 0
            ? 1 / (tau + Math.sqrt(1 + tau * tau))
            : -1 / (-tau + Math.sqrt(1 + tau * tau));
        const c = 1 / Math.sqrt(1 + t * t);
        const s = t * c;

        const phaseUnit = { re: A[p][q].re / apqAbs, im: A[p][q].im / apqAbs };
        const phaseUnitConj = cConj(phaseUnit);

        for (let r = 0; r < n; r++) {
          if (r !== p && r !== q) {
            const arp = A[r][p];
            const arq = A[r][q];
            const newRp = cSub(cScale(arp, c), cMul(cScale(arq, s), phaseUnitConj));
            const newRq = cAdd(cScale(arq, c), cMul(cScale(arp, s), phaseUnit));
            A[r][p] = newRp;
            A[p][r] = cConj(newRp);
            A[r][q] = newRq;
            A[q][r] = cConj(newRq);
          }
        }

        A[p][p] = { re: app - t * apqAbs, im: 0 };
        A[q][q] = { re: aqq + t * apqAbs, im: 0 };
        A[p][q] = { re: 0, im: 0 };
        A[q][p] = { re: 0, im: 0 };

        for (let r = 0; r < n; r++) {
          const vrp = V[r][p];
          const vrq = V[r][q];
          V[r][p] = cSub(cScale(vrp, c), cMul(cScale(vrq, s), phaseUnitConj));
          V[r][q] = cAdd(cScale(vrq, c), cMul(cScale(vrp, s), phaseUnit));
        }
      }
    }

    if (maxOff < 1e-13 * maxDiag) break;
  }

  const pairs = Array.from({ length: n }, (_, k) => ({
    val: A[k][k].re,
    vec: normalizeVec(V.map((row) => row[k]))
  }));
  pairs.sort((a, b) => b.val - a.val);
  return pairs;
}

function projectNullWithFallback(vVec) {
  const s0 = steeringVectorUCA4(0);
  const normS0 = vecNorm(s0);
  const vNorm2 = Math.max(1e-15, vVec.reduce((acc, x) => acc + cAbs2(x), 0));

  const buildW = (refVec) => {
    const projCoeff = cDiv(cDotConj(vVec, refVec), { re: vNorm2, im: 0 });
    return refVec.map((x, i) => cSub(x, cMul(vVec[i], projCoeff)));
  };

  let w = buildW(s0);
  let usedRefDeg = 0;

  if (vecNorm(w) < 0.1 * normS0) {
    let bestNorm = -1;
    for (let k = 0; k < 24; k++) {
      const candDeg = k * 15;
      const candW = buildW(steeringVectorUCA4(candDeg));
      const nW = vecNorm(candW);
      if (nW > bestNorm) {
        bestNorm = nW;
        w = candW;
        usedRefDeg = candDeg;
      }
    }
  }

  return { w: normalizeVec(w), usedRefDeg };
}

function runSimulation(aoaDeg, jnrDb, bwKhz, kind, withMismatch) {
  const { X, aTrue } = generateSnapshotMatrix(aoaDeg, jnrDb, bwKhz, kind, withMismatch);
  const R = computeCovarianceMatrix(X);
  const { thetaEst } = estimateJammerAoA(R);
  const aEst = steeringVectorUCA4(thetaEst);

  const eigPairs = eigHermitian4x4(R);
  const lambda1 = Math.max(eigPairs[0].val, NOISE_VAR + 1e-6);
  const u1 = eigPairs[0].vec;
  const sigmaEst2 = Math.max(1e-6, (eigPairs[1].val + eigPairs[2].val + eigPairs[3].val) / 3);

  const alignMag2 = cAbs2(cDotConj(aEst, u1));
  const dev = Math.max(0, 1 - alignMag2 / 4);
  const devNoise = ((4 - 1) * sigmaEst2) / (NUM_SAMPLES_K * Math.max(1e-6, lambda1 - sigmaEst2));
  const useFallback = dev > 10 * devNoise;

  const targetVec = useFallback ? u1 : aEst;
  const { w: wMnp, usedRefDeg } = projectNullWithFallback(targetVec);

  const s0 = steeringVectorUCA4(0);
  const wPi = normalizeVec(solve4x4(R, s0));

  const pJ = Math.pow(10, jnrDb / 10);
  const respMnp = cAbs(cDotConj(wMnp, aTrue));
  const respPi = cAbs(cDotConj(wPi, aTrue));

  const pJammerOutMnp = pJ * respMnp * respMnp;
  const pJammerOutPi = pJ * respPi * respPi;

  const outInrDbMnp = 10 * Math.log10(Math.max(1e-15, pJammerOutMnp / NOISE_VAR));
  const outInrDbPi = 10 * Math.log10(Math.max(1e-15, pJammerOutPi / NOISE_VAR));

  const suppressionDbMnp = jnrDb - outInrDbMnp;
  const suppressionDbPi = jnrDb - outInrDbPi;
  const nyquist = getNyquistStatus(kind, bwKhz);

  return {
    thetaEst,
    lambda1,
    sigmaEst2,
    dev,
    devNoise,
    useFallback,
    usedRefDeg,
    wMnp,
    wPi,
    s0,
    pNoiseIn: NOISE_VAR,
    pJammerIn: pJ,
    pJammerOutMnp,
    pJammerOutPi,
    outInrDbMnp,
    outInrDbPi,
    suppressionDbMnp,
    suppressionDbPi,
    nyquist
  };
}

function drawResultChart(aoaDeg, bwKhz, kind, data) {
  const canvas = document.getElementById("resultCanvas");
  if (!canvas) return;
  const ctx = canvas.getContext("2d");
  const w = canvas.width;
  const h = canvas.height;

  ctx.clearRect(0, 0, w, h);

  const x0 = 56;
  const y0 = 30;
  const plotW = w - x0 - 20;
  const plotH = h - y0 - 40;
  const minDb = -120;
  const maxDb = 0;

  ctx.strokeStyle = "#1e293b";
  ctx.lineWidth = 1;
  ctx.font = "10px sans-serif";
  for (let db = minDb; db <= maxDb; db += 20) {
    const py = y0 + ((maxDb - db) / (maxDb - minDb)) * plotH;
    ctx.beginPath();
    ctx.moveTo(x0, py);
    ctx.lineTo(x0 + plotW, py);
    ctx.stroke();

    ctx.fillStyle = "#94a3b8";
    ctx.textAlign = "right";
    ctx.fillText(`${db}`, x0 - 8, py + 3);
  }

  for (let deg = 0; deg <= 360; deg += 45) {
    const px = x0 + (deg / 360) * plotW;
    ctx.beginPath();
    ctx.moveTo(px, y0);
    ctx.lineTo(px, y0 + plotH);
    ctx.stroke();

    ctx.fillStyle = "#94a3b8";
    ctx.textAlign = "center";
    ctx.fillText(`${deg}°`, px, y0 + plotH + 15);
  }

  ctx.fillStyle = "#cbd5e1";
  ctx.textAlign = "center";
  ctx.fillText("Góc phương vị θ (°)", x0 + plotW / 2, h - 7);

  ctx.save();
  ctx.translate(15, y0 + plotH / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.textAlign = "center";
  ctx.fillText("Đáp ứng chuẩn hóa (dB)", 0, 0);
  ctx.restore();

  ctx.strokeStyle = "#475569";
  ctx.strokeRect(x0, y0, plotW, plotH);

  const thetaJ = ((aoaDeg % 360) + 360) % 360;
  const rawGainDb = (wVec, deg) => {
    const a = steeringVectorUCA4(deg);
    const val = cDotConj(wVec, a);
    const mag = Math.max(1e-12, cAbs(val));
    return 20 * Math.log10(mag);
  };

  let peakBefore = -Infinity;
  let peakPi = -Infinity;
  let peakMnp = -Infinity;
  for (let step = 0; step <= 720; step++) {
    const d = step * 0.5;
    peakBefore = Math.max(peakBefore, rawGainDb(data.s0, d));
    peakPi = Math.max(peakPi, rawGainDb(data.wPi, d));
    peakMnp = Math.max(peakMnp, rawGainDb(data.wMnp, d));
  }

  const plotCurve = (fnNormDb, color, dash) => {
    ctx.save();
    ctx.strokeStyle = color;
    ctx.lineWidth = 1.9;
    ctx.setLineDash(dash);
    ctx.beginPath();
    for (let step = 0; step <= 720; step++) {
      const deg = step * 0.5;
      const valDb = Math.max(minDb, Math.min(maxDb, fnNormDb(deg)));
      const px = x0 + (deg / 360) * plotW;
      const py = y0 + ((maxDb - valDb) / (maxDb - minDb)) * plotH;
      if (step === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    }
    ctx.stroke();
    ctx.restore();
  };

  plotCurve((d) => rawGainDb(data.s0, d) - peakBefore, "#60a5fa", [5, 4]);
  plotCurve((d) => rawGainDb(data.wPi, d) - peakPi, "#fb923c", [2, 3]);
  plotCurve((d) => rawGainDb(data.wMnp, d) - peakMnp, "#22c55e", []);

  const xJ = x0 + (thetaJ / 360) * plotW;
  ctx.save();
  ctx.strokeStyle = "#ef4444";
  ctx.lineWidth = 1.25;
  ctx.beginPath();
  ctx.moveTo(xJ, y0);
  ctx.lineTo(xJ, y0 + plotH);
  ctx.stroke();
  ctx.restore();

  const rawNullPiDb = rawGainDb(data.wPi, thetaJ) - peakPi;
  const rawNullMnpDb = rawGainDb(data.wMnp, thetaJ) - peakMnp;
  const nullPiDb = Math.max(minDb, Math.min(0, rawNullPiDb));
  const nullMnpDb = Math.max(minDb, Math.min(0, rawNullMnpDb));
  const yPi = y0 + ((maxDb - nullPiDb) / (maxDb - minDb)) * plotH;
  const yMnp = y0 + ((maxDb - nullMnpDb) / (maxDb - minDb)) * plotH;

  ctx.fillStyle = "#f97316";
  ctx.fillRect(xJ - 4, yPi - 4, 8, 8);

  ctx.fillStyle = "#22c55e";
  ctx.beginPath();
  ctx.arc(xJ, yMnp, 4.5, 0, Math.PI * 2);
  ctx.fill();

  const fmtNull = (db) => (db < minDb ? `>${Math.abs(minDb)} dB` : `${Math.abs(db).toFixed(1)} dB`);
  const paramLabel = isCwKind(kind) ? `fJ = ${bwKhz} kHz` : `B = ${bwKhz} kHz`;

  ctx.fillStyle = "#fca5a5";
  ctx.font = "11px sans-serif";
  ctx.textAlign = "left";
  const labelText = `θJ = ${thetaJ.toFixed(1)}° (θe = ${data.thetaEst.toFixed(2)}°)`;
  const textW = ctx.measureText(labelText).width;
  let labelX = xJ + 8;
  if (labelX + textW > x0 + plotW - 6) {
    labelX = xJ - textW - 8;
  }
  labelX = Math.max(x0 + 6, labelX);
  ctx.fillText(labelText, labelX, y0 + 20);

  ctx.fillStyle = "#e2e8f0";
  ctx.textAlign = "left";
  ctx.fillText(
    `Null PI-SMI: ${fmtNull(rawNullPiDb)} | Null MNP: ${fmtNull(rawNullMnpDb)} | ${paramLabel}`,
    x0 + 6,
    y0 - 10
  );
}

function showCalculationSheet() {
  if (!resultBox) return;
  syncLabels();

  const kind = kindEl ? kindEl.value : "CW (+100 kHz)";
  const jnr = Number(jnrSlider ? jnrSlider.value : 40);
  const aoa = Number(aoaSlider ? aoaSlider.value : 180);
  const bw = Number(bwSlider ? bwSlider.value : 100);
  const withMismatch = Boolean(mismatchToggle?.checked);

  const sim = runSimulation(aoa, jnr, bw, kind, withMismatch);

  const nyquistClass = sim.nyquist.inNyquist ? "ok" : "danger";
  const modeClass = sim.useFallback ? "warn" : "info";
  const modeText = sim.useFallback
    ? `Chế độ dự phòng: Eigen-projection (dev=${sim.dev.toExponential(2)} > 10·dev_nhiễu, ref=${sim.usedRefDeg}°)`
    : `Chế độ chính: MNP mô hình lý tưởng (θe=${sim.thetaEst.toFixed(2)}°, ref=${sim.usedRefDeg}°)`;

  const metaObj = {
    array: "UCA",
    M: 4,
    plane: "XY",
    antenna_angles_deg: ANT_ANGLES_DEG,
    rf_hz: 1575.42e6,
    fs_hz: FS_HZ,
    samples_K: NUM_SAMPLES_K,
    jammer_kind: kind,
    jnr_db: jnr,
    aoa_true_deg: aoa,
    theta_est_deg: Number(sim.thetaEst.toFixed(4)),
    channel_mismatch: withMismatch,
    model_mismatch_fallback: sim.useFallback,
    lambda_1: Number(sim.lambda1.toExponential(4)),
    sigma_est_2: Number(sim.sigmaEst2.toFixed(4)),
    dev: Number(sim.dev.toExponential(3)),
    dev_noise: Number(sim.devNoise.toExponential(3)),
    ref_angle_deg: sim.usedRefDeg,
    freq_or_bw_khz: bw,
    sweep_range_khz: sim.nyquist.sweepRangeKhz,
    in_nyquist: sim.nyquist.inNyquist
  };

  const mismatchNote = withMismatch
    ? "<br/><em>Lưu ý: Đồ thị vẽ trên đáp ứng mảng lý tưởng; bảng INR đánh giá trên kênh thật có sai lệch.</em>"
    : "";

  resultBox.innerHTML = `
    <div class="status-bar">
      <span class="pill ${nyquistClass}">${sim.nyquist.text}</span>
      <span class="pill ${modeClass}">${modeText}</span>
    </div>
    <h3>Kết quả đánh giá thực thi MNP so với PI-SMI</h3>
    <div class="table-wrap">
      <table class="calc-table">
        <thead>
          <tr>
            <th>Chỉ tiêu đánh giá</th>
            <th>MNP (Đề xuất)</th>
            <th>PI-SMI (Đối chứng)</th>
          </tr>
        </thead>
        <tbody>
          <tr>
            <td>Công suất jammer đầu vào ($P_{J,\\text{in}}$)</td>
            <td colspan="2">${sim.pJammerIn.toExponential(2)} (${jnr.toFixed(1)} dB so với $\\sigma^2 = 1$)</td>
          </tr>
          <tr>
            <td>INR cải thiện ($\\Delta\\text{INR}$)</td>
            <td><strong>${sim.suppressionDbMnp.toFixed(1)} dB</strong></td>
            <td>${sim.suppressionDbPi.toFixed(1)} dB</td>
          </tr>
          <tr>
            <td>INR đầu ra ($\\text{INR}_{\\text{out}}$)</td>
            <td><strong>${sim.outInrDbMnp.toFixed(1)} dB</strong> ${sim.outInrDbMnp <= 0 ? "(Đạt ≤ 0 dB)" : "(Chưa đạt)"}</td>
            <td>${sim.outInrDbPi.toFixed(1)} dB ${sim.outInrDbPi <= 0 ? "(Đạt ≤ 0 dB)" : "(Chưa đạt)"}</td>
          </tr>
          <tr>
            <td>Công suất jammer còn lại ($P_{J,\\text{out}}$)</td>
            <td>${sim.pJammerOutMnp.toExponential(2)}</td>
            <td>${sim.pJammerOutPi.toExponential(2)}</td>
          </tr>
        </tbody>
      </table>
    </div>

    <canvas id="resultCanvas" width="840" height="260" class="plot-canvas"></canvas>


    <details>
      <summary style="cursor:pointer; font-size:0.84rem; color:#94a3b8;">Xem metadata kịch bản &amp; tham số kiểm tra độ lệch mô hình (JSON)</summary>
      <pre>${JSON.stringify(metaObj, null, 2)}</pre>
    </details>
  `;

  resultBox.classList.remove("hidden");
  drawResultChart(aoa, bw, kind, sim);

  if (window.MathJax && window.MathJax.typesetPromise) {
    window.MathJax.typesetPromise([resultBox]);
  }
}

document.getElementById("btnEval")?.addEventListener("click", showCalculationSheet);

document.getElementById("btnSample1")?.addEventListener("click", () => {
  setJammerOption("CW");
  if (jnrSlider) jnrSlider.value = 69;
  if (aoaSlider) aoaSlider.value = 329.8;
  if (bwSlider) bwSlider.value = 100;
  if (mismatchToggle) mismatchToggle.checked = false;
  showCalculationSheet();
});

document.getElementById("btnSample2")?.addEventListener("click", () => {
  setJammerOption("Chirp");
  if (jnrSlider) jnrSlider.value = 67;
  if (aoaSlider) aoaSlider.value = 79.8;
  if (bwSlider) bwSlider.value = 200;
  if (mismatchToggle) mismatchToggle.checked = false;
  showCalculationSheet();
});

document.getElementById("btnSample3")?.addEventListener("click", () => {
  setJammerOption("Composite");
  if (jnrSlider) jnrSlider.value = 24;
  if (aoaSlider) aoaSlider.value = 34.9;
  if (bwSlider) bwSlider.value = 250;
  if (mismatchToggle) mismatchToggle.checked = false;
  showCalculationSheet();
});

document.getElementById("btnOutOfBand")?.addEventListener("click", () => {
  setJammerOption("Chirp");
  if (jnrSlider) jnrSlider.value = 45;
  if (aoaSlider) aoaSlider.value = 45;
  if (bwSlider) bwSlider.value = 600;
  if (mismatchToggle) mismatchToggle.checked = false;
  showCalculationSheet();
});

document.getElementById("btnReset")?.addEventListener("click", () => {
  resultBox?.classList.add("hidden");
});

syncLabels();
