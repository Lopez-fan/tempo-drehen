// Tempo aendern, ohne den Ton umzurechnen: kurze, passende Stuecke fallen heraus (schneller)
// oder werden wiederholt (langsamer). Viterbi-Suche waehlt die unauffaelligsten Stellen.
// x: verschachtelte Samples (Float32Array), ch Kanaele, sr Samplerate, tempo z. B. 1.02
function stretch(x, ch, sr, tempo, onProgress = () => {}) {
  const n = x.length / ch | 0, sgn = tempo >= 1 ? 1 : -1, rate = 1 - 1 / tempo;
  if (Math.abs(rate) < 1e-6) return { out: x, cuts: 0, same: 1 };
  const K = 8, DEC = Math.max(2, Math.round(sr / 11025)), F = .016 * sr | 0, Lmin = .006 * sr | 0, Lmax = .022 * sr | 0, G = sr / 200 | 0;
  const z = new Float32Array(n * ch);
  for (let i = 0; i < z.length; i++) z[i] = x[i] - (i >= ch ? .8 * x[i - ch] : 0);
  const nd = n / DEC | 0, zd = new Float32Array(nd * ch);
  for (let i = 0; i < nd; i++) for (let k = 0; k < ch; k++) { let s = 0; for (let j = 0; j < DEC; j++) s += z[(i * DEC + j) * ch + k]; zd[i * ch + k] = s / DEC; }
  const N = Math.max(0, (n - Lmax - F - DEC * 4) / G | 0), first = sgn < 0 ? Math.ceil((Lmax + DEC * 2) / G) : 0;
  const ne = (n / G | 0) + 1, en = new Float32Array(ne); let tot = 0;
  for (let i = 0; i < n; i++) for (let k = 0; k < ch; k++) en[i / G | 0] += z[i * ch + k] ** 2;
  for (const e of en) tot += e;
  const avg = tot / ne + 1e-9, fd = F / DEC | 0, a = Lmin / DEC | 0, m = (Lmax / DEC | 0) - a + 1, e = new Float32Array(m), W = fd * ch;
  const cost = new Float32Array(N * K).fill(1e9), len = new Int16Array(N * K), rise = new Float32Array(ne);
  for (let g = 1; g < ne; g++) { const r = 10 * Math.log10((en[g] + avg * 1e-4) / (en[g - 1] + avg * 1e-4)); rise[g] = r > 4 ? (r - 4) * Math.sqrt(en[g] / avg) : 0; }
  for (let i = first; i < N; i++) {
    if (!(i % 1000)) onProgress(i / N);
    const p = (i * G / DEC | 0) * ch, o = i * K; let ep = 1e-9;
    for (let t = 0; t < W; t++) ep += zd[p + t] * zd[p + t];
    for (let l = 0; l < m; l++) {
      const q = p + sgn * (a + l) * ch; let s = 0, eq = 1e-9;
      for (let t = 0; t < W; t++) { const v = zd[q + t], d = zd[p + t] - v; s += d * d; eq += v * v; }
      e[l] = s / (ep + eq);
    }
    for (let l = 0; l < m; l++) {
      if ((l && e[l - 1] < e[l]) || (l < m - 1 && e[l + 1] < e[l])) continue;
      let w = 0; for (let k = 1; k < K; k++) if (cost[o + k] > cost[o + w]) w = k;
      if (e[l] < cost[o + w]) { cost[o + w] = e[l]; len[o + w] = (a + l) * DEC; }
    }
    for (let k = 0; k < K; k++) if (len[o + k]) {      // samplegenau nachstellen
      const P = i * G * ch, L0 = len[o + k], end = F * ch; let best = 1e9, bl = L0;
      for (let L = L0 - DEC; L <= L0 + DEC; L++) {
        const q = P + sgn * L * ch; let s = 0, g = 1e-9;
        for (let t = 0; t < end; t++) { const u = z[P + t], v = z[q + t], d = u - v; s += d * d; g += u * u + v * v; }
        if (s / g < best) { best = s / g; bl = L; }
      }
      const g0 = sgn > 0 ? i : Math.max(0, i - (bl / G | 0) - 1), g1 = Math.min(ne - 1, i + ((sgn > 0 ? bl : 0) + F) / G + 1 | 0); let loud = 0, on = 0;
      for (let g = g0; g <= g1; g++) { loud += en[g]; on += rise[g]; }
      cost[o + k] = (best + 4 * best * best) * Math.pow(loud / (g1 - g0 + 1) / avg + 1e-3, .4) + .03 * on + .004; len[o + k] = bl;
    }
  }
  // Beste Schnittfolge: Zeitversatz bleibt immer innerhalb +-12 ms
  const D = .012 * sr, B = 25, bw = 2 * D / B, H = Math.ceil((Lmax + F) / G) + 2, T = (N + H + 1) * B;
  const C = new Float32Array(T).fill(1e18), R = new Float64Array(T), bi = new Int32Array(T), bb = new Int8Array(T), bL = new Int16Array(T);
  const put = (j, r, c, i, b, L) => { const dr = r - rate * j * G; if (Math.abs(dr) >= D) return; const s = j * B + Math.min(B - 1, (dr + D) / bw | 0); if (c < C[s]) { C[s] = c; R[s] = r; bi[s] = i; bb[s] = b; bL[s] = L; } };
  put(0, 0, 0, -1, 0, 0);
  for (let i = 0; i < N; i++) for (let b = 0; b < B; b++) {
    const s = i * B + b; if (C[s] > 1e17) continue;
    put(i + 1, R[s], C[s], i, b, 0);
    for (let k = 0; k < K; k++) { const L = len[i * K + k]; if (L) put(i + Math.ceil(((sgn > 0 ? L : 0) + F) / G), R[s] + sgn * L, C[s] + cost[i * K + k], i, b, L); }
  }
  let best = -1, bc = 1e18;
  for (let j = N; j <= N + H && best < 0; j++) for (let b = 0; b < B; b++) { const s = j * B + b, q = C[s] + .02 * Math.abs(R[s] - rate * n) / (sr / 1000); if (C[s] < 1e17 && q < bc) { bc = q; best = s; } }
  if (best < 0) throw Error("Für diesen Song wurde keine passende Schnittfolge gefunden.");
  const cuts = []; let removed = 0;
  for (let s = best; bi[s] >= 0; s = bi[s] * B + bb[s]) if (bL[s]) { cuts.push([bi[s] * G, sgn * bL[s]]); removed += sgn * bL[s]; }
  cuts.reverse();
  const out = new Float32Array((n - removed) * ch); let pos = 0, w = 0;
  for (const [q, L] of cuts) {
    out.set(x.subarray(pos * ch, q * ch), w); w += (q - pos) * ch;
    let s = 0, g = 1e-9; const A = q * ch, E = (q + L) * ch;
    for (let t = 0; t < F * ch; t++) { const u = x[A + t], v = x[E + t]; s += (u - v) ** 2; g += u * u + v * v; }
    const rho = Math.min(1, Math.max(0, 1 - s / g));       // gleicht die Lautstaerke in der Blende aus
    for (let t = 0; t < F; t++) {
      const f = .5 - .5 * Math.cos(Math.PI * (t + .5) / F), u = 1 / Math.sqrt(1 - 2 * f * (1 - f) * (1 - rho));
      for (let h = 0; h < ch; h++) { const p = x[A + t * ch + h], r = x[E + t * ch + h], M = Math.max(Math.abs(p), Math.abs(r)); out[w++] = Math.max(-M, Math.min(M, u * (p + f * (r - p)))); }
    }
    pos = q + L + F;
  }
  out.set(x.subarray(pos * ch), w);
  return { out, cuts: cuts.length, same: 1 - cuts.length * F / (n - removed) };
}

function peakOf(x) { let p = 0; for (let i = 0; i < x.length; i++) { const v = Math.abs(x[i]); if (v > p) p = v; } return p; }

// Sanfter Limiter mit 5 ms Vorausschau. Rechnet 4-fach fein, damit auch Spitzen zwischen den Samples zaehlen.
function limit(x, ch, sr, ceil = .944) {
  const n = x.length / ch | 0, W = Math.max(8, .005 * sr | 0), g = new Float32Array(n), TAP = 8, ph = [];
  for (let k = 1; k < 4; k++) { const c = []; for (let t = 0; t < 2 * TAP; t++) { const d = t - TAP + 1 - k / 4; c.push(Math.sin(Math.PI * d) / (Math.PI * d) * (.5 + .5 * Math.cos(Math.PI * d / (TAP + .5)))); } ph.push(c); }
  for (let i = 0; i < n; i++) {
    let p = 0;
    for (let h = 0; h < ch; h++) {
      const v = Math.abs(x[i * ch + h]); if (v > p) p = v;
      if (v > ceil * .6 && i >= TAP && i < n - TAP) for (const c of ph) { let s = 0; for (let t = 0; t < 2 * TAP; t++) s += c[t] * x[(i + t - TAP + 1) * ch + h]; s = Math.abs(s); if (s > p) p = s; }
    }
    g[i] = p > ceil ? ceil / p : 1;
  }
  const hold = new Float32Array(n), dq = new Int32Array(n); let hd = 0, tl = 0;     // Minimum der naechsten W Samples
  for (let i = n - 1; i >= 0; i--) { while (tl > hd && g[dq[tl - 1]] >= g[i]) tl--; dq[tl++] = i; while (dq[hd] > i + W) hd++; hold[i] = g[dq[hd]]; }
  const rel = 1 - Math.exp(-1 / (.05 * sr)); let r = 1;
  for (let i = 0; i < n; i++) { r = hold[i] < r ? hold[i] : r + (hold[i] - r) * rel; hold[i] = r; }
  const out = new Float32Array(x.length); let sum = W + 1;                             // Mittelwert der letzten W+1: weicher Einsatz
  for (let i = 0; i < n; i++) { sum += hold[i] - (i > W ? hold[i - W - 1] : 1); const v = sum / (W + 1); for (let h = 0; h < ch; h++) out[i * ch + h] = x[i * ch + h] * v; }
  return out;
}

// WAV schreiben (16/24 Bit oder 32-Bit-Float). Dither nur, wenn der Limiter lief.
function wav(x, ch, sr, bits, dither) {
  const B = bits / 8, len = x.length * B, buf = new ArrayBuffer(44 + len), v = new DataView(buf), s = (o, t) => [...t].forEach((c, i) => v.setUint8(o + i, c.charCodeAt(0)));
  s(0, "RIFF"); v.setUint32(4, 36 + len, true); s(8, "WAVEfmt "); v.setUint32(16, 16, true); v.setUint16(20, bits === 32 ? 3 : 1, true); v.setUint16(22, ch, true);
  v.setUint32(24, sr, true); v.setUint32(28, sr * ch * B, true); v.setUint16(32, ch * B, true); v.setUint16(34, bits, true); s(36, "data"); v.setUint32(40, len, true);
  if (bits === 32) for (let i = 0; i < x.length; i++) v.setFloat32(44 + i * 4, x[i], true);
  else if (bits === 24) { const u = new Uint8Array(buf, 44); for (let i = 0, o = 0; i < x.length; i++) { const q = Math.max(-8388608, Math.min(8388607, Math.round(x[i] * 8388608))); u[o++] = q; u[o++] = q >> 8; u[o++] = q >> 16; } }
  else for (let i = 0; i < x.length; i++) v.setInt16(44 + i * 2, Math.max(-32768, Math.min(32767, Math.round(x[i] * 32768 + (dither ? Math.random() - Math.random() : 0)))), true);
  return new Uint8Array(buf);
}

// WAV und AIFF selbst lesen: samplegenau, und AIFF geht so in jedem Browser. Sonst null.
function readPcm(buf) {
  const v = new DataView(buf), N = buf.byteLength, id = o => String.fromCharCode(v.getUint8(o), v.getUint8(o + 1), v.getUint8(o + 2), v.getUint8(o + 3));
  if (N < 44) return null;
  const riff = id(0) === "RIFF" && id(8) === "WAVE", aiff = id(0) === "FORM" && /^AIF[FC]$/.test(id(8)); if (!riff && !aiff) return null;
  let fmt, ch, sr, bits, le = riff, flt = false, off, len;
  for (let o = 12; o + 8 <= N;) {
    const k = id(o), l = v.getUint32(o + 4, riff), d = o + 8;
    if (k === "fmt ") { fmt = v.getUint16(d, true); ch = v.getUint16(d + 2, true); sr = v.getUint32(d + 4, true); bits = v.getUint16(d + 14, true); if (fmt === 0xFFFE) fmt = v.getUint16(d + 24, true); if (fmt !== 1 && fmt !== 3) return null; flt = fmt === 3; }
    if (k === "COMM") { ch = v.getUint16(d); bits = v.getUint16(d + 6); sr = v.getUint32(d + 10) / 2 ** (16414 - (v.getUint16(d + 8) & 32767)); if (id(8) === "AIFC") { const c = id(d + 18); if (c === "sowt") le = true; else if (/^fl32$/i.test(c)) flt = true; else if (c !== "NONE") return null; } }
    if (k === "data") { off = d; len = Math.min(l, N - d); } if (k === "SSND") { off = d + 8 + v.getUint32(d); len = Math.min(l - 8, N - off); }
    o = d + l + (l & 1);
  }
  if (!off || !ch || ![8, 16, 24, 32, 64].includes(bits)) return null;
  const B = bits / 8, n = (len / B / ch | 0) * ch, x = new Float32Array(n);
  for (let i = 0, o = off; i < n; i++, o += B)
    x[i] = flt ? (bits === 64 ? v.getFloat64(o, le) : v.getFloat32(o, le)) : bits === 16 ? v.getInt16(o, le) / 32768 : bits === 32 ? v.getInt32(o, le) / 2147483648
      : bits === 24 ? (le ? v.getUint8(o) | v.getUint8(o + 1) << 8 | v.getInt8(o + 2) << 16 : v.getInt8(o) << 16 | v.getUint8(o + 1) << 8 | v.getUint8(o + 2)) / 8388608 : riff ? (v.getUint8(o) - 128) / 128 : v.getInt8(o) / 128;
  return { x, ch, sr: Math.round(sr), bits: flt ? 32 : bits <= 16 ? 16 : 24, flt };
}
if (typeof module !== "undefined") module.exports = { stretch, limit, wav, readPcm, peakOf };
