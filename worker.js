// Laeuft im Hintergrund, damit die Seite bedienbar bleibt. Wird zusammen mit engine.js, encoder.js, mp3wasm.js und decoder.js geladen.
let lame;
async function mp3(x, ch, sr, tag) {
  if (!lame) lame = await self.WasmMediaEncoder.createEncoder("audio/mpeg", await WebAssembly.compile(Uint8Array.from(atob(MP3_WASM), c => c.charCodeAt(0))));
  const c = Math.min(ch, 2), n = x.length / ch | 0, parts = tag ? [tag] : [], S = 1152 * 64;
  lame.configure({ sampleRate: sr, channels: c, bitrate: sr >= 32000 ? 320 : sr >= 16000 ? 160 : 64 });
  for (let i = 0; i < n; i += S) {
    const m = Math.min(S, n - i), L = [];
    for (let h = 0; h < c; h++) { const y = new Float32Array(m); for (let j = 0; j < m; j++) y[j] = x[(i + j) * ch + h]; L.push(y); }
    parts.push(lame.encode(L).slice()); if (!(i / S % 8)) postMessage({ p: .8 + .2 * i / n });
  }
  parts.push(lame.finalize().slice());
  return new Blob(parts, { type: "audio/mpeg" });
}
// MP3 selbst lesen: Browser schneiden Spitzen ueber 0 dB hart ab, dieser Leser behaelt sie fuer den Limiter.
async function readMp3(buf, mono) {
  const D = new self["mpg123-decoder"].MPEGDecoder(); await D.ready;
  const r = D.decode(new Uint8Array(buf)), ch = mono ? 1 : r.channelData.length, n = r.samplesDecoded; D.free();
  if (!n || r.errors?.length > 20) throw Error("mp3");
  const x = new Float32Array(n * ch); for (let h = 0; h < ch; h++) { const c = r.channelData[h]; for (let i = 0, o = h; i < n; i++, o += ch) x[o] = c[i]; }
  return { x, ch, sr: r.sampleRate };
}
onmessage = async ({ data: d }) => {
  try {
    let { x, ch, sr, pct, exact, kind, bits, flt, tag } = d;
    if (d.mp3) try { ({ x, ch, sr } = await readMp3(d.mp3, d.mono)); } catch { return postMessage({ retry: true }); }
    const old = x.length / ch / sr, tempo = exact ? old / Math.max(1, exact - (kind === "mp3" ? .06 : 0)) : 1 + pct / 100;   // MP3 haengt bis zu 0,05 s Stille an
    const r = stretch(x, ch, sr, tempo, p => postMessage({ p: p * .75 })); let y = r.out, lim = false;
    if (peakOf(y) > 1.0001 && !(kind === "wav" && flt)) { y = limit(y, ch, sr); lim = true; }
    postMessage({ p: .8 });
    const blob = kind === "mp3" ? await mp3(y, ch, sr, tag) : new Blob([wav(y, ch, sr, bits, lim)], { type: "audio/wav" });
    postMessage({ done: { blob, old, dur: y.length / ch / sr, cuts: r.cuts, same: r.same, lim } });
  } catch (e) { postMessage({ error: e.message || String(e) }); }
};
