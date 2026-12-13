// Gastro web: scoring core. Runs entirely in the browser; nothing here sends data anywhere.
// Ports of the iOS app's Models/*.swift (which port the ibd-risk Python pipeline).
(function (root) {
  const POPS = ['EUR', 'AFR', 'AMR', 'EAS', 'SAS'];
  const COMP = [3, 2, 1, 0]; // A<->T, C<->G
  const code = { A: 0, C: 1, G: 2, T: 3 };

  // ---- Genotype file (port of GenotypeParser.parse) ----
  // 23andMe: rsid chrom pos genotype. AncestryDNA: rsid chrom pos allele1 allele2.
  function parseGenome(text) {
    const calls = new Map();
    let noCalls = 0, four = false, five = false, header = '';
    let i = 0;
    const n = text.length;
    while (i < n) {
      let j = text.indexOf('\n', i);
      if (j < 0) j = n;
      let line = text.slice(i, j);
      i = j + 1;
      if (line.endsWith('\r')) line = line.slice(0, -1);
      if (!line) continue;
      if (line[0] === '#') { if (header.length < 4000) header += line.toLowerCase() + '\n'; continue; }
      const c = line.split('\t');
      if (c.length < 4) continue;
      if (c[0].toLowerCase() === 'rsid') continue;
      let a1, a2;
      if (c.length >= 5) { five = true; a1 = c[3].trim().toUpperCase()[0]; a2 = c[4].trim().toUpperCase()[0]; }
      else { four = true; const g = c[3].trim().toUpperCase(); a1 = g[0]; a2 = g[g.length - 1]; }
      const c1 = code[a1], c2 = code[a2];
      if (c1 === undefined || c2 === undefined) { noCalls++; continue; }
      const ch = c[1] === 'X' || c[1] === '23' ? 23 : +c[1];
      if (!(ch >= 1 && ch <= 23) || !Number.isInteger(ch)) continue;
      const pos = parseInt(c[2], 10);
      if (!(pos >= 0)) continue;
      const key = ch * 1e9 + pos;
      if (!calls.has(key)) calls.set(key, (c1 << 2) | c2);
    }
    let format = 'Unrecognised';
    if (header.includes('23andme') || (four && !five)) format = '23andMe';
    else if (header.includes('ancestry') || five) format = 'AncestryDNA';
    let build = null;
    if (header.includes('build 37') || header.includes('grch37')) build = 'GRCh37';
    else if (header.includes('build 38') || header.includes('grch38')) build = 'GRCh38';
    else if (header.includes('build 36')) build = 'NCBI36';
    return { calls, noCalls, format, build, snpCount: calls.size };
  }

  // ---- Packed scores ----
  function unpackCore(buf) {
    const dv = new DataView(buf);
    const n = dv.getUint32(0, true);
    let o = 4;
    const chr = new Uint8Array(buf, o, n); o += n;
    const pos = new Uint32Array(buf.slice(o, o + 4 * n)); o += 4 * n;
    const al = new Uint8Array(buf, o, n); o += n;
    const w = new Float32Array(buf.slice(o, o + 4 * n));
    return { n, chr, pos, al, w };
  }

  function dosage(call, e, o) {
    const a = [call >> 2, call & 3];
    const count = (e, o) => (a.every(x => x === e || x === o) ? a.filter(x => x === e).length : null);
    const d = count(e, o);
    if (d !== null) return d;
    if (COMP[e] === o) return null; // strand-ambiguous (A/T, C/G): no flip
    return count(COMP[e], COMP[o]);
  }

  // Raw score = base[pop] + sum over measured variants of w * (dosage - 2p).
  // base[pop] = sum over all bundled variants of 2pw + dropped constant + calibration offset,
  // which equals the iOS app's "measured + mean-imputed missing" formula exactly.
  // restKeys: chip positions of the score whose weights are not shipped (they count as missing,
  // like any unmeasured variant); used only to count coverage the way the app does.
  function scorePGS(core, freq, meta, pop, calls, restKeys) {
    let dev = 0, used = 0, mismatch = 0, rest = 0;
    for (let i = 0; i < core.n; i++) {
      const call = calls.get(core.chr[i] * 1e9 + core.pos[i]);
      if (call === undefined) continue;
      const d = dosage(call, core.al[i] >> 2, core.al[i] & 3);
      if (d === null) { mismatch++; continue; }
      dev += core.w[i] * (d - 2 * freq[i] / 65535);
      used++;
    }
    if (restKeys) for (let i = 0; i < restKeys.length; i++) if (calls.has(restKeys[i])) rest++;
    const raw = meta.base[pop] + dev;
    const genotyped = used + rest;
    return { raw, used, rest, genotyped, mismatch, coverage: genotyped / meta.nPublished };
  }

  function unpackRest(buf) {
    const b = new Uint8Array(buf);
    const n = new DataView(buf).getUint32(0, true);
    const keys = new Float64Array(n);
    let o = 4, k = 0;
    for (let i = 0; i < n; i++) {
      let v = 0, mul = 1, byte;
      do { byte = b[o++]; v += (byte & 0x7f) * mul; mul *= 128; } while (byte & 0x80);
      k += v; keys[i] = k;
    }
    return keys;
  }

  // ---- Percentiles (port of ReferencePanel.swift) ----
  const GRID = [1, 5, 10, 20, 50, 80, 90, 95, 99];
  function percentile(raw, row) { // row: [n, mean, sd, p1..p99]
    const v = row.slice(3);
    if (raw <= v[0]) return 0.5;
    if (raw >= v[v.length - 1]) return 99.5;
    for (let i = 1; i < v.length; i++) if (raw <= v[i]) {
      const t = (raw - v[i - 1]) / Math.max(v[i] - v[i - 1], 1e-12);
      return GRID[i - 1] + t * (GRID[i] - GRID[i - 1]);
    }
    return 99.5;
  }
  const COV_ERR = [[0.05, 22], [0.10, 20], [0.25, 14], [0.50, 10], [1.00, 3]];
  function typicalError(c) {
    if (c < COV_ERR[0][0]) return 25; // below 5%: not measured by the pipeline; 25 is a guess
    c = Math.min(c, 1);
    for (let i = 1; i < COV_ERR.length; i++) if (c <= COV_ERR[i][0]) {
      const [a, ea] = COV_ERR[i - 1], [b, eb] = COV_ERR[i];
      return ea + (c - a) / (b - a) * (eb - ea);
    }
    return 3;
  }

  // ---- Microbiome (port of MicrobiomeModel.swift) ----
  const norm = s => s.replace(/_/g, ' ').toLowerCase().trim();

  function parseSpecies(text) {
    const rows = new Map();
    for (let raw of text.split(/\r?\n/)) {
      const line = raw.trim();
      if (!line || line[0] === '#') continue;
      const sep = line.includes('\t') ? '\t' : ',';
      const c = line.split(sep);
      if (c.length < 2) continue;
      let name = c[0], val = c[1];
      if (name.includes('|') || name.startsWith('s__')) {
        const s = name.split('|').pop();
        if (!s.startsWith('s__')) continue;
        name = s.slice(3).replace(/_/g, ' ');
        val = c.length >= 3 ? c[2] : c[1];
      }
      const v = Number(val.trim());
      if (!(v > 0) || val.trim() === '') continue;
      rows.set(name, (rows.get(name) || 0) + v);
    }
    let tot = 0; for (const v of rows.values()) tot += v;
    if (!(tot > 0)) throw new Error("No species rows were found. Expected 'species,abundance' lines or MetaPhlAn output.");
    return [...rows].map(([species, v]) => ({ species, rel: v / tot })).sort((a, b) => b.rel - a.rel);
  }

  function featurize(sample, spec) {
    const byName = new Map();
    for (const a of sample) { const k = norm(a.species); byName.set(k, (byName.get(k) || 0) + a.rel * spec.abundanceScale); }
    let x = spec.taxa.map(t => { const v = byName.get(norm(t)); return v === undefined ? 0 : (v >= spec.detect ? v : 0); });
    if (spec.logTransform === 'clr') {
      const lg = x.map(v => Math.log(v + spec.pseudo));
      const m = lg.reduce((s, v) => s + v, 0) / Math.max(lg.length, 1);
      x = lg.map(v => v - m);
    } else x = x.map(v => Math.log10(v + spec.pseudo));
    if (!spec.includeDiversity) return x;
    let a = sample.map(s => s.rel * spec.abundanceScale).map(v => (v >= spec.detect ? v : 0));
    const tot = a.reduce((s, v) => s + v, 0);
    if (tot > 0) a = a.map(v => v / tot);
    const shannon = -a.reduce((s, v) => (v > 0 ? s + v * Math.log(v) : s), 0);
    const simpson = 1 - a.reduce((s, v) => s + v * v, 0);
    const rich = Math.log1p(a.filter(v => v > 0).length);
    return x.concat([shannon, simpson, rich]);
  }

  function unpackForest(buf) {
    const dv = new DataView(buf);
    const nt = dv.getUint32(0, true), nn = dv.getUint32(4, true);
    let o = 8;
    const starts = new Uint32Array(buf.slice(o, o + 4 * nt)); o += 4 * nt;
    const feat = new Int16Array(buf.slice(o, o + 2 * nn)); o += 2 * nn;
    const val = new Float32Array(buf.slice(o, o + 4 * nn)); o += 4 * nn;
    const right = new Uint16Array(buf.slice(o, o + 2 * nn));
    return { nt, starts, feat, val, right };
  }

  // sklearn semantics: features are cast to float32; go left (next node) when x <= threshold.
  // Thresholds were stored as the largest float32 not above sklearn's float64 threshold, which
  // makes the float32 comparison exact. Leaf value = the tree's class-1 fraction.
  function predictForest(f, xs) {
    const x = Float32Array.from(xs);
    let sum = 0;
    for (let t = 0; t < f.nt; t++) {
      const s = f.starts[t];
      let i = 0;
      while (f.feat[s + i] >= 0) i = x[f.feat[s + i]] <= f.val[s + i] ? i + 1 : f.right[s + i];
      sum += f.val[s + i];
    }
    return sum / f.nt;
  }

  function quantilePct(score, q) {
    if (score <= q[0]) return 0;
    if (score >= q[q.length - 1]) return 100;
    const step = 100 / (q.length - 1);
    for (let i = 1; i < q.length; i++) if (score <= q[i]) {
      const t = (score - q[i - 1]) / Math.max(q[i] - q[i - 1], 1e-12);
      return (i - 1 + t) * step;
    }
    return 100;
  }

  function knownShare(sample, spec) {
    if (!spec._vocab) spec._vocab = new Set(spec.vocabulary.map(norm));
    return sample.reduce((s, a) => (spec._vocab.has(norm(a.species)) ? s + a.rel : s), 0);
  }

  function shannon(sample) { return -sample.reduce((s, a) => (a.rel > 0 ? s + a.rel * Math.log(a.rel) : s), 0); }

  root.GastroCore = { POPS, parseGenome, unpackCore, unpackRest, scorePGS, dosage, percentile, typicalError,
    parseSpecies, featurize, unpackForest, predictForest, quantilePct, knownShare, shannon };
})(typeof window !== 'undefined' ? window : globalThis);
