// ../../../../../../../home/user/Chemwrite/src/chem/elements.ts
var RAW = `
1 H Hydrogen 1.00794 1.0078250319 FFFFFF 0.31 2.20 1 1
2 He Helium 4.002602 4.0026032 D9FFFF 0.28 0 18 1
3 Li Lithium 6.941 7.0160034 CC80FF 1.28 0.98 1 2
4 Be Beryllium 9.012182 9.0121822 C2FF00 0.96 1.57 2 2
5 B Boron 10.811 11.0093054 FFB5B5 0.84 2.04 13 2
6 C Carbon 12.0107 12.0 909090 0.76 2.55 14 2
7 N Nitrogen 14.0067 14.0030740052 3050F8 0.71 3.04 15 2
8 O Oxygen 15.9994 15.9949146221 FF0D0D 0.66 3.44 16 2
9 F Fluorine 18.9984032 18.9984032 90E050 0.57 3.98 17 2
10 Ne Neon 20.1797 19.9924402 B3E3F5 0.58 0 18 2
11 Na Sodium 22.98976928 22.98976966 AB5CF2 1.66 0.93 1 3
12 Mg Magnesium 24.305 23.98504187 8AFF00 1.41 1.31 2 3
13 Al Aluminium 26.9815386 26.98153841 BFA6A6 1.21 1.61 13 3
14 Si Silicon 28.0855 27.97692649 F0C8A0 1.11 1.90 14 3
15 P Phosphorus 30.973762 30.97376151 FF8000 1.07 2.19 15 3
16 S Sulfur 32.065 31.97207069 FFFF30 1.05 2.58 16 3
17 Cl Chlorine 35.453 34.96885271 1FF01F 1.02 3.16 17 3
18 Ar Argon 39.948 39.9623831 80D1E3 1.06 0 18 3
19 K Potassium 39.0983 38.9637069 8F40D4 2.03 0.82 1 4
20 Ca Calcium 40.078 39.9625912 3DFF00 1.76 1.00 2 4
21 Sc Scandium 44.955912 44.9559102 E6E6E6 1.70 1.36 3 4
22 Ti Titanium 47.867 47.9479471 BFC2C7 1.60 1.54 4 4
23 V Vanadium 50.9415 50.9439637 A6A6AB 1.53 1.63 5 4
24 Cr Chromium 51.9961 51.9405119 8A99C7 1.39 1.66 6 4
25 Mn Manganese 54.938045 54.9380496 9C7AC7 1.39 1.55 7 4
26 Fe Iron 55.845 55.9349421 E06633 1.32 1.83 8 4
27 Co Cobalt 58.933195 58.9332002 F090A0 1.26 1.88 9 4
28 Ni Nickel 58.6934 57.9353479 50D050 1.24 1.91 10 4
29 Cu Copper 63.546 62.9296011 C88033 1.32 1.90 11 4
30 Zn Zinc 65.38 63.9291466 7D80B0 1.22 1.65 12 4
31 Ga Gallium 69.723 68.925581 C28F8F 1.22 1.81 13 4
32 Ge Germanium 72.64 73.9211782 668F8F 1.20 2.01 14 4
33 As Arsenic 74.9216 74.9215964 BD80E3 1.19 2.18 15 4
34 Se Selenium 78.96 79.9165218 FFA100 1.20 2.55 16 4
35 Br Bromine 79.904 78.9183376 A62929 1.20 2.96 17 4
36 Kr Krypton 83.798 83.911507 5CB8D1 1.16 3.00 18 4
37 Rb Rubidium 85.4678 84.9117893 702EB0 2.20 0.82 1 5
38 Sr Strontium 87.62 87.9056143 00FF00 1.95 0.95 2 5
39 Y Yttrium 88.90585 88.9058479 94FFFF 1.90 1.22 3 5
40 Zr Zirconium 91.224 89.9047037 94E0E0 1.75 1.33 4 5
41 Nb Niobium 92.90638 92.9063775 73C2C9 1.64 1.6 5 5
42 Mo Molybdenum 95.96 97.9054078 54B5B5 1.54 2.16 6 5
43 Tc Technetium 98 97.907216 3B9E9E 1.47 1.9 7 5
44 Ru Ruthenium 101.07 101.9043495 248F8F 1.46 2.2 8 5
45 Rh Rhodium 102.9055 102.905504 0A7D8C 1.42 2.28 9 5
46 Pd Palladium 106.42 105.903483 006985 1.39 2.20 10 5
47 Ag Silver 107.8682 106.905093 C0C0C0 1.45 1.93 11 5
48 Cd Cadmium 112.411 113.9033581 FFD98F 1.44 1.69 12 5
49 In Indium 114.818 114.903878 A67573 1.42 1.78 13 5
50 Sn Tin 118.71 119.9021966 668080 1.39 1.96 14 5
51 Sb Antimony 121.76 120.903818 9E63B5 1.39 2.05 15 5
52 Te Tellurium 127.6 129.9062228 D47A00 1.38 2.1 16 5
53 I Iodine 126.90447 126.904468 940094 1.39 2.66 17 5
54 Xe Xenon 131.293 131.9041545 429EB0 1.40 2.6 18 5
55 Cs Caesium 132.9054519 132.905447 57178F 2.44 0.79 1 6
56 Ba Barium 137.327 137.905241 00C900 2.15 0.89 2 6
57 La Lanthanum 138.90547 138.906348 70D4FF 2.07 1.10 0 6
58 Ce Cerium 140.116 139.905434 FFFFC7 2.04 1.12 0 6
59 Pr Praseodymium 140.90765 140.907648 D9FFC7 2.03 1.13 0 6
60 Nd Neodymium 144.242 141.907719 C7FFC7 2.01 1.14 0 6
61 Pm Promethium 145 144.912744 A3FFC7 1.99 1.13 0 6
62 Sm Samarium 150.36 151.919728 8FFFC7 1.98 1.17 0 6
63 Eu Europium 151.964 152.921226 61FFC7 1.98 1.2 0 6
64 Gd Gadolinium 157.25 157.924101 45FFC7 1.96 1.20 0 6
65 Tb Terbium 158.92535 158.925343 30FFC7 1.94 1.2 0 6
66 Dy Dysprosium 162.5 163.929171 1FFFC7 1.92 1.22 0 6
67 Ho Holmium 164.93032 164.930319 00FF9C 1.92 1.23 0 6
68 Er Erbium 167.259 165.93029 00E675 1.89 1.24 0 6
69 Tm Thulium 168.93421 168.934211 00D452 1.90 1.25 0 6
70 Yb Ytterbium 173.054 173.938858 00BF38 1.87 1.1 0 6
71 Lu Lutetium 174.9668 174.940768 00AB24 1.87 1.27 3 6
72 Hf Hafnium 178.49 179.946549 4DC2FF 1.75 1.3 4 6
73 Ta Tantalum 180.94788 180.947996 4DA6FF 1.70 1.5 5 6
74 W Tungsten 183.84 183.950933 2194D6 1.62 2.36 6 6
75 Re Rhenium 186.207 186.955751 267DAB 1.51 1.9 7 6
76 Os Osmium 190.23 191.961479 266696 1.44 2.2 8 6
77 Ir Iridium 192.217 192.962924 175487 1.41 2.20 9 6
78 Pt Platinum 195.084 194.964774 D0D0E0 1.36 2.28 10 6
79 Au Gold 196.966569 196.966552 FFD123 1.36 2.54 11 6
80 Hg Mercury 200.59 201.970626 B8B8D0 1.32 2.00 12 6
81 Tl Thallium 204.3833 204.974412 A6544D 1.45 1.62 13 6
82 Pb Lead 207.2 207.976636 575961 1.46 2.33 14 6
83 Bi Bismuth 208.9804 208.980383 9E4FB5 1.48 2.02 15 6
84 Po Polonium 209 208.982416 AB5C00 1.40 2.0 16 6
85 At Astatine 210 209.987131 754F45 1.50 2.2 17 6
86 Rn Radon 222 222.0175705 428296 1.50 0 18 6
87 Fr Francium 223 223.0197307 420066 2.60 0.7 1 7
88 Ra Radium 226 226.0254026 007D00 2.21 0.9 2 7
89 Ac Actinium 227 227.027747 70ABFA 2.15 1.1 0 7
90 Th Thorium 232.03806 232.0380504 00BAFF 2.06 1.3 0 7
91 Pa Protactinium 231.03588 231.0358789 00A1FF 2.00 1.5 0 7
92 U Uranium 238.02891 238.0507826 008FFF 1.96 1.38 0 7
93 Np Neptunium 237 237.0481673 0080FF 1.90 1.36 0 7
94 Pu Plutonium 244 244.064198 006BFF 1.87 1.28 0 7
95 Am Americium 243 243.0613727 545CF2 1.80 1.3 0 7
96 Cm Curium 247 247.070347 785CE3 1.69 1.3 0 7
97 Bk Berkelium 247 247.070299 8A4FE3 1.68 1.3 0 7
98 Cf Californium 251 251.07958 A136D4 1.68 1.3 0 7
99 Es Einsteinium 252 252.08297 B31FD4 1.65 1.3 0 7
100 Fm Fermium 257 257.095099 B31FBA 1.67 1.3 0 7
101 Md Mendelevium 258 258.098425 B30DA6 1.73 1.3 0 7
102 No Nobelium 259 259.10102 BD0D87 1.76 1.3 0 7
103 Lr Lawrencium 266 262.10969 C70066 1.61 1.3 3 7
104 Rf Rutherfordium 267 267.12179 CC0059 1.57 0 4 7
105 Db Dubnium 268 268.12567 D1004F 1.49 0 5 7
106 Sg Seaborgium 269 269.12863 D90045 1.43 0 6 7
107 Bh Bohrium 270 270.13336 E00038 1.41 0 7 7
108 Hs Hassium 269 269.13375 E6002E 1.34 0 8 7
109 Mt Meitnerium 278 278.15631 EB0026 1.29 0 9 7
110 Ds Darmstadtium 281 281.16451 EB0026 1.28 0 10 7
111 Rg Roentgenium 282 282.16912 EB0026 1.21 0 11 7
112 Cn Copernicium 285 285.17712 EB0026 1.22 0 12 7
113 Nh Nihonium 286 286.18221 EB0026 1.36 0 13 7
114 Fl Flerovium 289 289.19042 EB0026 1.43 0 14 7
115 Mc Moscovium 290 290.19598 EB0026 1.62 0 15 7
116 Lv Livermorium 293 293.20449 EB0026 1.75 0 16 7
117 Ts Tennessine 294 294.21046 EB0026 1.65 0 17 7
118 Og Oganesson 294 294.21392 EB0026 1.57 0 18 7
`;
var ELEMENTS = [];
var BY_SYMBOL = /* @__PURE__ */ new Map();
for (const line of RAW.trim().split("\n")) {
  const p = line.trim().split(/\s+/);
  const e = {
    z: +p[0],
    symbol: p[1],
    name: p[2],
    mass: +p[3],
    mono: +p[4],
    color: "#" + p[5],
    covRadius: +p[6],
    en: +p[7],
    group: +p[8],
    period: +p[9]
  };
  ELEMENTS[e.z] = e;
  BY_SYMBOL.set(e.symbol, e);
}
function element(symbol) {
  return BY_SYMBOL.get(symbol);
}
function atomicNumber(symbol) {
  return BY_SYMBOL.get(symbol)?.z ?? 0;
}
var IMPLICIT_H_ELEMENTS = /* @__PURE__ */ new Set([
  "H",
  "B",
  "C",
  "N",
  "O",
  "F",
  "Si",
  "P",
  "S",
  "Cl",
  "Ge",
  "As",
  "Se",
  "Br",
  "Te",
  "I",
  "At"
]);
function allowedValences(group, period) {
  switch (group) {
    case 1:
      return [1];
    case 2:
      return [2];
    case 13:
      return [3];
    case 14:
      return [4];
    case 15:
      return period >= 3 ? [3, 5] : [3];
    case 16:
      return period >= 3 ? [2, 4, 6] : [2];
    case 17:
      return period >= 3 ? [1, 3, 5, 7] : [1];
    case 18:
      return [0];
    default:
      return [];
  }
}

// ../../../../../../../home/user/Chemwrite/src/chem/mol.ts
var Mol = class _Mol {
  atoms = [];
  bonds = [];
  tetra = [];
  dbStereo = [];
  /** Free-form properties (e.g. SD file data fields, title). */
  props = {};
  name = "";
  _adj = null;
  get adj() {
    if (!this._adj) {
      const adj = this.atoms.map(() => []);
      this.bonds.forEach((b, i) => {
        adj[b.a].push(i);
        adj[b.b].push(i);
      });
      this._adj = adj;
    }
    return this._adj;
  }
  /** Must be called after structural edits made directly on atoms/bonds arrays. */
  invalidate() {
    this._adj = null;
  }
  addAtom(a) {
    const idx = this.atoms.length;
    this.atoms.push({ id: idx + 1, x: 0, y: 0, charge: 0, ...a });
    this._adj = null;
    return idx;
  }
  addBond(a, b, order = 1, style = "plain") {
    const idx = this.bonds.length;
    this.bonds.push({ id: idx + 1, a, b, order, style });
    this._adj = null;
    return idx;
  }
  neighbors(i) {
    return this.adj[i].map((bi) => this.other(bi, i));
  }
  other(bi, ai) {
    const b = this.bonds[bi];
    return b.a === ai ? b.b : b.a;
  }
  bondBetween(i, j) {
    for (const bi of this.adj[i]) {
      if (this.other(bi, i) === j) return bi;
    }
    return -1;
  }
  degree(i) {
    return this.adj[i].length;
  }
  heavyDegree(i) {
    let n = 0;
    for (const j of this.neighbors(i)) if (this.atoms[j].el !== "H") n++;
    return n;
  }
  clone() {
    const m = new _Mol();
    m.atoms = this.atoms.map((a) => ({ ...a }));
    m.bonds = this.bonds.map((b) => ({ ...b }));
    m.tetra = this.tetra.map((t) => ({ ...t, nbrs: [...t.nbrs] }));
    m.dbStereo = this.dbStereo.map((d) => ({ ...d }));
    m.props = { ...this.props };
    m.name = this.name;
    return m;
  }
  /** Connected components as lists of atom indices. */
  components() {
    const seen = new Array(this.atoms.length).fill(false);
    const out = [];
    for (let s = 0; s < this.atoms.length; s++) {
      if (seen[s]) continue;
      const comp = [];
      const stack = [s];
      seen[s] = true;
      while (stack.length) {
        const v = stack.pop();
        comp.push(v);
        for (const w of this.neighbors(v)) {
          if (!seen[w]) {
            seen[w] = true;
            stack.push(w);
          }
        }
      }
      out.push(comp.sort((a, b) => a - b));
    }
    return out;
  }
  /**
   * Returns a new Mol containing only the given atoms (and bonds among them).
   * `map[oldIndex] = newIndex` (or -1). Stereo specs are carried over when fully contained.
   */
  subset(atomIdx) {
    const keep = new Set(atomIdx);
    const map = new Array(this.atoms.length).fill(-1);
    const m = new _Mol();
    for (let i = 0; i < this.atoms.length; i++) {
      if (keep.has(i)) {
        map[i] = m.atoms.length;
        m.atoms.push({ ...this.atoms[i] });
      }
    }
    const bmap = new Array(this.bonds.length).fill(-1);
    this.bonds.forEach((b, bi) => {
      if (map[b.a] >= 0 && map[b.b] >= 0) {
        bmap[bi] = m.bonds.length;
        m.bonds.push({ ...b, a: map[b.a], b: map[b.b] });
      }
    });
    for (const t of this.tetra) {
      if (map[t.center] < 0) continue;
      if (t.nbrs.some((n) => n >= 0 && map[n] < 0)) continue;
      m.tetra.push({ center: map[t.center], nbrs: t.nbrs.map((n) => n < 0 ? -1 : map[n]), ccw: t.ccw });
    }
    for (const d of this.dbStereo) {
      if (bmap[d.bond] < 0 || map[d.a] < 0 || map[d.b] < 0) continue;
      m.dbStereo.push({ bond: bmap[d.bond], a: map[d.a], b: map[d.b], cis: d.cis });
    }
    m.props = { ...this.props };
    m.name = this.name;
    return { mol: m, map };
  }
  /** Removes atoms (and incident bonds) in place; returns old→new index map. */
  removeAtoms(remove) {
    const rm = new Set(remove);
    const keep = [];
    for (let i = 0; i < this.atoms.length; i++) if (!rm.has(i)) keep.push(i);
    const { mol, map } = this.subset(keep);
    this.atoms = mol.atoms;
    this.bonds = mol.bonds;
    this.tetra = mol.tetra;
    this.dbStereo = mol.dbStereo;
    this._adj = null;
    return map;
  }
  /** Appends another molecule; returns index offset of the appended atoms. */
  append(other) {
    const off = this.atoms.length;
    const boff = this.bonds.length;
    let maxId = this.atoms.reduce((m, a) => Math.max(m, a.id), 0);
    for (const a of other.atoms) this.atoms.push({ ...a, id: ++maxId });
    let maxBid = this.bonds.reduce((m, b) => Math.max(m, b.id), 0);
    for (const b of other.bonds) this.bonds.push({ ...b, a: b.a + off, b: b.b + off, id: ++maxBid });
    for (const t of other.tetra)
      this.tetra.push({ center: t.center + off, nbrs: t.nbrs.map((n) => n < 0 ? -1 : n + off), ccw: t.ccw });
    for (const d of other.dbStereo) this.dbStereo.push({ bond: d.bond + boff, a: d.a + off, b: d.b + off, cis: d.cis });
    this._adj = null;
    return off;
  }
  bbox() {
    let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
    for (const a of this.atoms) {
      minX = Math.min(minX, a.x);
      maxX = Math.max(maxX, a.x);
      minY = Math.min(minY, a.y);
      maxY = Math.max(maxY, a.y);
    }
    if (!this.atoms.length) return { minX: 0, minY: 0, maxX: 0, maxY: 0 };
    return { minX, minY, maxX, maxY };
  }
  translate(dx, dy) {
    for (const a of this.atoms) {
      a.x += dx;
      a.y += dy;
    }
  }
};

// ../../../../../../../home/user/Chemwrite/src/chem/rings.ts
function cyclicBonds(mol) {
  const n = mol.atoms.length;
  const disc = new Array(n).fill(-1);
  const low = new Array(n).fill(0);
  const isBridge = new Array(mol.bonds.length).fill(false);
  let t = 0;
  for (let s = 0; s < n; s++) {
    if (disc[s] >= 0) continue;
    const stack = [[s, -1, 0]];
    disc[s] = low[s] = t++;
    while (stack.length) {
      const top = stack[stack.length - 1];
      const [v, pb] = top;
      const adj = mol.adj[v];
      if (top[2] < adj.length) {
        const bi = adj[top[2]++];
        if (bi === pb) continue;
        const w = mol.other(bi, v);
        if (disc[w] < 0) {
          disc[w] = low[w] = t++;
          stack.push([w, bi, 0]);
        } else {
          low[v] = Math.min(low[v], disc[w]);
        }
      } else {
        stack.pop();
        if (stack.length) {
          const u = stack[stack.length - 1][0];
          low[u] = Math.min(low[u], low[v]);
          if (low[v] > disc[u]) isBridge[pb] = true;
        }
      }
    }
  }
  return isBridge.map((b) => !b);
}
function perceiveRings(mol) {
  const nA = mol.atoms.length;
  const nB = mol.bonds.length;
  const bondInRing = cyclicBonds(mol);
  const inRing = new Array(nA).fill(false);
  mol.bonds.forEach((b, i) => {
    if (bondInRing[i]) {
      inRing[b.a] = true;
      inRing[b.b] = true;
    }
  });
  const cadj = mol.atoms.map(() => []);
  let cyclicEdgeCount = 0;
  mol.bonds.forEach((b, i) => {
    if (!bondInRing[i]) return;
    cadj[b.a].push(i);
    cadj[b.b].push(i);
    cyclicEdgeCount++;
  });
  const ringAtoms = [];
  for (let i = 0; i < nA; i++) if (inRing[i]) ringAtoms.push(i);
  const comp = new Array(nA).fill(-1);
  let nComp = 0;
  for (const s of ringAtoms) {
    if (comp[s] >= 0) continue;
    const st = [s];
    comp[s] = nComp;
    while (st.length) {
      const v = st.pop();
      for (const bi of cadj[v]) {
        const w = mol.other(bi, v);
        if (comp[w] < 0) {
          comp[w] = nComp;
          st.push(w);
        }
      }
    }
    nComp++;
  }
  const nRingsWanted = cyclicEdgeCount - ringAtoms.length + nComp;
  const rings = [];
  const ringBonds = [];
  if (nRingsWanted > 0) {
    const words = Math.ceil(nB / 32);
    const candidates = /* @__PURE__ */ new Map();
    for (const v of ringAtoms) {
      const dist = /* @__PURE__ */ new Map();
      const parentBond = /* @__PURE__ */ new Map();
      dist.set(v, 0);
      const q = [v];
      for (let qi = 0; qi < q.length; qi++) {
        const u = q[qi];
        for (const bi of cadj[u]) {
          const w = mol.other(bi, u);
          if (!dist.has(w)) {
            dist.set(w, dist.get(u) + 1);
            parentBond.set(w, bi);
            q.push(w);
          }
        }
      }
      const pathTo = (x) => {
        const atoms = [x];
        const bonds = [];
        let c = x;
        while (c !== v) {
          const pb = parentBond.get(c);
          bonds.push(pb);
          c = mol.other(pb, c);
          atoms.push(c);
        }
        return { atoms: atoms.reverse(), bonds: bonds.reverse() };
      };
      for (let bi = 0; bi < nB; bi++) {
        if (!bondInRing[bi]) continue;
        const { a: x, b: y } = mol.bonds[bi];
        if (!dist.has(x) || !dist.has(y)) continue;
        if (parentBond.get(x) === bi || parentBond.get(y) === bi) continue;
        const dx = dist.get(x);
        const dy = dist.get(y);
        if (Math.abs(dx - dy) > 1) continue;
        const px = pathTo(x);
        const py = pathTo(y);
        const setX = new Set(px.atoms);
        let ok = true;
        for (let k = 1; k < py.atoms.length; k++) if (setX.has(py.atoms[k])) {
          ok = false;
          break;
        }
        if (!ok) continue;
        const atoms = [...px.atoms, ...py.atoms.slice(1).reverse()];
        const bonds = [...px.bonds, bi, ...py.bonds.slice().reverse()];
        if (atoms.length < 3) continue;
        const key = [...bonds].sort((p, q2) => p - q2).join(",");
        if (candidates.has(key)) continue;
        const vec = new Uint32Array(words);
        for (const b of bonds) vec[b >>> 5] |= 1 << (b & 31);
        candidates.set(key, { atoms, bonds, vec });
      }
    }
    const sorted = [...candidates.values()].sort((p, q2) => p.atoms.length - q2.atoms.length);
    const basis = [];
    const lowestBit = (v) => {
      for (let w = 0; w < v.length; w++) if (v[w]) return w * 32 + (31 - Math.clz32(v[w] & -v[w]));
      return -1;
    };
    for (const c of sorted) {
      if (rings.length >= nRingsWanted) break;
      const v = c.vec.slice();
      let changed = true;
      while (changed) {
        changed = false;
        const p2 = lowestBit(v);
        if (p2 < 0) break;
        for (const bv of basis) {
          if (bv.pivot === p2) {
            for (let w = 0; w < v.length; w++) v[w] ^= bv.vec[w];
            changed = true;
            break;
          }
        }
      }
      const p = lowestBit(v);
      if (p < 0) continue;
      basis.push({ vec: v, pivot: p });
      rings.push(c.atoms);
      ringBonds.push(c.bonds);
    }
  }
  const atomRings = mol.atoms.map(() => []);
  const bondRings = mol.bonds.map(() => []);
  rings.forEach((r, k) => {
    for (const a of r) atomRings[a].push(k);
    for (const b of ringBonds[k]) bondRings[b].push(k);
  });
  const parent = rings.map((_, i) => i);
  const find = (x) => parent[x] === x ? x : parent[x] = find(parent[x]);
  for (const list of atomRings) {
    for (let k = 1; k < list.length; k++) {
      const a = find(list[0]);
      const b = find(list[k]);
      if (a !== b) parent[a] = b;
    }
  }
  const sysMap = /* @__PURE__ */ new Map();
  rings.forEach((_, i) => {
    const r = find(i);
    if (!sysMap.has(r)) sysMap.set(r, []);
    sysMap.get(r).push(i);
  });
  return { rings, ringBonds, atomRings, bondRings, systems: [...sysMap.values()], inRing, bondInRing };
}

// ../../../../../../../home/user/Chemwrite/src/chem/valence.ts
function bondValence(order, style) {
  if (style === "hbond" || style === "dative") return 0;
  return order;
}
function bondOrderSum(mol, i) {
  let s = 0;
  for (const bi of mol.adj[i]) {
    const b = mol.bonds[bi];
    s += bondValence(b.order, b.style);
  }
  return s;
}
function chargedValences(el, charge) {
  const e = element(el);
  if (!e) return [];
  if (el === "H") return charge === 0 ? [1] : [0];
  const g = e.group;
  if (g >= 13 && g <= 18) {
    const eff = g - charge;
    if (eff < 13) return [Math.max(0, eff - 10)];
    if (eff > 18) return [0];
    return allowedValences(eff, e.period);
  }
  if (g === 1 || g === 2) return [Math.max(0, g - Math.abs(charge))];
  return [];
}
function implicitH(mol, i) {
  const a = mol.atoms[i];
  if (a.hCount !== void 0 && a.hCount !== null) return a.hCount;
  if (a.abbrev) return 0;
  if (!IMPLICIT_H_ELEMENTS.has(a.el)) return 0;
  const used = bondOrderSum(mol, i) + (a.radical ?? 0);
  const vals = chargedValences(a.el, a.charge);
  if (!vals.length) return 0;
  const u = Math.round(used * 2) / 2;
  for (const v of vals) {
    if (v >= u - 1e-6) return Math.max(0, Math.floor(v - u + 1e-6));
  }
  return 0;
}

// ../../../../../../../home/user/Chemwrite/src/chem/aromaticity.ts
var LONE_PAIR_DONORS = /* @__PURE__ */ new Set(["N", "O", "S", "Se", "P", "Te", "As"]);
var ELECTRONEGATIVE = /* @__PURE__ */ new Set(["O", "N", "S", "Se"]);
function piElectrons(mol, i, sysAtoms) {
  const a = mol.atoms[i];
  if (a.abbrev) return -1;
  let dblInSys = 0;
  let dblExoEN = 0;
  let dblExoOther = 0;
  let triple = 0;
  let aromaticBonds = 0;
  for (const bi of mol.adj[i]) {
    const b = mol.bonds[bi];
    const j = mol.other(bi, i);
    if (b.order === 2) {
      if (sysAtoms.has(j)) dblInSys++;
      else if (ELECTRONEGATIVE.has(mol.atoms[j].el)) dblExoEN++;
      else dblExoOther++;
    } else if (b.order === 3) triple++;
    else if (b.order === 1.5) aromaticBonds++;
  }
  if (triple) return -1;
  if (dblExoOther) return -1;
  if (dblInSys > 1) return -1;
  if (aromaticBonds >= 2 && dblInSys === 0) {
    if (a.el === "C" || a.el === "N" || a.el === "B") return 1;
    return 2;
  }
  if (dblInSys === 1) return 1;
  if (dblExoEN === 1) return 0;
  const deg = mol.degree(i) + implicitH(mol, i);
  if (a.el === "C") {
    if (a.charge === -1) return 2;
    if (a.charge === 1) return 0;
    return -1;
  }
  if (a.el === "B" && a.charge === 0) return 0;
  if (LONE_PAIR_DONORS.has(a.el)) {
    if (a.charge > 0) return -1;
    if (a.el === "N" || a.el === "P" || a.el === "As") return deg <= 3 ? 2 : -1;
    return deg <= 2 || a.charge < 0 ? 2 : -1;
  }
  return -1;
}
function isHuckel(n) {
  return n >= 2 && (n - 2) % 4 === 0;
}
function perceiveAromaticity(mol, rings) {
  const info = rings ?? perceiveRings(mol);
  const atoms = new Array(mol.atoms.length).fill(false);
  const bonds = new Array(mol.bonds.length).fill(false);
  for (const system of info.systems) {
    const sysAtoms = /* @__PURE__ */ new Set();
    for (const r of system) for (const a of info.rings[r]) sysAtoms.add(a);
    const pi = /* @__PURE__ */ new Map();
    for (const a of sysAtoms) pi.set(a, piElectrons(mol, a, sysAtoms));
    const ringOK = (atomList) => atomList.every((a) => pi.get(a) >= 0);
    const ringSum = (atomList) => atomList.reduce((s, a) => s + pi.get(a), 0);
    const aromaticRings = /* @__PURE__ */ new Set();
    for (const r of system) {
      const ring = info.rings[r];
      if (ring.length > 24) continue;
      if (ringOK(ring) && isHuckel(ringSum(ring))) aromaticRings.add(r);
    }
    if (system.length > 1) {
      for (let p = 0; p < system.length; p++) {
        for (let q = p + 1; q < system.length; q++) {
          const r1 = system[p], r2 = system[q];
          if (aromaticRings.has(r1) && aromaticRings.has(r2)) continue;
          const shared = info.ringBonds[r1].filter((b) => info.ringBonds[r2].includes(b));
          if (shared.length !== 1) continue;
          const env = /* @__PURE__ */ new Set([...info.rings[r1], ...info.rings[r2]]);
          const list = [...env];
          if (ringOK(list) && isHuckel(ringSum(list))) {
            aromaticRings.add(r1);
            aromaticRings.add(r2);
          }
        }
      }
    }
    for (const r of aromaticRings) {
      for (const a of info.rings[r]) atoms[a] = true;
      for (const b of info.ringBonds[r]) bonds[b] = true;
    }
  }
  return { atoms, bonds, rings: info };
}
function kekulize(mol, aromaticAtoms, aromaticBonds) {
  const n = mol.atoms.length;
  const need = new Array(n).fill(false);
  for (let i = 0; i < n; i++) {
    if (!aromaticAtoms[i]) continue;
    const a = mol.atoms[i];
    let sigma = 0;
    let exoDouble = 0;
    let aroCount = 0;
    for (const bi of mol.adj[i]) {
      const b = mol.bonds[bi];
      if (aromaticBonds[bi]) {
        aroCount++;
        sigma += 1;
      } else {
        sigma += b.order;
        if (b.order === 2) exoDouble++;
      }
    }
    const h = a.hCount ?? 0;
    const vals = chargedValences(a.el, a.charge);
    const used = sigma + h + (a.radical ?? 0);
    let v = vals.find((x) => x >= used) ?? vals[vals.length - 1] ?? 0;
    if (aroCount >= 1 && v - used >= 1) {
      if ((a.el === "S" || a.el === "Se" || a.el === "O" || a.el === "Te") && used >= 2) need[i] = false;
      else need[i] = true;
    }
    if (exoDouble) need[i] = false;
  }
  const candBonds = [];
  aromaticBonds.forEach((f, bi) => {
    if (f) {
      mol.bonds[bi].order = 1;
      const b = mol.bonds[bi];
      if (need[b.a] && need[b.b]) candBonds.push(bi);
    }
  });
  const matched = new Array(n).fill(-1);
  const order = [];
  for (let i = 0; i < n; i++) if (need[i]) order.push(i);
  if (order.length % 2 === 1) {
    return fallbackKekulize(mol, aromaticAtoms, aromaticBonds, need, candBonds);
  }
  const opts = (i) => mol.adj[i].filter((bi) => aromaticBonds[bi] && need[mol.other(bi, i)]);
  const ok = matchAll(mol, order, matched, opts);
  if (!ok) return fallbackKekulize(mol, aromaticAtoms, aromaticBonds, need, candBonds);
  applyMatching(mol, matched);
  return true;
}
function applyMatching(mol, matched) {
  for (let i = 0; i < matched.length; i++) {
    const j = matched[i];
    if (j > i) {
      const bi = mol.bondBetween(i, j);
      if (bi >= 0) mol.bonds[bi].order = 2;
    }
  }
}
function matchAll(mol, atoms, matched, opts) {
  let steps = 0;
  const LIMIT = 2e5;
  const rec = () => {
    if (++steps > LIMIT) return false;
    let best = -1;
    let bestOpts = [];
    for (const i of atoms) {
      if (matched[i] >= 0) continue;
      const o = opts(i).filter((bi) => matched[mol.other(bi, i)] < 0);
      if (o.length === 0) return false;
      if (best < 0 || o.length < bestOpts.length) {
        best = i;
        bestOpts = o;
        if (o.length === 1) break;
      }
    }
    if (best < 0) return true;
    for (const bi of bestOpts) {
      const j = mol.other(bi, best);
      matched[best] = j;
      matched[j] = best;
      if (rec()) return true;
      matched[best] = -1;
      matched[j] = -1;
    }
    return false;
  };
  return rec();
}
function fallbackKekulize(mol, aromaticAtoms, aromaticBonds, need, _cand) {
  const flexible = [];
  for (let i = 0; i < mol.atoms.length; i++) {
    const a = mol.atoms[i];
    if (need[i] && (a.el === "N" || a.el === "P") && a.charge === 0 && mol.degree(i) + (a.hCount ?? 0) === 2) flexible.push(i);
  }
  const base = need.slice();
  const tryWith = (drop) => {
    const nd = base.slice();
    for (const d of drop) nd[d] = false;
    const atoms = [];
    for (let i = 0; i < nd.length; i++) if (nd[i]) atoms.push(i);
    if (atoms.length % 2) return false;
    const matched = new Array(mol.atoms.length).fill(-1);
    const opts = (i) => mol.adj[i].filter((bi) => aromaticBonds[bi] && nd[mol.other(bi, i)]);
    if (!matchAll(mol, atoms, matched, opts)) return false;
    applyMatching(mol, matched);
    for (const d of drop) mol.atoms[d].hCount = (mol.atoms[d].hCount ?? 0) + 1;
    return true;
  };
  for (const f of flexible) if (tryWith([f])) return true;
  for (let p = 0; p < flexible.length; p++)
    for (let q = p + 1; q < flexible.length; q++) if (tryWith([flexible[p], flexible[q]])) return true;
  aromaticBonds.forEach((f, bi) => {
    if (f) mol.bonds[bi].order = 1.5;
  });
  void aromaticAtoms;
  return false;
}

// ../../../../../../../home/user/Chemwrite/src/chem/smiles.ts
var SmilesError = class extends Error {
  constructor(msg, pos) {
    super(`${msg} (at position ${pos + 1})`);
    this.pos = pos;
  }
  pos;
};
var ORGANIC = /* @__PURE__ */ new Set(["B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I", "*"]);
var AROMATIC_ORGANIC = /* @__PURE__ */ new Set(["b", "c", "n", "o", "p", "s"]);
var AROMATIC_BRACKET = /* @__PURE__ */ new Set(["b", "c", "n", "o", "p", "s", "se", "as", "te"]);
function parseSmiles(input) {
  const s = input.trim().split(/\s+/)[0];
  const mol = new Mol();
  const aromaticAtom = [];
  const aromaticBond = [];
  const organicAtom = [];
  const nbrOrder = [];
  const chiral = [];
  const bracketH = [];
  const hadPrev = [];
  const bondDirs = [];
  const ringOpen = /* @__PURE__ */ new Map();
  const stack = [];
  let prev = -1;
  let pending = null;
  let i = 0;
  const addBondTo = (a, b, pb) => {
    let order = pb?.order ?? 1;
    let aro = false;
    if (!pb || !pb.explicit) {
      if (aromaticAtom[a] && aromaticAtom[b]) aro = true;
    } else if (pb.aromatic) aro = true;
    if (aro) order = 1;
    const bi = mol.addBond(a, b, order);
    aromaticBond[bi] = aro;
    if (pb?.dir) bondDirs.push({ bond: bi, from: a, to: b, dir: pb.dir });
    return bi;
  };
  const newAtom = (el, aro, organic) => {
    const idx = mol.addAtom({ el });
    aromaticAtom[idx] = aro;
    organicAtom[idx] = organic;
    nbrOrder[idx] = [];
    chiral[idx] = null;
    bracketH[idx] = false;
    hadPrev[idx] = prev >= 0;
    if (prev >= 0) {
      addBondTo(prev, idx, pending);
      nbrOrder[prev].push(idx);
      nbrOrder[idx].push(prev);
    }
    pending = null;
    prev = idx;
    return idx;
  };
  while (i < s.length) {
    const c = s[i];
    if (c === "(") {
      if (prev < 0) throw new SmilesError("Branch without preceding atom", i);
      stack.push(prev);
      i++;
    } else if (c === ")") {
      if (!stack.length) throw new SmilesError("Unmatched )", i);
      prev = stack.pop();
      pending = null;
      i++;
    } else if (c === ".") {
      prev = -1;
      pending = null;
      i++;
    } else if ("-=#$:/\\".includes(c)) {
      const map = {
        "-": { order: 1, explicit: true },
        "=": { order: 2, explicit: true },
        "#": { order: 3, explicit: true },
        "$": { order: 4, explicit: true },
        ":": { order: 1, aromatic: true, explicit: true },
        "/": { order: 1, dir: "/", explicit: true },
        "\\": { order: 1, dir: "\\", explicit: true }
      };
      pending = map[c];
      i++;
    } else if (c === "%" || c >= "0" && c <= "9") {
      let num;
      if (c === "%") {
        if (s[i + 1] === "(") {
          const end = s.indexOf(")", i);
          num = parseInt(s.slice(i + 2, end), 10);
          i = end + 1;
        } else {
          num = parseInt(s.slice(i + 1, i + 3), 10);
          i += 3;
        }
      } else {
        num = +c;
        i++;
      }
      if (prev < 0) throw new SmilesError("Ring closure without atom", i - 1);
      const open = ringOpen.get(num);
      if (open) {
        const pb = pending ?? open.bond;
        let bi;
        if (pending && pending.dir) {
          bi = addBondTo(prev, open.atom, pending);
        } else if (open.bond && open.bond.dir) {
          bi = addBondTo(open.atom, prev, open.bond);
        } else {
          bi = addBondTo(open.atom, prev, pb);
        }
        void bi;
        const slotIdx = nbrOrder[open.atom].indexOf(open.slot);
        nbrOrder[open.atom][slotIdx] = prev;
        nbrOrder[prev].push(open.atom);
        ringOpen.delete(num);
      } else {
        const slot = { ring: num };
        nbrOrder[prev].push(slot);
        ringOpen.set(num, { atom: prev, bond: pending, slot });
      }
      pending = null;
    } else if (c === "[") {
      const end = s.indexOf("]", i);
      if (end < 0) throw new SmilesError("Unclosed [", i);
      const body = s.slice(i + 1, end);
      const m = /^(\d+)?([A-Z][a-z]?|[a-z][a-z]?|\*)(@@|@(?:TH[12]|AL[12]|SP[123]|TB\d+|OH\d+)?)?(H\d*)?([+-]+\d*|[+-]\d+)?(?::(\d+))?$/.exec(body);
      if (!m) throw new SmilesError(`Cannot parse bracket atom [${body}]`, i);
      let sym = m[2];
      let aro = false;
      if (sym !== "*" && sym[0] === sym[0].toLowerCase()) {
        if (!AROMATIC_BRACKET.has(sym)) throw new SmilesError(`Unknown aromatic atom ${sym}`, i);
        aro = true;
        sym = sym[0].toUpperCase() + sym.slice(1);
      }
      if (sym !== "*" && !BY_SYMBOL.has(sym)) {
        throw new SmilesError(`Unknown element ${sym}`, i);
      }
      const idx = newAtom(sym === "*" ? "*" : sym, aro, false);
      const atom = mol.atoms[idx];
      if (m[1]) atom.isotope = +m[1];
      if (m[3]) chiral[idx] = m[3].startsWith("@@") ? "@@" : m[3] === "@" || m[3] === "@TH1" ? "@" : m[3] === "@TH2" ? "@@" : null;
      const hTok = m[4];
      atom.hCount = hTok ? hTok.length > 1 ? +hTok.slice(1) : 1 : 0;
      bracketH[idx] = !!hTok && atom.hCount > 0;
      if (m[5]) {
        const ch = m[5];
        const sign = ch[0] === "+" ? 1 : -1;
        if (/^[+-]\d+$/.test(ch)) atom.charge = sign * +ch.slice(1);
        else atom.charge = sign * ch.length;
      }
      if (m[6]) atom.map = +m[6];
      i = end + 1;
    } else {
      let sym = "";
      if (c === "C" && s[i + 1] === "l") sym = "Cl";
      else if (c === "B" && s[i + 1] === "r") sym = "Br";
      else sym = c;
      if (ORGANIC.has(sym)) {
        newAtom(sym, false, true);
        i += sym.length;
      } else if (AROMATIC_ORGANIC.has(c)) {
        newAtom(c.toUpperCase(), true, true);
        i++;
      } else {
        throw new SmilesError(`Unexpected character '${c}'`, i);
      }
    }
  }
  if (stack.length) throw new SmilesError("Unclosed branch", s.length - 1);
  if (ringOpen.size) throw new SmilesError(`Unclosed ring ${[...ringOpen.keys()][0]}`, s.length - 1);
  for (let a = 0; a < mol.atoms.length; a++) {
    if (!organicAtom[a] || mol.atoms[a].el === "*") {
      if (mol.atoms[a].el === "*") mol.atoms[a].hCount = 0;
      continue;
    }
    let sum = 0;
    for (const bi of mol.adj[a]) sum += aromaticBond[bi] ? 1 : mol.bonds[bi].order;
    const vals = chargedValences(mol.atoms[a].el, 0);
    if (aromaticAtom[a]) {
      const v = vals[0] ?? 0;
      mol.atoms[a].hCount = Math.max(0, v - sum - 1);
    } else {
      const v = vals.find((x) => x >= sum);
      mol.atoms[a].hCount = v === void 0 ? 0 : v - sum;
    }
  }
  if (aromaticBond.some((x) => x)) {
    kekulize(mol, aromaticAtom, aromaticBond);
  }
  for (let a = 0; a < mol.atoms.length; a++) {
    const ch = chiral[a];
    if (!ch) continue;
    const order = nbrOrder[a].map((x) => typeof x === "number" ? x : -1);
    const h = mol.atoms[a].hCount ?? 0;
    if (h === 1 || order.length === 3 && h === 0) {
      const pos = hadPrev[a] ? 1 : 0;
      order.splice(pos, 0, -1);
    }
    if (order.length !== 4) continue;
    mol.tetra.push({ center: a, nbrs: order, ccw: ch === "@" });
  }
  if (bondDirs.length) {
    const dirOf = (center, nbr) => {
      for (const d of bondDirs) {
        if (d.from === center && d.to === nbr) return d.dir === "/" ? "up" : "down";
        if (d.to === center && d.from === nbr) return d.dir === "/" ? "down" : "up";
      }
      return null;
    };
    mol.bonds.forEach((b, bi) => {
      if (b.order !== 2) return;
      let ra = -1, da = null;
      for (const n of mol.neighbors(b.a)) {
        if (n === b.b) continue;
        const d = dirOf(b.a, n);
        if (d) {
          ra = n;
          da = d;
          break;
        }
      }
      let rb = -1, db = null;
      for (const n of mol.neighbors(b.b)) {
        if (n === b.a) continue;
        const d = dirOf(b.b, n);
        if (d) {
          rb = n;
          db = d;
          break;
        }
      }
      if (ra >= 0 && rb >= 0) mol.dbStereo.push({ bond: bi, a: ra, b: rb, cis: da === db });
    });
  }
  for (let a = 0; a < mol.atoms.length; a++) {
    const at = mol.atoms[a];
    const hc = at.hCount;
    if (hc === void 0) continue;
    delete at.hCount;
    if (implicitH(mol, a) !== hc) at.hCount = hc;
  }
  return mol;
}

// ../../../../../../../home/user/Chemwrite/src/chem/3d/hydrogens.ts
function addExplicitHydrogens(mol) {
  const out = mol.clone();
  const n = mol.atoms.length;
  const counts = mol.atoms.map((_, i) => implicitH(mol, i));
  const firstH = new Array(n).fill(-1);
  let maxId = out.atoms.reduce((m, a) => Math.max(m, a.id), 0);
  let maxBid = out.bonds.reduce((m, b) => Math.max(m, b.id), 0);
  for (let i = 0; i < n; i++) {
    const a = out.atoms[i];
    const h = counts[i];
    for (let k = 0; k < h; k++) {
      const hi = out.atoms.length;
      out.atoms.push({ id: ++maxId, el: "H", x: a.x, y: a.y, z: a.z ?? 0, charge: 0 });
      out.bonds.push({ id: ++maxBid, a: i, b: hi, order: 1, style: "plain" });
      if (k === 0) firstH[i] = hi;
    }
    if (h > 0 || a.hCount !== void 0) a.hCount = 0;
  }
  out.invalidate();
  out.tetra = out.tetra.map((t) => ({
    center: t.center,
    nbrs: t.nbrs.map((v) => v < 0 && firstH[t.center] >= 0 ? firstH[t.center] : v),
    ccw: t.ccw
  }));
  return out;
}

// ../../../../../../../home/user/Chemwrite/src/chem/3d/uffParams.ts
var RAW2 = `
H_       0.354  180     2.886  0.044  12      0.712  0      0     4.528
H_b      0.460  83.5    2.886  0.044  12      0.712  0      0     4.528
He4+4    0.849  90      2.362  0.056  15.24   0.098  0      0     9.66
Li       1.336  180     2.451  0.025  12      1.026  0      2     3.006
Be3+2    1.074  109.47  2.745  0.085  12      1.565  0      2     4.877
B_3      0.838  109.47  4.083  0.180  12.052  1.755  0      2     5.11
B_2      0.828  120     4.083  0.180  12.052  1.755  0      2     5.11
C_3      0.757  109.47  3.851  0.105  12.73   1.912  2.119  2     5.343
C_R      0.729  120     3.851  0.105  12.73   1.912  0      2     5.343
C_2      0.732  120     3.851  0.105  12.73   1.912  0      2     5.343
C_1      0.706  180     3.851  0.105  12.73   1.912  0      2     5.343
N_3      0.700  106.7   3.660  0.069  13.407  2.544  0.45   2     6.899
N_R      0.699  120     3.660  0.069  13.407  2.544  0      2     6.899
N_2      0.685  111.2   3.660  0.069  13.407  2.544  0      2     6.899
N_1      0.656  180     3.660  0.069  13.407  2.544  0      2     6.899
O_3      0.658  104.51  3.500  0.060  14.085  2.300  0.018  2     8.741
O_3_z    0.528  146     3.500  0.060  14.085  2.300  0.018  2     8.741
O_R      0.680  110     3.500  0.060  14.085  2.300  0      2     8.741
O_2      0.634  120     3.500  0.060  14.085  2.300  0      2     8.741
O_1      0.639  180     3.500  0.060  14.085  2.300  0      2     8.741
F_       0.668  180     3.364  0.050  14.762  1.735  0      2     10.874
Ne4+4    0.920  90      3.243  0.042  15.44   0.194  0      2     11.04
Na       1.539  180     2.983  0.030  12      1.081  0      1.25  2.843
Mg3+2    1.421  109.47  3.021  0.111  12      1.787  0      1.25  3.951
Al3      1.244  109.47  4.499  0.505  11.278  1.792  0      1.25  4.06
Si3      1.117  109.47  4.295  0.402  12.175  2.323  1.225  1.25  4.168
P_3+3    1.101  93.8    4.147  0.305  13.072  2.863  2.4    1.25  5.463
P_3+5    1.056  109.47  4.147  0.305  13.072  2.863  2.4    1.25  5.463
P_3+q    1.056  109.47  4.147  0.305  13.072  2.863  2.4    1.25  5.463
S_3+2    1.064  92.1    4.035  0.274  13.969  2.703  0.484  1.25  6.928
S_3+4    1.049  103.2   4.035  0.274  13.969  2.703  0.484  1.25  6.928
S_3+6    1.027  109.47  4.035  0.274  13.969  2.703  0.484  1.25  6.928
S_R      1.077  92.2    4.035  0.274  13.969  2.703  0      1.25  6.928
S_2      0.854  120     4.035  0.274  13.969  2.703  0      1.25  6.928
Cl       1.044  180     3.947  0.227  14.866  2.348  0      1.25  8.564
Ar4+4    1.032  90      3.868  0.185  15.763  0.300  0      1.25  9.465
K_       1.953  180     3.812  0.035  12      1.165  0      0.7   2.421
Ca6+2    1.761  90      3.399  0.238  12      2.141  0      0.7   3.231
Sc3+3    1.513  109.47  3.295  0.019  12      2.592  0      0.7   3.395
Ti3+4    1.412  109.47  3.175  0.017  12      2.659  0      0.7   3.47
V_3+5    1.402  109.47  3.144  0.016  12      2.679  0      0.7   3.65
Cr6+3    1.345  90      3.023  0.015  12      2.463  0      0.7   3.415
Mn6+2    1.382  90      2.961  0.013  12      2.430  0      0.7   3.325
Fe3+2    1.270  109.47  2.912  0.013  12      2.430  0      0.7   3.76
Fe6+2    1.335  90      2.912  0.013  12      2.430  0      0.7   3.76
Co6+3    1.241  90      2.872  0.014  12      2.430  0      0.7   4.105
Ni4+2    1.164  90      2.834  0.015  12      2.430  0      0.7   4.465
Cu3+1    1.302  109.47  3.495  0.005  12      1.756  0      0.7   4.2
Zn3+2    1.193  109.47  2.763  0.124  12      1.308  0      0.7   5.106
Ga3+3    1.260  109.47  4.383  0.415  11      1.821  0      0.7   3.641
Ge3      1.197  109.47  4.280  0.379  12      2.789  0.701  0.7   4.051
As3+3    1.211  92.1    4.230  0.309  13      2.864  1.5    0.7   5.188
Se3+2    1.190  90.6    4.205  0.291  14      2.764  0.335  0.7   6.428
Br       1.192  180     4.189  0.251  15      2.519  0      0.7   7.79
Kr4+4    1.147  90      4.141  0.220  16      0.452  0      0.7   8.505
Rb       2.260  180     4.114  0.040  12      1.592  0      0.2   2.331
Sr6+2    2.052  90      3.641  0.235  12      2.449  0      0.2   3.024
Y_3+3    1.698  109.47  3.345  0.072  12      3.257  0      0.2   3.83
Zr3+4    1.564  109.47  3.124  0.069  12      3.667  0      0.2   3.4
Nb3+5    1.473  109.47  3.165  0.059  12      3.618  0      0.2   3.55
Mo6+6    1.467  90      3.052  0.056  12      3.400  0      0.2   3.465
Tc6+5    1.322  90      2.998  0.048  12      3.400  0      0.2   3.29
Ru6+2    1.478  90      2.963  0.056  12      3.400  0      0.2   3.575
Rh6+3    1.332  90      2.929  0.053  12      3.500  0      0.2   3.975
Pd4+2    1.338  90      2.899  0.048  12      3.210  0      0.2   4.32
Ag1+1    1.386  180     3.148  0.036  12      1.956  0      0.2   4.436
Cd3+2    1.403  109.47  2.848  0.228  12      1.650  0      0.2   5.034
In3+3    1.459  109.47  4.463  0.599  11      2.070  0      0.2   3.506
Sn3      1.398  109.47  4.392  0.567  12      2.961  0.199  0.2   3.987
Sb3+3    1.407  91.6    4.420  0.449  13      2.704  1.1    0.2   4.899
Te3+2    1.386  90.25   4.470  0.398  14      2.882  0.3    0.2   5.816
I_       1.382  180     4.500  0.339  15      2.650  0      0.2   6.822
Xe4+4    1.267  90      4.404  0.332  12      0.556  0      0.2   7.595
Cs       2.570  180     4.517  0.045  12      1.573  0      0.1   2.183
Ba6+2    2.277  90      3.703  0.364  12      2.727  0      0.1   2.814
Hf3+4    1.611  109.47  3.141  0.072  12      3.921  0      0.1   3.4
W_6+6    1.392  90      3.069  0.067  12      3.700  0      0.1   4.63
Re6+5    1.372  90      2.954  0.066  12      3.700  0      0.1   3.96
Os6+6    1.372  90      3.120  0.037  12      3.700  0      0.1   5.14
Ir6+3    1.371  90      2.840  0.073  12      3.731  0      0.1   5.0
Pt4+2    1.364  90      2.754  0.080  12      3.382  0      0.1   4.79
Au4+3    1.262  90      3.293  0.039  12      2.625  0      0.1   4.894
Hg1+2    1.340  180     2.705  0.385  12      1.750  0      0.1   6.27
Tl3+3    1.867  120     4.347  0.680  11      2.300  0      0.1   3.335
Pb3      1.459  109.47  4.297  0.663  12      2.461  0.1    0.1   3.9
Bi3+3    1.512  90      4.370  0.518  13      2.581  1.0    0.1   4.264
`;
var UFF_PARAMS = /* @__PURE__ */ new Map();
for (const line of RAW2.trim().split("\n")) {
  const p = line.trim().split(/\s+/);
  UFF_PARAMS.set(p[0], {
    label: p[0],
    r1: +p[1],
    theta0: +p[2],
    x1: +p[3],
    D1: +p[4],
    zeta: +p[5],
    Z1: +p[6],
    Vi: +p[7],
    Uj: +p[8],
    Xi: +p[9]
  });
}
function defaultLabelFor(el) {
  for (const key of [el, el + "_", el + "3"]) if (UFF_PARAMS.has(key)) return key;
  for (const key of UFF_PARAMS.keys()) {
    if (key.startsWith(el) && /^[0-9_]/.test(key.slice(el.length))) return key;
  }
  return null;
}
function genericParams(el) {
  const e = element(el);
  const r = e?.covRadius && e.covRadius > 0 ? e.covRadius : 0.76;
  const dBlock = !!e && (e.group >= 3 && e.group <= 12 || e.group === 0);
  return {
    label: (e ? el : "X") + "_g",
    r1: r,
    theta0: dBlock ? 90 : 109.47,
    x1: 1.8 * r + 2.2,
    D1: 0.05,
    zeta: 12,
    Z1: 2,
    Vi: 0,
    Uj: 0.1,
    Xi: e && e.en > 0 ? 2.1 * e.en : 4
  };
}

// ../../../../../../../home/user/Chemwrite/src/chem/3d/uffTyping.ts
var GROUP6 = /* @__PURE__ */ new Set([8, 16, 34, 52, 84]);
var SP3_MAIN_GROUP = /* @__PURE__ */ new Set(["F", "Cl", "Br", "I", "Si", "Ge", "Sn", "Pb", "As", "Se", "Te", "Sb", "Bi", "Al", "Ga", "In"]);
var isGroup6 = (el) => GROUP6.has(atomicNumber(el));
function isCovalent(order, style) {
  return order > 0 && style !== "hbond";
}
function typeUFF(mol) {
  const n = mol.atoms.length;
  const rings = perceiveRings(mol);
  const aro = perceiveAromaticity(mol, rings);
  const nbrs = mol.atoms.map(() => []);
  const isArBond = mol.bonds.map((b, bi) => aro.bonds[bi] || b.order === 1.5);
  mol.bonds.forEach((b) => {
    if (!isCovalent(b.order, b.style)) return;
    nbrs[b.a].push(b.b);
    nbrs[b.b].push(b.a);
  });
  const nDouble = new Int8Array(n), nTriple = new Int8Array(n), nArom = new Int8Array(n);
  const vsum = new Float64Array(n);
  mol.bonds.forEach((b, bi) => {
    if (!isCovalent(b.order, b.style)) return;
    for (const a of [b.a, b.b]) {
      if (isArBond[bi]) {
        nArom[a]++;
        vsum[a] += 1.5;
      } else if (b.order >= 3) {
        nTriple[a]++;
        vsum[a] += 3;
      } else if (b.order === 2) {
        nDouble[a]++;
        vsum[a] += 2;
      } else vsum[a] += b.order;
    }
  });
  const hasPi = (j) => nDouble[j] + nTriple[j] + nArom[j] > 0;
  const conjugated = (i) => nbrs[i].some((j) => ["C", "N", "O", "B"].includes(mol.atoms[j].el) && hasPi(j));
  const labels = new Array(n);
  const hyb = new Int8Array(n);
  for (let i = 0; i < n; i++) {
    const a = mol.atoms[i];
    const deg = nbrs[i].length;
    const arom = aro.atoms[i] || nArom[i] >= 2;
    let label = "";
    let h = 3;
    switch (a.el) {
      case "H":
        label = deg >= 2 ? "H_b" : "H_";
        h = 0;
        break;
      case "C":
        if (nTriple[i] || nDouble[i] >= 2) {
          label = "C_1";
          h = 1;
        } else if (arom) {
          label = "C_R";
          h = 2;
        } else if (nDouble[i] || nArom[i]) {
          label = "C_2";
          h = 2;
        } else if (deg === 3 && (a.charge > 0 || (a.radical ?? 0) > 0)) {
          label = "C_2";
          h = 2;
        } else label = "C_3";
        break;
      case "N":
        if (nTriple[i] || nDouble[i] >= 2) {
          label = "N_1";
          h = 1;
        } else if (arom) {
          label = "N_R";
          h = 2;
        } else if (nDouble[i] || nArom[i]) {
          label = deg >= 3 ? "N_R" : "N_2";
          h = 2;
        } else if (deg === 3 && a.charge === 0 && conjugated(i)) {
          label = "N_R";
          h = 2;
        } else label = "N_3";
        break;
      case "O":
        if (nTriple[i]) {
          label = "O_1";
          h = 1;
        } else if (nDouble[i]) {
          label = "O_2";
          h = 2;
        } else if (arom) {
          label = "O_R";
          h = 2;
        } else if (deg === 1 && a.charge < 0 && conjugated(i)) {
          label = "O_2";
          h = 2;
        } else if (deg === 2 && conjugated(i)) {
          label = "O_R";
          h = 2;
        } else label = "O_3";
        break;
      case "S":
        if (arom) {
          label = "S_R";
          h = 2;
        } else if (deg === 1 && nDouble[i]) {
          label = "S_2";
          h = 2;
        } else if (deg >= 4 || vsum[i] >= 6) label = "S_3+6";
        else if (deg === 3 || vsum[i] >= 4) label = "S_3+4";
        else label = "S_3+2";
        break;
      case "P":
        if (deg >= 4 || vsum[i] >= 5) label = a.charge > 0 && !nDouble[i] ? "P_3+q" : "P_3+5";
        else label = "P_3+3";
        break;
      case "B":
        if (deg >= 4) label = "B_3";
        else {
          label = "B_2";
          h = 2;
        }
        break;
      default:
        label = defaultLabelFor(a.el) ?? "";
        h = SP3_MAIN_GROUP.has(a.el) ? 3 : 0;
    }
    labels[i] = label;
    hyb[i] = h;
  }
  const params = labels.map((l, i) => {
    const p = l ? UFF_PARAMS.get(l) : void 0;
    if (p) return p;
    const g = genericParams(mol.atoms[i].el);
    labels[i] = g.label;
    return g;
  });
  const bondOrder = new Float64Array(mol.bonds.length);
  const isCarbonylC = (c) => mol.atoms[c].el === "C" && hyb[c] === 2 && nbrs[c].some((o) => mol.atoms[o].el === "O" && labels[o] === "O_2" && mol.bonds[mol.bondBetween(c, o)].order === 2);
  mol.bonds.forEach((b, bi) => {
    if (!isCovalent(b.order, b.style)) {
      bondOrder[bi] = 0;
      return;
    }
    if (isArBond[bi]) {
      bondOrder[bi] = 1.5;
      return;
    }
    if (b.order === 1) {
      const [c, nn] = mol.atoms[b.a].el === "C" ? [b.a, b.b] : [b.b, b.a];
      if (mol.atoms[nn].el === "N" && (labels[nn] === "N_R" || labels[nn] === "N_2") && isCarbonylC(c)) {
        bondOrder[bi] = 1.41;
        return;
      }
    }
    bondOrder[bi] = Math.max(1, Math.min(4, b.order));
  });
  return { labels, params, hyb, bondOrder, aromaticAtom: aro.atoms, rings, nbrs };
}
function uffBondLength(order, p1, p2) {
  const ri = p1.r1, rj = p2.r1;
  const rBO = -0.1332 * (ri + rj) * Math.log(order);
  const sx = Math.sqrt(p1.Xi) - Math.sqrt(p2.Xi);
  const rEN = ri * rj * sx * sx / (p1.Xi * ri + p2.Xi * rj);
  return ri + rj + rBO - rEN;
}

// ../../../../../../../home/user/Chemwrite/src/chem/3d/rng.ts
function makeRng(seed) {
  let a = (Math.floor(seed) ^ 2654435769) >>> 0;
  return () => {
    a = a + 1831565813 >>> 0;
    let t = a;
    t = Math.imul(t ^ t >>> 15, t | 1);
    t ^= t + Math.imul(t ^ t >>> 7, t | 61);
    return ((t ^ t >>> 14) >>> 0) / 4294967296;
  };
}
function gaussian(rng) {
  const u = Math.max(rng(), 1e-12);
  const v = rng();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}

// ../../../../../../../home/user/Chemwrite/src/chem/3d/minimize.ts
var dot = (a, b) => {
  let s = 0;
  for (let i = 0; i < a.length; i++) s += a[i] * b[i];
  return s;
};
function lbfgs(f, x, opts = {}) {
  const n = x.length;
  const maxIter = opts.maxIter ?? 1e3;
  const gradTol = opts.gradTol ?? 1e-3;
  const maxStep = opts.maxStep ?? 0.3;
  const dim = opts.dim ?? 3;
  const m = opts.memory ?? 8;
  if (n === 0) return { value: f(x, new Float64Array(0)), iterations: 0, converged: true, rmsGrad: 0 };
  const S = [], Y = [];
  const rho = [];
  const alpha = new Float64Array(m);
  let g = new Float64Array(n);
  let gn = new Float64Array(n);
  const xn = new Float64Array(n);
  const d = new Float64Array(n);
  let fx = f(x, g);
  let rms = Math.sqrt(dot(g, g) / n);
  let it = 0;
  let converged = false;
  let stall = 0;
  const resetMemory = () => {
    S.length = 0;
    Y.length = 0;
    rho.length = 0;
  };
  while (it < maxIter) {
    if (!(rms > gradTol)) {
      converged = Number.isFinite(rms);
      break;
    }
    d.set(g);
    const k = S.length;
    for (let i = k - 1; i >= 0; i--) {
      alpha[i] = rho[i] * dot(S[i], d);
      const y2 = Y[i];
      for (let j = 0; j < n; j++) d[j] -= alpha[i] * y2[j];
    }
    const gamma = k ? dot(S[k - 1], Y[k - 1]) / dot(Y[k - 1], Y[k - 1]) : 1;
    for (let j = 0; j < n; j++) d[j] *= gamma;
    for (let i = 0; i < k; i++) {
      const beta = rho[i] * dot(Y[i], d);
      const s2 = S[i];
      for (let j = 0; j < n; j++) d[j] += (alpha[i] - beta) * s2[j];
    }
    for (let j = 0; j < n; j++) d[j] = -d[j];
    let gd = dot(g, d);
    if (!(gd < 0)) {
      resetMemory();
      for (let j = 0; j < n; j++) d[j] = -g[j];
      gd = -dot(g, g);
    }
    let maxD = 0;
    for (let p = 0; p < n; p += dim) {
      let s2 = 0;
      for (let c = 0; c < dim && p + c < n; c++) s2 += d[p + c] * d[p + c];
      if (s2 > maxD) maxD = s2;
    }
    maxD = Math.sqrt(maxD);
    if (maxD > maxStep) {
      const sc = maxStep / maxD;
      for (let j = 0; j < n; j++) d[j] *= sc;
      gd *= sc;
    }
    let step = 1;
    let fn = Infinity;
    let ok = false;
    for (let ls = 0; ls < 30; ls++) {
      for (let j = 0; j < n; j++) xn[j] = x[j] + step * d[j];
      fn = f(xn, gn);
      if (Number.isFinite(fn) && fn <= fx + 1e-4 * step * gd) {
        ok = true;
        break;
      }
      if (!Number.isFinite(fn)) {
        step *= 0.1;
        continue;
      }
      const denom = 2 * (fn - fx - gd * step);
      let ns = denom > 0 ? -gd * step * step / denom : 0.5 * step;
      ns = Math.min(Math.max(ns, 0.1 * step), 0.5 * step);
      step = ns;
    }
    it++;
    if (!ok) {
      if (S.length) {
        resetMemory();
        continue;
      }
      break;
    }
    const s = new Float64Array(n), y = new Float64Array(n);
    for (let j = 0; j < n; j++) {
      s[j] = xn[j] - x[j];
      y[j] = gn[j] - g[j];
    }
    const sy = dot(s, y);
    if (sy > 1e-12) {
      if (S.length === m) {
        S.shift();
        Y.shift();
        rho.shift();
      }
      S.push(s);
      Y.push(y);
      rho.push(1 / sy);
    }
    x.set(xn);
    const tmp = g;
    g = gn;
    gn = tmp;
    const df = fx - fn;
    fx = fn;
    rms = Math.sqrt(dot(g, g) / n);
    opts.onProgress?.(it, fx);
    if (df <= 1e-13 * Math.max(1, Math.abs(fx))) {
      if (++stall >= 10) break;
    } else stall = 0;
  }
  if (!converged) converged = rms <= gradTol;
  return { value: fx, iterations: it, converged, rmsGrad: rms };
}

// ../../../../../../../home/user/Chemwrite/src/chem/stereo2d.ts
var sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
var cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
var dot2 = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
function ccwFromPositions(p0, p1, p2, p3) {
  const s = dot2(sub(p1, p0), cross(sub(p2, p0), sub(p3, p0)));
  return s < 0;
}

// ../../../../../../../home/user/Chemwrite/src/chem/3d/stereo3d.ts
var sub2 = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
var add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
var scale = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
var dot3 = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
var cross2 = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
var norm = (a) => Math.hypot(a[0], a[1], a[2]);
var unit = (a) => {
  const l = norm(a) || 1;
  return [a[0] / l, a[1] / l, a[2] / l];
};
var pos3 = (mol, i) => [mol.atoms[i].x, mol.atoms[i].y, mol.atoms[i].z ?? 0];
function dihedral(p0, p1, p2, p3) {
  const b0 = sub2(p0, p1), b1 = sub2(p2, p1), b2 = sub2(p3, p2);
  const b1u = unit(b1);
  const v = sub2(b0, scale(b1u, dot3(b0, b1u)));
  const w = sub2(b2, scale(b1u, dot3(b2, b1u)));
  const xx = dot3(v, w);
  const yy = dot3(cross2(b1u, v), w);
  return Math.atan2(yy, xx) * 180 / Math.PI;
}
function specPositions(mol, spec) {
  const c = pos3(mol, spec.center);
  const real = spec.nbrs.filter((v) => v >= 0).map((v) => pos3(mol, v));
  if (real.length < 3) return null;
  let virt = null;
  if (real.length === 3) {
    const m = scale(add(add(real[0], real[1]), real[2]), 1 / 3);
    virt = add(c, unit(sub2(c, m)));
  }
  return spec.nbrs.map((v) => v >= 0 ? pos3(mol, v) : virt);
}
function tetraVolume(mol, spec) {
  const p = specPositions(mol, spec);
  if (!p) return 0;
  const a = sub2(p[1], p[0]), b = sub2(p[2], p[0]), c = sub2(p[3], p[0]);
  return dot3(a, cross2(b, c));
}
function tetraSatisfied(mol, spec) {
  const p = specPositions(mol, spec);
  if (!p) return false;
  if (Math.abs(tetraVolume(mol, spec)) < 1e-3) return false;
  return ccwFromPositions(p[0], p[1], p[2], p[3]) === spec.ccw;
}
function centreInside(mol, spec) {
  if (spec.nbrs.some((v) => v < 0)) return true;
  const p = spec.nbrs.map((v) => pos3(mol, v));
  const c = pos3(mol, spec.center);
  const vol = (q) => dot3(sub2(q[1], q[0]), cross2(sub2(q[2], q[0]), sub2(q[3], q[0])));
  const V = vol(p);
  for (let k = 0; k < 4; k++) {
    const q = p.slice();
    q[k] = c;
    if (vol(q) * Math.sign(V) <= 0) return false;
  }
  return true;
}
function dbSatisfied(mol, spec) {
  const b = mol.bonds[spec.bond];
  let ea = b.a, eb = b.b;
  if (mol.bondBetween(spec.a, ea) < 0) [ea, eb] = [eb, ea];
  const d = dihedral(pos3(mol, spec.a), pos3(mol, ea), pos3(mol, eb), pos3(mol, spec.b));
  return Math.abs(d) < 90 === spec.cis;
}
function branchAtoms(mol, block, start, limit = Infinity) {
  const seen = /* @__PURE__ */ new Set([block, start]);
  const out = [start];
  for (let q = 0; q < out.length; q++) {
    for (const w of mol.neighbors(out[q])) {
      if (w === block) {
        if (out[q] !== start) return null;
        continue;
      }
      if (!seen.has(w)) {
        seen.add(w);
        out.push(w);
        if (out.length > limit) return null;
      }
    }
  }
  return out;
}
function rotationBetween(u, v) {
  const c = dot3(u, v);
  const ax = cross2(u, v);
  const s = norm(ax);
  if (s < 1e-9) {
    if (c > 0) return [1, 0, 0, 0, 1, 0, 0, 0, 1];
    const p = unit(Math.abs(u[0]) < 0.9 ? cross2(u, [1, 0, 0]) : cross2(u, [0, 1, 0]));
    return axisAngle(p, Math.PI);
  }
  return axisAngle(scale(ax, 1 / s), Math.atan2(s, c));
}
function axisAngle(k, th) {
  const c = Math.cos(th), s = Math.sin(th), t = 1 - c;
  const [x, y, z] = k;
  return [t * x * x + c, t * x * y - s * z, t * x * z + s * y, t * x * y + s * z, t * y * y + c, t * y * z - s * x, t * x * z - s * y, t * y * z + s * x, t * z * z + c];
}
var mulMV = (m, v) => [m[0] * v[0] + m[1] * v[1] + m[2] * v[2], m[3] * v[0] + m[4] * v[1] + m[5] * v[2], m[6] * v[0] + m[7] * v[1] + m[8] * v[2]];
var setPos = (mol, i, p) => {
  mol.atoms[i].x = p[0];
  mol.atoms[i].y = p[1];
  mol.atoms[i].z = p[2];
};
function invertCenter(mol, spec) {
  const ci = spec.center;
  const c = pos3(mol, ci);
  const nb = mol.neighbors(ci);
  let mover = -1;
  let branch = null;
  if (nb.length === 3) mover = -2;
  else {
    let best = Infinity;
    for (const j of nb) {
      const br = branchAtoms(mol, ci, j, 60);
      if (br && br.length < best) {
        best = br.length;
        mover = j;
        branch = br;
      }
    }
  }
  if (mover === -1) return false;
  const others = nb.filter((j) => j !== mover);
  if (others.length !== 3) return false;
  const [pa, pb, pc] = others.map((j) => pos3(mol, j));
  const nrm = unit(cross2(sub2(pb, pa), sub2(pc, pa)));
  const c2 = sub2(c, scale(nrm, 2 * dot3(sub2(c, pa), nrm)));
  const centroid = scale(add(add(pa, pb), pc), 1 / 3);
  setPos(mol, ci, c2);
  if (branch) {
    const u = unit(sub2(pos3(mol, mover), c));
    let v = sub2(c2, centroid);
    if (norm(v) < 1e-6) v = scale(nrm, dot3(sub2(c2, c), nrm) >= 0 ? 1 : -1);
    const R = rotationBetween(u, unit(v));
    for (const a of branch) setPos(mol, a, add(c2, mulMV(R, sub2(pos3(mol, a), c))));
  }
  return true;
}
function flipDoubleBond(mol, spec) {
  const b = mol.bonds[spec.bond];
  for (const [end, other] of [[b.b, b.a], [b.a, b.b]]) {
    const moving = [];
    let ok = true;
    for (const s of mol.neighbors(end)) {
      if (s === other) continue;
      const br = branchAtoms(mol, end, s);
      if (!br) {
        ok = false;
        break;
      }
      moving.push(...br);
    }
    if (!ok) continue;
    const pe = pos3(mol, end), po = pos3(mol, other);
    const R = axisAngle(unit(sub2(pe, po)), Math.PI);
    for (const a of moving) setPos(mol, a, add(pe, mulMV(R, sub2(pos3(mol, a), pe))));
    return true;
  }
  return false;
}

// ../../../../../../../home/user/Chemwrite/src/chem/3d/embed.ts
var BIG = 1e3;
var VDW = {
  H: 1.1,
  C: 1.7,
  N: 1.55,
  O: 1.52,
  F: 1.47,
  P: 1.8,
  S: 1.8,
  Cl: 1.75,
  Br: 1.85,
  I: 1.98,
  B: 1.92,
  Si: 2.1,
  Se: 1.9
};
var vdwRadius = (el) => VDW[el] ?? 1.9;
var RAD = Math.PI / 180;
function embed3D(mol, opts = {}) {
  const m = addExplicitHydrogens(mol);
  embedCoordinates(m, opts);
  return m;
}
function embedCoordinates(m, opts = {}) {
  const seed = opts.seed ?? 1;
  const attempts = Math.max(1, opts.maxAttempts ?? 10);
  let failures = 0;
  let xCursor = 0;
  const comps = m.components().sort((a, b) => b.length - a.length);
  for (const comp of comps) {
    let coords;
    if (comp.length === 1) coords = [[0, 0, 0]];
    else {
      const { mol: sub3 } = m.subset(comp);
      failures += embedComponent(sub3, seed, attempts);
      coords = sub3.atoms.map((a) => [a.x, a.y, a.z ?? 0]);
    }
    const c = [0, 1, 2].map((d) => coords.reduce((s, p) => s + p[d], 0) / coords.length);
    let minX = Infinity, maxX = -Infinity;
    for (const p of coords) {
      for (let d = 0; d < 3; d++) p[d] -= c[d];
      minX = Math.min(minX, p[0]);
      maxX = Math.max(maxX, p[0]);
    }
    const shift = xCursor === 0 && comp === comps[0] ? 0 : xCursor - minX + 3.5;
    comp.forEach((ai, k) => {
      const at = m.atoms[ai];
      at.x = coords[k][0] + shift;
      at.y = coords[k][1];
      at.z = coords[k][2];
    });
    xCursor = maxX + shift;
  }
  if (m.atoms.length) {
    const c = [0, 0, 0];
    for (const a of m.atoms) {
      c[0] += a.x;
      c[1] += a.y;
      c[2] += a.z ?? 0;
    }
    for (const a of m.atoms) {
      a.x -= c[0] / m.atoms.length;
      a.y -= c[1] / m.atoms.length;
      a.z = (a.z ?? 0) - c[2] / m.atoms.length;
    }
  }
  return failures;
}
function ringAngle(size, planar, theta0) {
  if (size === 3) return 60;
  if (size === 4) return planar ? 90 : 88.5;
  if (size === 5) return planar ? 108 : 104.5;
  if (planar) return size === 6 ? 120 : Math.min(128, 180 * (size - 2) / size);
  if (theta0 < 100) return theta0 + 6;
  return size === 6 ? 111 : 114;
}
function idealAngles(mol, ty) {
  const n = mol.atoms.length;
  const ringPairs = mol.atoms.map(() => /* @__PURE__ */ new Map());
  const key = (a, b) => a < b ? a * n + b : b * n + a;
  for (const r of ty.rings.rings) {
    for (let t = 0; t < r.length; t++) {
      const j = r[t], a = r[(t + r.length - 1) % r.length], b = r[(t + 1) % r.length];
      const k = key(a, b);
      const prev = ringPairs[j].get(k);
      if (prev === void 0 || r.length < prev) ringPairs[j].set(k, r.length);
    }
  }
  const tables = [];
  const strained = new Uint8Array(n);
  const loose = new Uint8Array(n);
  for (let j = 0; j < n; j++) {
    const nb = ty.nbrs[j];
    const deg = nb.length;
    const th0 = ty.params[j].theta0;
    const planar = ty.hyb[j] === 2 && deg <= 3;
    const linear = ty.hyb[j] === 1 && deg <= 2;
    const m = /* @__PURE__ */ new Map();
    tables.push(m);
    if (deg < 2) continue;
    const pairs = [];
    for (let p = 0; p < deg; p++) for (let q = p + 1; q < deg; q++) pairs.push([nb[p], nb[q]]);
    if (linear) {
      for (const [a, b] of pairs) m.set(key(a, b), 180);
      continue;
    }
    if (deg > 4) {
      loose[j] = 1;
      for (const [a, b] of pairs) m.set(key(a, b), 90);
      continue;
    }
    let sumFixed = 0, sumDeficit = 0;
    const base = deg === 4 ? 109.47 : th0;
    for (const [a, b] of pairs) {
      const size = ringPairs[j].get(key(a, b));
      if (size === void 0) continue;
      const ang = ringAngle(size, planar, th0);
      if (size <= 5) strained[j] = 1;
      m.set(key(a, b), ang);
      sumFixed += ang;
      sumDeficit += base - ang;
    }
    const rest = pairs.length - m.size;
    if (rest > 0) {
      let ang;
      if (planar && deg === 3) ang = (360 - sumFixed) / rest;
      else if (m.size > 0) ang = base + sumDeficit / rest * (deg === 4 ? 1 : 0.5);
      else ang = base;
      ang = Math.max(60, Math.min(180, ang));
      for (const [a, b] of pairs) if (!m.has(key(a, b))) m.set(key(a, b), ang);
    }
  }
  return {
    get: (j, i, k) => tables[j].get(key(i, k)) ?? ty.params[j].theta0,
    strained,
    loose
  };
}
function dist14(r1, r2, r3, th1, th2, phi) {
  const ix = r1 * Math.cos(th1), iy = r1 * Math.sin(th1);
  const lx = r2 - r3 * Math.cos(th2), lr = r3 * Math.sin(th2);
  return Math.hypot(lx - ix, lr * Math.cos(phi) - iy, lr * Math.sin(phi));
}
function buildBounds(mol, ty) {
  const n = mol.atoms.length;
  const nb = ty.nbrs;
  const lo = new Float64Array(n * n);
  const up = new Float64Array(n * n).fill(BIG);
  const set = new Uint8Array(n * n);
  const topo = new Uint8Array(n * n).fill(255);
  const queue = new Int32Array(n);
  for (let s = 0; s < n; s++) {
    topo[s * n + s] = 0;
    let head = 0, tail = 0;
    queue[tail++] = s;
    while (head < tail) {
      const v = queue[head++];
      const dv = topo[s * n + v];
      if (dv >= 254) continue;
      for (const w of nb[v]) {
        if (topo[s * n + w] === 255) {
          topo[s * n + w] = dv + 1;
          queue[tail++] = w;
        }
      }
    }
  }
  const setRange = (i, j, l, u) => {
    const ij = i * n + j, ji = j * n + i;
    if (set[ij]) {
      const nl = Math.max(lo[ij], l), nu = Math.min(up[ij], u);
      if (nl <= nu) {
        l = nl;
        u = nu;
      } else {
        l = Math.min(lo[ij], l);
        u = Math.max(up[ij], u);
      }
    }
    lo[ij] = lo[ji] = l;
    up[ij] = up[ji] = u;
    set[ij] = set[ji] = 1;
  };
  const r0 = /* @__PURE__ */ new Map();
  const rk = (i, j) => i < j ? i * n + j : j * n + i;
  mol.bonds.forEach((b, bi) => {
    const bo = ty.bondOrder[bi];
    if (bo <= 0 || b.a === b.b) return;
    const r = uffBondLength(bo, ty.params[b.a], ty.params[b.b]);
    r0.set(rk(b.a, b.b), r);
    setRange(b.a, b.b, r - 0.01, r + 0.01);
  });
  const rest = (i, j) => r0.get(rk(i, j)) ?? ty.params[i].r1 + ty.params[j].r1;
  const ang = idealAngles(mol, ty);
  for (let j = 0; j < n; j++) {
    const list = nb[j];
    for (let p = 0; p < list.length; p++) {
      for (let q = p + 1; q < list.length; q++) {
        const i = list[p], k = list[q];
        if (topo[i * n + k] !== 2) continue;
        const r1 = rest(i, j), r2 = rest(j, k);
        if (ang.loose[j]) {
          setRange(i, k, Math.sqrt(r1 * r1 + r2 * r2 - 2 * r1 * r2 * Math.cos(80 * RAD)), r1 + r2);
          continue;
        }
        const th = ang.get(j, i, k) * RAD;
        const d = Math.sqrt(Math.max(0.01, r1 * r1 + r2 * r2 - 2 * r1 * r2 * Math.cos(th)));
        const tol = ang.strained[j] ? 0.08 : 0.04;
        setRange(i, k, d - tol, d + tol);
      }
    }
  }
  const dbSpecByBond = new Map(mol.dbStereo.map((d) => [d.bond, d]));
  const { rings, bondRings } = ty.rings;
  mol.bonds.forEach((b, bi) => {
    if (ty.bondOrder[bi] <= 0) return;
    const j = b.a, k = b.b;
    const planarBond = ty.hyb[j] === 2 && ty.hyb[k] === 2;
    const multiple = ty.bondOrder[bi] >= 1.5;
    let ring = null;
    for (const r of bondRings[bi]) if (!ring || rings[r].length < ring.length) ring = rings[r];
    const spec = dbSpecByBond.get(bi);
    for (const i of nb[j]) {
      if (i === k) continue;
      for (const l of nb[k]) {
        if (l === j || l === i || topo[i * n + l] !== 3) continue;
        const r1 = rest(i, j), r2 = rest(j, k), r3 = rest(k, l);
        const th1 = ang.get(j, i, k) * RAD, th2 = ang.get(k, j, l) * RAD;
        const at = (phiDeg) => dist14(r1, r2, r3, th1, th2, phiDeg * RAD);
        const dc = at(0), dt = at(180);
        if (spec && ty.bondOrder[bi] >= 2) {
          const sideI = i === spec.a || i === spec.b ? 0 : 1;
          const sideL = l === spec.a || l === spec.b ? 0 : 1;
          const cis = sideI === sideL ? spec.cis : !spec.cis;
          const d = cis ? dc : dt;
          setRange(i, l, d - 0.04, d + 0.04);
        } else if (planarBond && ring && ring.length <= 8) {
          const cis = ring.includes(i) === ring.includes(l);
          if (multiple) {
            const d = cis ? dc : dt;
            setRange(i, l, d - 0.05, d + 0.05);
          } else if (cis) setRange(i, l, dc - 0.05, at(35) + 0.05);
          else setRange(i, l, at(145) - 0.05, dt + 0.05);
        } else if (ring && ring.includes(i) && ring.includes(l) && ring.length <= 7) {
          setRange(i, l, dc - 0.05, at(ring.length === 6 ? 65 : 90) + 0.05);
        } else {
          setRange(i, l, dc - 0.05, dt + 0.05);
        }
      }
    }
  });
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      if (set[i * n + j]) continue;
      const t = topo[i * n + j];
      const s = t === 4 ? 0.7 : 0.8;
      const l = s * (vdwRadius(mol.atoms[i].el) + vdwRadius(mol.atoms[j].el));
      lo[i * n + j] = lo[j * n + i] = l;
    }
  }
  triangleSmooth(lo, up, n);
  return { n, lo, up, topo };
}
function triangleSmooth(lo, up, n) {
  let inconsistent = 0;
  for (let k = 0; k < n; k++) {
    const kn = k * n;
    for (let i = 0; i < n; i++) {
      if (i === k) continue;
      const in_ = i * n;
      const uik = up[in_ + k], lik = lo[in_ + k];
      for (let j = i + 1; j < n; j++) {
        if (j === k) continue;
        const ukj = up[kn + j], lkj = lo[kn + j];
        const ij = in_ + j;
        let u = up[ij], l = lo[ij];
        if (u > uik + ukj) u = uik + ukj;
        if (l < lik - ukj) l = lik - ukj;
        else if (l < lkj - uik) l = lkj - uik;
        if (l > u) {
          inconsistent++;
          l = u;
        }
        up[ij] = up[j * n + i] = u;
        lo[ij] = lo[j * n + i] = l;
      }
    }
  }
  return inconsistent;
}
function jacobi(a, p) {
  const v = new Float64Array(p * p);
  for (let i = 0; i < p; i++) v[i * p + i] = 1;
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0;
    for (let i = 0; i < p; i++) for (let j = i + 1; j < p; j++) off += a[i * p + j] * a[i * p + j];
    if (off < 1e-18) break;
    for (let r = 0; r < p; r++) {
      for (let s = r + 1; s < p; s++) {
        const ars = a[r * p + s];
        if (Math.abs(ars) < 1e-14) continue;
        const theta = (a[s * p + s] - a[r * p + r]) / (2 * ars);
        const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1), sn = t * c;
        for (let k = 0; k < p; k++) {
          const akr = a[k * p + r], aks = a[k * p + s];
          a[k * p + r] = c * akr - sn * aks;
          a[k * p + s] = sn * akr + c * aks;
        }
        for (let k = 0; k < p; k++) {
          const ark = a[r * p + k], ask = a[s * p + k];
          a[r * p + k] = c * ark - sn * ask;
          a[s * p + k] = sn * ark + c * ask;
        }
        for (let k = 0; k < p; k++) {
          const vkr = v[k * p + r], vks = v[k * p + s];
          v[k * p + r] = c * vkr - sn * vks;
          v[k * p + s] = sn * vkr + c * vks;
        }
      }
    }
  }
  return { vals: Array.from({ length: p }, (_, i) => a[i * p + i]), vecs: v };
}
function topEigen(B, n, want, rng) {
  const p = Math.min(n, want + 2);
  let V = Array.from({ length: p }, () => Float64Array.from({ length: n }, () => rng() - 0.5));
  const orthonormalise = (M) => {
    for (let c = 0; c < M.length; c++) {
      for (let d = 0; d < c; d++) {
        let s = 0;
        for (let i = 0; i < n; i++) s += M[c][i] * M[d][i];
        for (let i = 0; i < n; i++) M[c][i] -= s * M[d][i];
      }
      let l = 0;
      for (let i = 0; i < n; i++) l += M[c][i] * M[c][i];
      l = Math.sqrt(l) || 1;
      for (let i = 0; i < n; i++) M[c][i] /= l;
    }
  };
  const mul = (v) => {
    const out = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      let s = 0;
      const row = i * n;
      for (let j = 0; j < n; j++) s += B[row + j] * v[j];
      out[i] = s;
    }
    return out;
  };
  orthonormalise(V);
  for (let it = 0; it < 40; it++) {
    V = V.map(mul);
    orthonormalise(V);
  }
  const BV = V.map(mul);
  const H = new Float64Array(p * p);
  for (let a = 0; a < p; a++) for (let b = 0; b < p; b++) {
    let s = 0;
    for (let i = 0; i < n; i++) s += V[a][i] * BV[b][i];
    H[a * p + b] = s;
  }
  const { vals, vecs } = jacobi(H, p);
  const order = vals.map((_, i) => i).sort((a, b) => vals[b] - vals[a]);
  return {
    vals: order.map((i) => vals[i]),
    vecs: order.map((c) => {
      const out = new Float64Array(n);
      for (let a = 0; a < p; a++) {
        const w = vecs[a * p + c];
        for (let i = 0; i < n; i++) out[i] += w * V[a][i];
      }
      return out;
    })
  };
}
function initialCoords(bd, rng) {
  const { n, lo, up } = bd;
  const D2 = new Float64Array(n * n);
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      const l = lo[i * n + j], u = Math.min(up[i * n + j], l + 8);
      const d = l + rng() * (u - l);
      D2[i * n + j] = D2[j * n + i] = d * d;
    }
  }
  const row = new Float64Array(n);
  let tot = 0;
  for (let i = 0; i < n; i++) {
    let s = 0;
    for (let j = 0; j < n; j++) s += D2[i * n + j];
    row[i] = s / n;
    tot += row[i];
  }
  tot /= n;
  const B = D2;
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) B[i * n + j] = -0.5 * (D2[i * n + j] - row[i] - row[j] + tot);
  const { vals, vecs } = topEigen(B, n, 4, rng);
  const x = new Float64Array(n * 4);
  for (let d = 0; d < 4; d++) {
    const s = d < vals.length && vals[d] > 1e-6 ? Math.sqrt(vals[d]) : 0;
    for (let i = 0; i < n; i++) x[i * 4 + d] = (s ? s * vecs[d][i] : 0) + 0.3 * gaussian(rng);
  }
  return x;
}
function dgTerms(mol, ty, bd) {
  const n = bd.n;
  const pi = [], pj = [], lo2 = [], up2 = [];
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      const l = bd.lo[i * n + j], u = bd.up[i * n + j];
      if (l <= 0 && u >= BIG) continue;
      pi.push(i);
      pj.push(j);
      lo2.push(l * l);
      up2.push(Math.min(u, BIG) ** 2);
    }
  }
  const ch = [], chSign = [], chMin = [];
  const centres = /* @__PURE__ */ new Set();
  for (const t of mol.tetra) {
    const lp = t.nbrs.filter((v) => v < 0).length;
    if (lp > 1) continue;
    centres.add(t.center);
    const sign = t.ccw ? -1 : 1;
    if (lp) {
      ch.push(...t.nbrs.map((v) => v < 0 ? t.center : v));
      chSign.push(sign);
      chMin.push(0.4);
      continue;
    }
    const vIdeal = idealTetraVolume(t.nbrs.map((v) => restLen(bd, t.center, v)));
    ch.push(...t.nbrs);
    chSign.push(sign);
    chMin.push(0.5 * vIdeal);
    for (let k = 0; k < 4; k++) {
      ch.push(...t.nbrs.map((v, q) => q === k ? t.center : v));
      chSign.push(sign);
      chMin.push(0.1 * vIdeal);
    }
  }
  const pl = [];
  for (let j = 0; j < n; j++) {
    if (ty.hyb[j] === 2 && ty.nbrs[j].length === 3 && !centres.has(j)) pl.push(j, ...ty.nbrs[j]);
  }
  return {
    n,
    pi: Int32Array.from(pi),
    pj: Int32Array.from(pj),
    lo2: Float64Array.from(lo2),
    up2: Float64Array.from(up2),
    ch: Int32Array.from(ch),
    chSign: Float64Array.from(chSign),
    chMin: Float64Array.from(chMin),
    pl: Int32Array.from(pl)
  };
}
function restLen(bd, i, j) {
  const k = i * bd.n + j;
  return 0.5 * (bd.lo[k] + bd.up[k]);
}
function idealTetraVolume(r) {
  const s = 1 / Math.sqrt(3);
  const u = [[s, s, s], [s, -s, -s], [-s, s, -s], [-s, -s, s]];
  const p = u.map((v, k) => v.map((c2) => c2 * r[k]));
  const a = p[1].map((c2, d) => c2 - p[0][d]), b = p[2].map((c2, d) => c2 - p[0][d]), c = p[3].map((c2, d) => c2 - p[0][d]);
  return Math.abs(a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0]));
}
function dgObjective(T, dim, w4, wChiral = 1, wPlanar = 0.2) {
  return (x, g) => {
    g.fill(0);
    let e = 0;
    const { pi, pj, lo2, up2 } = T;
    for (let p = 0; p < pi.length; p++) {
      const i = pi[p] * dim, j = pj[p] * dim;
      let d2 = 0;
      for (let c = 0; c < dim; c++) {
        const t = x[i + c] - x[j + c];
        d2 += t * t;
      }
      let dE;
      if (d2 > up2[p]) {
        const v = d2 / up2[p] - 1;
        e += v * v;
        dE = 2 * v / up2[p];
      } else if (d2 < lo2[p]) {
        const s = lo2[p] + d2;
        const v = 2 * lo2[p] / s - 1;
        e += v * v;
        dE = 2 * v * -2 * lo2[p] / (s * s);
      } else continue;
      for (let c = 0; c < dim; c++) {
        const t = 2 * dE * (x[i + c] - x[j + c]);
        g[i + c] += t;
        g[j + c] -= t;
      }
    }
    const { ch, chSign, chMin } = T;
    for (let t = 0; t < chSign.length; t++) {
      const i0 = ch[4 * t] * dim, i1 = ch[4 * t + 1] * dim, i2 = ch[4 * t + 2] * dim, i3 = ch[4 * t + 3] * dim;
      const ax = x[i1] - x[i0], ay = x[i1 + 1] - x[i0 + 1], az = x[i1 + 2] - x[i0 + 2];
      const bx = x[i2] - x[i0], by = x[i2 + 1] - x[i0 + 1], bz = x[i2 + 2] - x[i0 + 2];
      const cx = x[i3] - x[i0], cy = x[i3 + 1] - x[i0 + 1], cz = x[i3 + 2] - x[i0 + 2];
      const bcx = by * cz - bz * cy, bcy = bz * cx - bx * cz, bcz = bx * cy - by * cx;
      const V = ax * bcx + ay * bcy + az * bcz;
      const target = chSign[t] * chMin[t];
      const viol = chSign[t] < 0 ? V - target : target - V;
      if (viol <= 0) continue;
      e += wChiral * viol * viol;
      const dV = 2 * wChiral * viol * (chSign[t] < 0 ? 1 : -1);
      const cax = cy * az - cz * ay, cay = cz * ax - cx * az, caz = cx * ay - cy * ax;
      const abx = ay * bz - az * by, aby = az * bx - ax * bz, abz = ax * by - ay * bx;
      g[i1] += dV * bcx;
      g[i1 + 1] += dV * bcy;
      g[i1 + 2] += dV * bcz;
      g[i2] += dV * cax;
      g[i2 + 1] += dV * cay;
      g[i2 + 2] += dV * caz;
      g[i3] += dV * abx;
      g[i3 + 1] += dV * aby;
      g[i3 + 2] += dV * abz;
      g[i0] -= dV * (bcx + cax + abx);
      g[i0 + 1] -= dV * (bcy + cay + aby);
      g[i0 + 2] -= dV * (bcz + caz + abz);
    }
    const pl = T.pl;
    for (let t = 0; t < pl.length; t += 4) {
      const i0 = pl[t] * dim, i1 = pl[t + 1] * dim, i2 = pl[t + 2] * dim, i3 = pl[t + 3] * dim;
      const ax = x[i1] - x[i0], ay = x[i1 + 1] - x[i0 + 1], az = x[i1 + 2] - x[i0 + 2];
      const bx = x[i2] - x[i0], by = x[i2 + 1] - x[i0 + 1], bz = x[i2 + 2] - x[i0 + 2];
      const cx = x[i3] - x[i0], cy = x[i3 + 1] - x[i0 + 1], cz = x[i3 + 2] - x[i0 + 2];
      const bcx = by * cz - bz * cy, bcy = bz * cx - bx * cz, bcz = bx * cy - by * cx;
      const V = ax * bcx + ay * bcy + az * bcz;
      e += wPlanar * V * V;
      const dV = 2 * wPlanar * V;
      const cax = cy * az - cz * ay, cay = cz * ax - cx * az, caz = cx * ay - cy * ax;
      const abx = ay * bz - az * by, aby = az * bx - ax * bz, abz = ax * by - ay * bx;
      g[i1] += dV * bcx;
      g[i1 + 1] += dV * bcy;
      g[i1 + 2] += dV * bcz;
      g[i2] += dV * cax;
      g[i2 + 1] += dV * cay;
      g[i2 + 2] += dV * caz;
      g[i3] += dV * abx;
      g[i3 + 1] += dV * aby;
      g[i3 + 2] += dV * abz;
      g[i0] -= dV * (bcx + cax + abx);
      g[i0 + 1] -= dV * (bcy + cay + aby);
      g[i0 + 2] -= dV * (bcz + caz + abz);
    }
    if (dim === 4 && w4 > 0) {
      for (let i = 3; i < x.length; i += 4) {
        e += w4 * x[i] * x[i];
        g[i] += 2 * w4 * x[i];
      }
    }
    return e;
  };
}
function embedComponent(mol, seed, attempts) {
  const n = mol.atoms.length;
  const ty = typeUFF(mol);
  const bd = buildBounds(mol, ty);
  const T = dgTerms(mol, ty, bd);
  const f3 = dgObjective(T, 3, 0);
  let best = null;
  for (let attempt = 0; attempt < attempts; attempt++) {
    const rng = makeRng(seed * 1009 + attempt * 7919 + 17);
    const x4 = initialCoords(bd, rng);
    lbfgs(dgObjective(T, 4, 0), x4, { dim: 4, maxIter: 1e3, gradTol: 1e-4, maxStep: 0.5 });
    lbfgs(dgObjective(T, 4, 0.2), x4, { dim: 4, maxIter: 400, gradTol: 1e-4, maxStep: 0.5 });
    lbfgs(dgObjective(T, 4, 5), x4, { dim: 4, maxIter: 400, gradTol: 1e-4, maxStep: 0.5 });
    const x3 = new Float64Array(n * 3);
    for (let i = 0; i < n; i++) for (let c = 0; c < 3; c++) x3[3 * i + c] = x4[4 * i + c];
    lbfgs(f3, x3, { dim: 3, maxIter: 600, gradTol: 1e-4, maxStep: 0.5 });
    write(mol, x3);
    let bad = countBad(mol);
    if (bad > 0) {
      for (const t of mol.tetra) if (!tetraSatisfied(mol, t)) invertCenter(mol, t);
      for (const d of mol.dbStereo) if (!dbSatisfied(mol, d)) flipDoubleBond(mol, d);
      read(mol, x3);
      lbfgs(f3, x3, { dim: 3, maxIter: 600, gradTol: 1e-4, maxStep: 0.5 });
      write(mol, x3);
      bad = countBad(mol);
    }
    const err = maxLocalViolation(bd, x3);
    if (!best || bad < best.bad || bad === best.bad && err < best.err) best = { x: x3.slice(), bad, err };
    if (bad === 0 && err < 0.25) break;
  }
  write(mol, best.x);
  return best.bad;
}
function maxLocalViolation(bd, x) {
  const { n, lo, up, topo } = bd;
  let worst = 0;
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      const t = topo[i * n + j];
      if (t > 3) continue;
      const d = Math.hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]);
      worst = Math.max(worst, d - up[i * n + j], lo[i * n + j] - d);
    }
  }
  return worst;
}
function countBad(mol) {
  let bad = 0;
  for (const t of mol.tetra) if (!tetraSatisfied(mol, t) || !centreInside(mol, t)) bad++;
  for (const d of mol.dbStereo) if (!dbSatisfied(mol, d)) bad++;
  return bad;
}
function write(mol, x) {
  mol.atoms.forEach((a, i) => {
    a.x = x[3 * i];
    a.y = x[3 * i + 1];
    a.z = x[3 * i + 2];
  });
}
function read(mol, x) {
  mol.atoms.forEach((a, i) => {
    x[3 * i] = a.x;
    x[3 * i + 1] = a.y;
    x[3 * i + 2] = a.z ?? 0;
  });
}

// ../../../../../../../home/user/Chemwrite/src/chem/3d/charges.ts
var PARAMS = {
  H: [7.17, 6.24, -0.56],
  C3: [7.98, 9.18, 1.88],
  C2: [8.79, 9.32, 1.51],
  C1: [10.39, 9.45, 0.73],
  N3: [11.54, 10.82, 1.36],
  N2: [12.87, 11.15, 0.85],
  N1: [15.68, 11.7, -0.27],
  O3: [14.18, 12.92, 1.39],
  O2: [17.07, 13.79, 0.47],
  S3: [10.14, 9.13, 1.38],
  S2: [10.88, 9.49, 1.33],
  F: [14.66, 13.85, 2.31],
  Cl: [11, 9.69, 1.35],
  Br: [10.08, 8.47, 1.16],
  I: [9.9, 7.96, 0.96],
  P: [8.9, 8.24, 0.96],
  B: [5.98, 6.82, 1.605],
  Si: [7.3, 6.567, 0.657]
};
function paramsFor(el, hyb) {
  if (PARAMS[el]) return PARAMS[el];
  const h = hyb === 1 ? 1 : hyb === 2 ? 2 : 3;
  return PARAMS[el + h] ?? PARAMS[el + "3"] ?? PARAMS.C3;
}
function gasteigerCharges(mol, hyb, nbrs, iterations = 6) {
  const n = mol.atoms.length;
  const prm = mol.atoms.map((a, i) => paramsFor(a.el, hyb[i]));
  const chiPlus = prm.map((p, i) => mol.atoms[i].el === "H" ? 20.02 : p[0] + p[1] + p[2]);
  const q = mol.atoms.map((a) => a.charge);
  const chi = new Float64Array(n);
  for (let it = 1; it <= iterations; it++) {
    for (let i = 0; i < n; i++) chi[i] = prm[i][0] + prm[i][1] * q[i] + prm[i][2] * q[i] * q[i];
    const damp = Math.pow(0.5, it);
    const dq = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      for (const j of nbrs[i]) {
        if (j < i) continue;
        const diff = chi[j] - chi[i];
        const delta = diff / (diff > 0 ? chiPlus[i] : chiPlus[j]) * damp;
        dq[i] += delta;
        dq[j] -= delta;
      }
    }
    for (let i = 0; i < n; i++) q[i] += dq[i];
  }
  return q;
}

// ../../../../../../../home/user/Chemwrite/src/chem/3d/uff.ts
var G = 332.06;
var COULOMB = 332.0637;
var emptyTerms = () => ({ stretch: 0, bend: 0, torsion: 0, oop: 0, vdw: 0, elec: 0 });
function coordsOf(mol) {
  const x = new Float64Array(mol.atoms.length * 3);
  mol.atoms.forEach((a, i) => {
    x[3 * i] = a.x;
    x[3 * i + 1] = a.y;
    x[3 * i + 2] = a.z ?? 0;
  });
  return x;
}
function setCoords(mol, x) {
  mol.atoms.forEach((a, i) => {
    a.x = x[3 * i];
    a.y = x[3 * i + 1];
    a.z = x[3 * i + 2];
  });
}
function angleForceConstant(theta0, r12, r23, z1, z3) {
  const c0 = Math.cos(theta0);
  const r13sq = r12 * r12 + r23 * r23 - 2 * r12 * r23 * c0;
  const r13 = Math.sqrt(r13sq);
  const beta = 2 * G / (r12 * r23);
  const pre = beta * z1 * z3 / Math.pow(r13, 5);
  const rTerm = r12 * r23;
  return pre * rTerm * (3 * rTerm * (1 - c0 * c0) - r13sq * c0);
}
function angleOrder(theta0deg, degree) {
  if (degree > 4) return 4;
  if (Math.abs(theta0deg - 180) < 1) return 1;
  if (Math.abs(theta0deg - 120) < 1) return 3;
  if (Math.abs(theta0deg - 90) < 1) return 4;
  return 0;
}
var UFF = class {
  n;
  typing;
  // bond stretch
  bI;
  bJ;
  bK;
  bR;
  // angle bend
  aI;
  aJ;
  aK;
  aF;
  aC0;
  aC1;
  aC2;
  aO;
  // torsion
  tI;
  tJ;
  tK;
  tL;
  tV;
  tC;
  tN;
  // inversion (oI, oK in plane with centre oJ; oL out of plane)
  oI;
  oJ;
  oK;
  oL;
  oF;
  oC0;
  oC1;
  oC2;
  // non-bonded
  vI;
  vJ;
  vX2;
  vD;
  vQ;
  distDep;
  /** Natural bond lengths per Mol bond (0 for non-covalent bonds). */
  restLengths;
  constructor(mol, opts = {}, x0) {
    const n = this.n = mol.atoms.length;
    const ty = this.typing = typeUFF(mol);
    const { params, hyb, nbrs, bondOrder } = ty;
    const x = x0 ?? coordsOf(mol);
    const bonds = [];
    const rest = this.restLengths = new Float64Array(mol.bonds.length);
    const r0Between = /* @__PURE__ */ new Map();
    const key = (i, j) => i < j ? i * n + j : j * n + i;
    mol.bonds.forEach((b, bi) => {
      const bo = bondOrder[bi];
      if (bo <= 0 || b.a === b.b) return;
      const r0 = uffBondLength(bo, params[b.a], params[b.b]);
      const k = 2 * G * params[b.a].Z1 * params[b.b].Z1 / (r0 * r0 * r0);
      rest[bi] = r0;
      r0Between.set(key(b.a, b.b), r0);
      bonds.push([b.a, b.b, k, r0]);
    });
    this.bI = Int32Array.from(bonds, (t) => t[0]);
    this.bJ = Int32Array.from(bonds, (t) => t[1]);
    this.bK = Float64Array.from(bonds, (t) => t[2]);
    this.bR = Float64Array.from(bonds, (t) => t[3]);
    const r0Of = (i, j) => r0Between.get(key(i, j)) ?? params[i].r1 + params[j].r1;
    const angles = [];
    for (let j = 0; j < n; j++) {
      const nb = nbrs[j];
      const deg = nb.length;
      if (deg < 2) continue;
      let theta0deg = params[j].theta0;
      if (deg > 4) theta0deg = 90;
      const order = angleOrder(theta0deg, deg);
      const th0 = theta0deg * Math.PI / 180;
      for (let p = 0; p < deg; p++) {
        for (let q = p + 1; q < deg; q++) {
          const i = nb[p], k = nb[q];
          const kf = angleForceConstant(th0, r0Of(i, j), r0Of(j, k), params[i].Z1, params[k].Z1);
          const c = Math.cos(th0);
          const s2 = Math.max(1 - c * c, 1e-8);
          const C2 = 1 / (4 * s2);
          const C1 = -4 * C2 * c;
          const C0 = C2 * (2 * c * c + 1);
          angles.push([i, j, k, kf, C0, C1, C2, order]);
        }
      }
    }
    this.aI = Int32Array.from(angles, (t) => t[0]);
    this.aJ = Int32Array.from(angles, (t) => t[1]);
    this.aK = Int32Array.from(angles, (t) => t[2]);
    this.aF = Float64Array.from(angles, (t) => t[3]);
    this.aC0 = Float64Array.from(angles, (t) => t[4]);
    this.aC1 = Float64Array.from(angles, (t) => t[5]);
    this.aC2 = Float64Array.from(angles, (t) => t[6]);
    this.aO = Int8Array.from(angles, (t) => t[7]);
    const tors = [];
    const eq17 = (bo, j, k) => 5 * Math.sqrt(params[j].Uj * params[k].Uj) * (1 + 4.18 * Math.log(bo));
    mol.bonds.forEach((b, bi) => {
      const bo = bondOrder[bi];
      if (bo <= 0) return;
      const j = b.a, k = b.b;
      const hj = hyb[j], hk = hyb[k];
      if (hj !== 2 && hj !== 3 || hk !== 2 && hk !== 3) return;
      const nj = nbrs[j].length - 1, nk = nbrs[k].length - 1;
      if (nj < 1 || nk < 1) return;
      const elJ = mol.atoms[j].el, elK = mol.atoms[k].el;
      for (const i of nbrs[j]) {
        if (i === k) continue;
        for (const l of nbrs[k]) {
          if (l === j || l === i) continue;
          let V, order, cosTerm;
          if (hj === 3 && hk === 3) {
            V = Math.sqrt(params[j].Vi * params[k].Vi);
            order = 3;
            cosTerm = -1;
            if (bo === 1 && isGroup6(elJ) && isGroup6(elK)) {
              const vj = elJ === "O" ? 2 : 6.8, vk = elK === "O" ? 2 : 6.8;
              V = Math.sqrt(vj * vk);
              order = 2;
              cosTerm = -1;
            }
          } else if (hj === 2 && hk === 2) {
            V = eq17(bo, j, k);
            order = 2;
            cosTerm = 1;
          } else {
            V = 1;
            order = 6;
            cosTerm = 1;
            if (bo === 1) {
              const sp3 = hj === 3 ? j : k, sp2 = hj === 3 ? k : j;
              const endOnSp2 = sp2 === j ? i : l;
              if (isGroup6(mol.atoms[sp3].el) && !isGroup6(mol.atoms[sp2].el)) {
                V = eq17(bo, j, k);
                order = 2;
                cosTerm = -1;
              } else if (hyb[endOnSp2] === 2) {
                V = 2;
                order = 3;
                cosTerm = -1;
              }
            }
          }
          V /= nj * nk;
          if (V > 1e-6) tors.push([i, j, k, l, V, cosTerm, order]);
        }
      }
    });
    this.tI = Int32Array.from(tors, (t) => t[0]);
    this.tJ = Int32Array.from(tors, (t) => t[1]);
    this.tK = Int32Array.from(tors, (t) => t[2]);
    this.tL = Int32Array.from(tors, (t) => t[3]);
    this.tV = Float64Array.from(tors, (t) => t[4]);
    this.tC = Float64Array.from(tors, (t) => t[5]);
    this.tN = Int8Array.from(tors, (t) => t[6]);
    const invs = [];
    const W0 = { P: 84.4339, As: 86.9735, Sb: 87.7047, Bi: 90 };
    for (let j = 0; j < n; j++) {
      if (nbrs[j].length !== 3) continue;
      const el = mol.atoms[j].el;
      const lab = ty.labels[j];
      let K, C0, C1, C2;
      if (lab === "C_2" || lab === "C_R" || lab === "N_2" || lab === "N_R" || lab === "O_2" || lab === "O_R") {
        C0 = 1;
        C1 = -1;
        C2 = 0;
        const boundToO2 = el === "C" && nbrs[j].some((o) => ty.labels[o] === "O_2");
        K = boundToO2 ? 50 : 6;
      } else if (W0[el] !== void 0 && hyb[j] === 3) {
        const w0 = W0[el] * Math.PI / 180;
        C2 = 1;
        C1 = -4 * Math.cos(w0);
        C0 = -(C1 * Math.cos(w0) + C2 * Math.cos(2 * w0));
        K = 22 / (C0 + C1 + C2);
      } else continue;
      K /= 3;
      const [a, b, c] = nbrs[j];
      invs.push([a, j, b, c, K, C0, C1, C2], [a, j, c, b, K, C0, C1, C2], [b, j, c, a, K, C0, C1, C2]);
    }
    this.oI = Int32Array.from(invs, (t) => t[0]);
    this.oJ = Int32Array.from(invs, (t) => t[1]);
    this.oK = Int32Array.from(invs, (t) => t[2]);
    this.oL = Int32Array.from(invs, (t) => t[3]);
    this.oF = Float64Array.from(invs, (t) => t[4]);
    this.oC0 = Float64Array.from(invs, (t) => t[5]);
    this.oC1 = Float64Array.from(invs, (t) => t[6]);
    this.oC2 = Float64Array.from(invs, (t) => t[7]);
    const cutoff = opts.nonBondedCutoff ?? 12;
    const cut2 = cutoff * cutoff;
    const charges = opts.electrostatics ? opts.charges ?? gasteigerCharges(mol, hyb, nbrs) : null;
    const eps = opts.dielectric ?? (opts.distanceDependent ? 4 : 1);
    this.distDep = !!opts.distanceDependent;
    const pi = [], pj = [], px2 = [], pd = [], pq = [];
    const stamp = new Int32Array(n).fill(-1);
    for (let i = 0; i < n; i++) {
      stamp[i] = i;
      for (const j of nbrs[i]) {
        stamp[j] = i;
        for (const k of nbrs[j]) stamp[k] = i;
      }
      for (let j = i + 1; j < n; j++) {
        if (stamp[j] === i) continue;
        const dx = x[3 * i] - x[3 * j], dy = x[3 * i + 1] - x[3 * j + 1], dz = x[3 * i + 2] - x[3 * j + 2];
        if (dx * dx + dy * dy + dz * dz > cut2) continue;
        pi.push(i);
        pj.push(j);
        px2.push(params[i].x1 * params[j].x1);
        pd.push(Math.sqrt(params[i].D1 * params[j].D1));
        if (charges) pq.push(COULOMB * charges[i] * charges[j] / eps);
      }
    }
    this.vI = Int32Array.from(pi);
    this.vJ = Int32Array.from(pj);
    this.vX2 = Float64Array.from(px2);
    this.vD = Float64Array.from(pd);
    this.vQ = charges ? Float64Array.from(pq) : null;
  }
  /** Numbers of terms of each kind (for diagnostics). */
  get counts() {
    return { bonds: this.bI.length, angles: this.aI.length, torsions: this.tI.length, inversions: this.oI.length, nonBonded: this.vI.length };
  }
  /**
   * Total energy (kcal/mol) at coordinates x (length 3n). If `grad` is given it is overwritten with ∂E/∂x;
   * if `terms` is given it receives the per-term breakdown.
   */
  energy(x, grad, terms) {
    const g = grad ?? null;
    if (g) g.fill(0);
    let eS = 0, eB = 0, eT = 0, eO = 0, eV = 0, eE = 0;
    for (let t = 0; t < this.bI.length; t++) {
      const i = 3 * this.bI[t], j = 3 * this.bJ[t];
      const dx = x[i] - x[j], dy = x[i + 1] - x[j + 1], dz = x[i + 2] - x[j + 2];
      const r = Math.sqrt(dx * dx + dy * dy + dz * dz);
      const dr = r - this.bR[t];
      eS += 0.5 * this.bK[t] * dr * dr;
      if (g) {
        const f = this.bK[t] * dr / Math.max(r, 1e-10);
        g[i] += f * dx;
        g[i + 1] += f * dy;
        g[i + 2] += f * dz;
        g[j] -= f * dx;
        g[j + 1] -= f * dy;
        g[j + 2] -= f * dz;
      }
    }
    for (let t = 0; t < this.aI.length; t++) {
      const i = 3 * this.aI[t], j = 3 * this.aJ[t], k = 3 * this.aK[t];
      const ax = x[i] - x[j], ay = x[i + 1] - x[j + 1], az = x[i + 2] - x[j + 2];
      const bx = x[k] - x[j], by = x[k + 1] - x[j + 1], bz = x[k + 2] - x[j + 2];
      const ra2 = ax * ax + ay * ay + az * az, rb2 = bx * bx + by * by + bz * bz;
      if (ra2 < 1e-16 || rb2 < 1e-16) continue;
      const ra = Math.sqrt(ra2), rb = Math.sqrt(rb2);
      let c = (ax * bx + ay * by + az * bz) / (ra * rb);
      if (c > 1) c = 1;
      else if (c < -1) c = -1;
      const K = this.aF[t];
      let e, dEdc;
      switch (this.aO[t]) {
        case 1:
          e = K * (1 + c);
          dEdc = K;
          break;
        case 2:
          e = K / 4 * (2 - 2 * c * c);
          dEdc = -K * c;
          break;
        case 3:
          e = K / 9 * (1 - (4 * c * c * c - 3 * c));
          dEdc = -K / 9 * (12 * c * c - 3);
          break;
        case 4:
          e = K / 16 * (1 - (8 * c * c * c * c - 8 * c * c + 1));
          dEdc = -K / 16 * (32 * c * c * c - 16 * c);
          break;
        default:
          e = K * (this.aC0[t] + this.aC1[t] * c + this.aC2[t] * (2 * c * c - 1));
          dEdc = K * (this.aC1[t] + 4 * this.aC2[t] * c);
      }
      eB += e;
      if (g) {
        const inv = 1 / (ra * rb);
        const ca = c / ra2, cb = c / rb2;
        const gix = dEdc * (bx * inv - ca * ax), giy = dEdc * (by * inv - ca * ay), giz = dEdc * (bz * inv - ca * az);
        const gkx = dEdc * (ax * inv - cb * bx), gky = dEdc * (ay * inv - cb * by), gkz = dEdc * (az * inv - cb * bz);
        g[i] += gix;
        g[i + 1] += giy;
        g[i + 2] += giz;
        g[k] += gkx;
        g[k + 1] += gky;
        g[k + 2] += gkz;
        g[j] -= gix + gkx;
        g[j + 1] -= giy + gky;
        g[j + 2] -= giz + gkz;
      }
    }
    for (let t = 0; t < this.tI.length; t++) {
      const i = 3 * this.tI[t], j = 3 * this.tJ[t], k = 3 * this.tK[t], l = 3 * this.tL[t];
      const r1x = x[j] - x[i], r1y = x[j + 1] - x[i + 1], r1z = x[j + 2] - x[i + 2];
      const r2x = x[k] - x[j], r2y = x[k + 1] - x[j + 1], r2z = x[k + 2] - x[j + 2];
      const r3x = x[l] - x[k], r3y = x[l + 1] - x[k + 1], r3z = x[l + 2] - x[k + 2];
      const tx = r1y * r2z - r1z * r2y, ty = r1z * r2x - r1x * r2z, tz = r1x * r2y - r1y * r2x;
      const ux = r2y * r3z - r2z * r3y, uy = r2z * r3x - r2x * r3z, uz = r2x * r3y - r2y * r3x;
      const tl2 = tx * tx + ty * ty + tz * tz, ul2 = ux * ux + uy * uy + uz * uz;
      if (tl2 < 1e-12 || ul2 < 1e-12) continue;
      const tl = Math.sqrt(tl2), ul = Math.sqrt(ul2);
      let c = (tx * ux + ty * uy + tz * uz) / (tl * ul);
      if (c > 1) c = 1;
      else if (c < -1) c = -1;
      let T, dT;
      switch (this.tN[t]) {
        case 1:
          T = c;
          dT = 1;
          break;
        case 2:
          T = 2 * c * c - 1;
          dT = 4 * c;
          break;
        case 3:
          T = 4 * c * c * c - 3 * c;
          dT = 12 * c * c - 3;
          break;
        default: {
          const c2 = c * c;
          T = ((32 * c2 - 48) * c2 + 18) * c2 - 1;
          dT = ((192 * c2 - 192) * c2 + 36) * c;
        }
      }
      const V = this.tV[t], ct = this.tC[t];
      eT += 0.5 * V * (1 - ct * T);
      if (g) {
        const dEdc = -0.5 * V * ct * dT;
        const gtx = (ux / ul - c * tx / tl) / tl, gty = (uy / ul - c * ty / tl) / tl, gtz = (uz / ul - c * tz / tl) / tl;
        const gux = (tx / tl - c * ux / ul) / ul, guy = (ty / tl - c * uy / ul) / ul, guz = (tz / tl - c * uz / ul) / ul;
        const d1x = r2y * gtz - r2z * gty, d1y = r2z * gtx - r2x * gtz, d1z = r2x * gty - r2y * gtx;
        const d2x = gty * r1z - gtz * r1y + (r3y * guz - r3z * guy);
        const d2y = gtz * r1x - gtx * r1z + (r3z * gux - r3x * guz);
        const d2z = gtx * r1y - gty * r1x + (r3x * guy - r3y * gux);
        const d3x = guy * r2z - guz * r2y, d3y = guz * r2x - gux * r2z, d3z = gux * r2y - guy * r2x;
        g[i] -= dEdc * d1x;
        g[i + 1] -= dEdc * d1y;
        g[i + 2] -= dEdc * d1z;
        g[j] += dEdc * (d1x - d2x);
        g[j + 1] += dEdc * (d1y - d2y);
        g[j + 2] += dEdc * (d1z - d2z);
        g[k] += dEdc * (d2x - d3x);
        g[k + 1] += dEdc * (d2y - d3y);
        g[k + 2] += dEdc * (d2z - d3z);
        g[l] += dEdc * d3x;
        g[l + 1] += dEdc * d3y;
        g[l + 2] += dEdc * d3z;
      }
    }
    for (let t = 0; t < this.oI.length; t++) {
      const i = 3 * this.oI[t], j = 3 * this.oJ[t], k = 3 * this.oK[t], l = 3 * this.oL[t];
      const ax = x[i] - x[j], ay = x[i + 1] - x[j + 1], az = x[i + 2] - x[j + 2];
      const bx = x[k] - x[j], by = x[k + 1] - x[j + 1], bz = x[k + 2] - x[j + 2];
      const cx = x[l] - x[j], cy = x[l + 1] - x[j + 1], cz = x[l + 2] - x[j + 2];
      const mx = ay * bz - az * by, my = az * bx - ax * bz, mz = ax * by - ay * bx;
      const ml2 = mx * mx + my * my + mz * mz, cl2 = cx * cx + cy * cy + cz * cz;
      if (ml2 < 1e-16 || cl2 < 1e-16) continue;
      const ml = Math.sqrt(ml2), cl = Math.sqrt(cl2);
      let f = (mx * cx + my * cy + mz * cz) / (ml * cl);
      if (f > 1) f = 1;
      else if (f < -1) f = -1;
      const s = Math.max(Math.sqrt(1 - f * f), 1e-8);
      const K = this.oF[t], C1 = this.oC1[t], C2 = this.oC2[t];
      eO += K * (this.oC0[t] + C1 * s + C2 * (2 * s * s - 1));
      if (g) {
        const dEdf = K * (C1 + 4 * C2 * s) * -f / s;
        const im = 1 / (ml * cl);
        const gmx = cx * im - f * mx / ml2, gmy = cy * im - f * my / ml2, gmz = cz * im - f * mz / ml2;
        const gcx = mx * im - f * cx / cl2, gcy = my * im - f * cy / cl2, gcz = mz * im - f * cz / cl2;
        const dax = by * gmz - bz * gmy, day = bz * gmx - bx * gmz, daz = bx * gmy - by * gmx;
        const dbx = gmy * az - gmz * ay, dby = gmz * ax - gmx * az, dbz = gmx * ay - gmy * ax;
        g[i] += dEdf * dax;
        g[i + 1] += dEdf * day;
        g[i + 2] += dEdf * daz;
        g[k] += dEdf * dbx;
        g[k + 1] += dEdf * dby;
        g[k + 2] += dEdf * dbz;
        g[l] += dEdf * gcx;
        g[l + 1] += dEdf * gcy;
        g[l + 2] += dEdf * gcz;
        g[j] -= dEdf * (dax + dbx + gcx);
        g[j + 1] -= dEdf * (day + dby + gcy);
        g[j + 2] -= dEdf * (daz + dbz + gcz);
      }
    }
    const vQ = this.vQ;
    for (let t = 0; t < this.vI.length; t++) {
      const i = 3 * this.vI[t], j = 3 * this.vJ[t];
      const dx = x[i] - x[j], dy = x[i + 1] - x[j + 1], dz = x[i + 2] - x[j + 2];
      const r2 = Math.max(dx * dx + dy * dy + dz * dz, 1e-6);
      const q2 = this.vX2[t] / r2;
      const q6 = q2 * q2 * q2;
      const q12 = q6 * q6;
      const D = this.vD[t];
      eV += D * (q12 - 2 * q6);
      let dEdrOverR = 12 * D * (q6 - q12) / r2;
      if (vQ) {
        const r = Math.sqrt(r2);
        if (this.distDep) {
          eE += vQ[t] / r2;
          dEdrOverR += -2 * vQ[t] / (r2 * r2);
        } else {
          eE += vQ[t] / r;
          dEdrOverR += -vQ[t] / (r2 * r);
        }
      }
      if (g) {
        g[i] += dEdrOverR * dx;
        g[i + 1] += dEdrOverR * dy;
        g[i + 2] += dEdrOverR * dz;
        g[j] -= dEdrOverR * dx;
        g[j + 1] -= dEdrOverR * dy;
        g[j + 2] -= dEdrOverR * dz;
      }
    }
    if (terms) {
      terms.stretch = eS;
      terms.bend = eB;
      terms.torsion = eT;
      terms.oop = eO;
      terms.vdw = eV;
      terms.elec = eE;
    }
    return eS + eB + eT + eO + eV + eE;
  }
};

// ../../../../../../../home/user/Chemwrite/src/chem/3d/index.ts
function optimizeGeometry(mol3d, opts = {}) {
  const ff = new UFF(mol3d, opts);
  const x = coordsOf(mol3d);
  const r = lbfgs((xx, g) => ff.energy(xx, g), x, {
    maxIter: opts.maxIter ?? 2e3,
    gradTol: opts.gradTol ?? 1e-3,
    maxStep: 0.3,
    onProgress: opts.onProgress
  });
  setCoords(mol3d, x);
  const terms = emptyTerms();
  const energy = ff.energy(x, null, terms);
  return { energy, terms, converged: r.converged, iterations: r.iterations, rmsGrad: r.rmsGrad };
}
function toXYZ(mol3d, comment) {
  const lines = [String(mol3d.atoms.length), (comment ?? mol3d.name ?? "").replace(/[\r\n]+/g, " ")];
  for (const a of mol3d.atoms) {
    const el = a.el === "R" || a.el === "*" ? "X" : a.el;
    const f = (v) => (v ?? 0).toFixed(6).padStart(12);
    lines.push(`${el.padEnd(2)} ${f(a.x)} ${f(a.y)} ${f(a.z)}`);
  }
  return lines.join("\n") + "\n";
}

// uff/bench_uff.ts
import { writeFileSync } from "node:fs";
var OUT = process.argv[2] ?? ".";
var KCAL_AMU_TO_A_FS2 = 4184e-7;
var KB_KCAL = 0.0019872043;
var SYSTEMS = [
  { name: "sn2_complex", smiles: "[OH-].CCl", note: "OH- + CH3Cl (same composition as xtb/MLIP sn2_complex)" },
  { name: "DA_pair", smiles: "C=CC=C.C=C", note: "butadiene + ethylene" },
  { name: "michael_w5", smiles: "C=CC(=O)OC.C[S-]" + ".O".repeat(5), note: "methyl acrylate + MeS- + 5 H2O" },
  { name: "michael_w14", smiles: "C=CC(=O)OC.C[S-]" + ".O".repeat(14), note: "methyl acrylate + MeS- + 14 H2O" },
  { name: "michael_w28", smiles: "C=CC(=O)OC.C[S-]" + ".O".repeat(28), note: "methyl acrylate + MeS- + 28 H2O" },
  ...process.env.BIG ? [
    { name: "water_100", smiles: Array(100).fill("O").join("."), note: "100 H2O cluster (300 atoms), scaling check" },
    { name: "water_333", smiles: Array(333).fill("O").join("."), note: "333 H2O cluster (999 atoms), scaling check" }
  ] : []
];
function median(a) {
  const s = [...a].sort((p, q) => p - q);
  const m = s.length >> 1;
  return s.length % 2 ? s[m] : 0.5 * (s[m - 1] + s[m]);
}
function timeIt(fn, minMs = 300, reps = 7) {
  let inner = 1;
  for (; ; ) {
    const t0 = performance.now();
    for (let i = 0; i < inner; i++) fn();
    const dt = performance.now() - t0;
    if (dt > minMs / reps) break;
    inner *= 2;
  }
  const per = [];
  for (let r = 0; r < reps; r++) {
    const t0 = performance.now();
    for (let i = 0; i < inner; i++) fn();
    per.push((performance.now() - t0) / inner);
  }
  return { medianMs: median(per), minMs: Math.min(...per), perCallUs: per.map((v) => v * 1e3) };
}
function packCompact(m, seed = 7) {
  let st = seed;
  const rnd = () => {
    st = st * 1103515245 + 12345 & 2147483647;
    return st / 2147483647;
  };
  const comps = m.components().sort((a, b) => b.length - a.length);
  const n = m.atoms.length;
  let R = Math.cbrt(3 * n * 10.5 / (4 * Math.PI));
  const placed = [];
  for (const comp of comps) {
    const c = [0, 0, 0];
    for (const i of comp) {
      c[0] += m.atoms[i].x;
      c[1] += m.atoms[i].y;
      c[2] += m.atoms[i].z;
    }
    for (let d = 0; d < 3; d++) c[d] /= comp.length;
    const local = comp.map((i) => [m.atoms[i].x - c[0], m.atoms[i].y - c[1], m.atoms[i].z - c[2]]);
    let ok = false;
    for (let tries = 0; !ok; tries++) {
      if (tries > 0 && tries % 500 === 0) R *= 1.05;
      const u = rnd() * 2 - 1, phi = rnd() * 2 * Math.PI, ang = rnd() * 2 * Math.PI;
      const ax = [Math.sqrt(1 - u * u) * Math.cos(phi), Math.sqrt(1 - u * u) * Math.sin(phi), u];
      const cs = Math.cos(ang), sn = Math.sin(ang);
      let p;
      do {
        p = [rnd() * 2 - 1, rnd() * 2 - 1, rnd() * 2 - 1];
      } while (p[0] ** 2 + p[1] ** 2 + p[2] ** 2 > 1);
      const pos = local.map((v) => {
        const dot4 = ax[0] * v[0] + ax[1] * v[1] + ax[2] * v[2];
        const cr = [ax[1] * v[2] - ax[2] * v[1], ax[2] * v[0] - ax[0] * v[2], ax[0] * v[1] - ax[1] * v[0]];
        return [0, 1, 2].map((d) => v[d] * cs + cr[d] * sn + ax[d] * dot4 * (1 - cs) + p[d] * R * (comps.length > 1 ? 1 : 0));
      });
      ok = true;
      for (let a = 0; a < comp.length && ok; a++) {
        for (const j of placed) {
          const dx = pos[a][0] - m.atoms[j].x, dy = pos[a][1] - m.atoms[j].y, dz = pos[a][2] - m.atoms[j].z;
          const heavy = m.atoms[j].el !== "H" && m.atoms[comp[a]].el !== "H";
          if (dx * dx + dy * dy + dz * dz < (heavy ? 2.7 * 2.7 : 1.9 * 1.9)) {
            ok = false;
            break;
          }
        }
      }
      if (ok) comp.forEach((i, k) => {
        m.atoms[i].x = pos[k][0];
        m.atoms[i].y = pos[k][1];
        m.atoms[i].z = pos[k][2];
      });
    }
    placed.push(...comp);
  }
}
var rows = [];
for (const sys of SYSTEMS) {
  const mol = parseSmiles(sys.smiles);
  const t0 = performance.now();
  const m3 = embed3D(mol, { seed: 1 });
  const tEmbed = performance.now() - t0;
  packCompact(m3);
  const t1 = performance.now();
  const opt = optimizeGeometry(m3);
  const tOpt = performance.now() - t1;
  const n = m3.atoms.length;
  writeFileSync(`${OUT}/uff_${sys.name}_opt.xyz`, toXYZ(m3, `${sys.name} UFF-optimised by Chirally TS UFF E=${opt.energy.toFixed(3)} kcal/mol`));
  for (const elec of [false, true]) {
    const ff = new UFF(m3, { electrostatics: elec });
    const x = coordsOf(m3);
    const g = new Float64Array(3 * n);
    for (let i = 0; i < 2e3; i++) ff.energy(x, g);
    const tg = timeIt(() => ff.energy(x, g));
    const masses = m3.atoms.map((a) => element(a.el).mass);
    const invm = new Float64Array(3 * n);
    for (let i = 0; i < n; i++) invm[3 * i] = invm[3 * i + 1] = invm[3 * i + 2] = KCAL_AMU_TO_A_FS2 / masses[i];
    const v = new Float64Array(3 * n);
    let seed = 12345;
    const rnd = () => {
      seed = seed * 1103515245 + 12345 & 2147483647;
      return seed / 2147483647;
    };
    const gauss = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(2 * Math.PI * rnd());
    for (let i = 0; i < n; i++) {
      const s = Math.sqrt(KB_KCAL * 300 * KCAL_AMU_TO_A_FS2 / masses[i]);
      for (let d = 0; d < 3; d++) v[3 * i + d] = s * gauss();
    }
    const dt = 0.5;
    const xm = Float64Array.from(x);
    let e = ff.energy(xm, g);
    const kin = () => {
      let k = 0;
      for (let i = 0; i < n; i++) {
        const m = masses[i];
        for (let d = 0; d < 3; d++) k += 0.5 * m * v[3 * i + d] ** 2;
      }
      return k / KCAL_AMU_TO_A_FS2;
    };
    const etot0 = e + kin();
    const step = () => {
      for (let j = 0; j < 3 * n; j++) {
        v[j] -= 0.5 * dt * g[j] * invm[j];
        xm[j] += dt * v[j];
      }
      e = ff.energy(xm, g);
      for (let j = 0; j < 3 * n; j++) v[j] -= 0.5 * dt * g[j] * invm[j];
    };
    for (let i = 0; i < 2e3; i++) step();
    const ts = timeIt(step);
    const etot1 = e + kin();
    const row = {
      engine: "UFF/TS node" + (elec ? " (+Coulomb, Gasteiger q)" : ""),
      system: sys.name,
      note: sys.note,
      atoms: n,
      counts: ff.counts,
      ms_per_gradient: +tg.medianMs.toFixed(5),
      ms_per_md_step: +ts.medianMs.toFixed(5),
      steps_per_s: Math.round(1e3 / ts.medianMs),
      fs_per_wall_s_dt0p5: Math.round(1e3 / ts.medianMs * 0.5),
      steps_per_60fps_frame: Math.floor(16.667 / ts.medianMs),
      etot_start: +etot0.toFixed(3),
      etot_end: +etot1.toFixed(3),
      embed_ms: elec ? void 0 : +tEmbed.toFixed(1),
      lbfgs_opt_ms: elec ? void 0 : +tOpt.toFixed(1),
      lbfgs_iters: elec ? void 0 : opt.iterations,
      lbfgs_converged: elec ? void 0 : opt.converged,
      OMP_NUM_THREADS: process.env.OMP_NUM_THREADS ?? "unset",
      js_threads: 1
    };
    rows.push(row);
    console.log(JSON.stringify(row));
  }
}
writeFileSync(`${OUT}/uff_timings.json`, JSON.stringify(rows, null, 1));
