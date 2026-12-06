// Runs only when a local engine is available:
//   uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/chirally_engine.py &
//   CHIRALLY_ENGINE_URL=ws://127.0.0.1:8766 npx vitest run tests/engine.integration.test.ts
import { describe, it, expect } from 'vitest';
import { RemoteEngine, SimSpec } from '../src/sim/engine';
import { Simulation } from '../src/sim/core';
import { BondPerceiver } from '../src/sim/bonds';
import { ELEMENTS } from '../src/chem/elements';

const URL = (globalThis as { process?: { env: Record<string, string | undefined> } }).process?.env.CHIRALLY_ENGINE_URL;
const mass = (z: number[]) => Float64Array.from(z, (n) => ELEMENTS[n].mass); // ELEMENTS is indexed by atomic number
const rcov = (z: number[]) => Float64Array.from(z, (n) => ELEMENTS[n].covRadius);
const spec = (numbers: number[], over: Partial<SimSpec> = {}): SimSpec => ({ numbers, charge: 0, uhf: 0, solvent: null, etemp: 300, method: 'GFN2-xTB', ...over });

const BH3_NH3 = {
  z: [5, 1, 1, 1, 7, 1, 1, 1],
  x: [0, 0, 0, 1.19, 0, 0, -0.595, 1.03, 0, -0.595, -1.03, 0, 0, 0, 2.6, 0.95, 0, 2.95, -0.475, 0.82, 2.95, -0.475, -0.82, 2.95],
  frag: [0, 0, 0, 0, 1, 1, 1, 1],
};
/** Two planar methyl radicals face to face, 5 Å apart. */
const METHYLS = {
  z: [6, 1, 1, 1, 6, 1, 1, 1],
  x: [0, 0, 0, 1.08, 0, 0, -0.54, 0.935, 0, -0.54, -0.935, 0, 0, 0, 5, 1.08, 0, 5, -0.54, 0.935, 5, -0.54, -0.935, 5],
  frag: [0, 0, 0, 0, 1, 1, 1, 1],
};

describe.skipIf(!URL)('simulation core with the local GFN2-xTB engine', () => {
  it('Relax: BH3 + NH3 forms the dative B-N bond', async () => {
    const eng = await RemoteEngine.connect(URL!);
    const s = new Simulation(eng, spec(BH3_NH3.z), Float64Array.from(BH3_NH3.x), mass(BH3_NH3.z), rcov(BH3_NH3.z), Int32Array.from(BH3_NH3.frag));
    await s.init();
    let info = await s.stepRelax();
    for (let k = 0; k < 400 && info.maxForce > 0.5; k++) info = await s.stepRelax();
    const p = new BondPerceiver(8, rcov(BH3_NH3.z)).update(s.x, s.result!.bonds, s.result!.charges);
    const bn = p.bonds.find((b) => b.i === 0 && b.j === 4);
    eng.close();
    expect(info.maxForce).toBeLessThan(0.5);
    expect(bn?.style).toBe('single');
    expect(s.distance(0, 4)).toBeLessThan(1.8);
    expect(p.fragmentCharge.length).toBe(1);
  }, 60000);

  for (const [uhf, label, expectBond] of [[0, 'singlet', true], [2, 'triplet', false]] as const) {
    it(`Collide: CH3• + CH3• as a ${label} ${expectBond ? 'bonds' : 'does not bond'}`, async () => {
      const eng = await RemoteEngine.connect(URL!);
      const s = new Simulation(eng, spec(METHYLS.z, { uhf }), Float64Array.from(METHYLS.x), mass(METHYLS.z), rcov(METHYLS.z), Int32Array.from(METHYLS.frag), { seed: 7, thermostat: 'staged' });
      await s.init();
      s.thermalize(300);
      s.launch([0, 1, 2, 3], [4, 5, 6, 7], 2);
      const t0 = performance.now();
      for (let k = 0; k < 1600; k++) await s.stepMD();
      const msPerStep = (performance.now() - t0) / 1600;
      const cc = s.result!.bonds.find((b) => b[0] === 0 && b[1] === 4)?.[2] ?? 0;
      eng.close();
      expect(s.scfFailures).toBe(0);
      if (expectBond) expect(cc).toBeGreaterThan(0.5);
      else expect(cc).toBeLessThan(0.3);
      expect(s.biasLabel(2)).toBe('spontaneous');
      expect(msPerStep).toBeLessThan(20);
      console.log(`${label}: C–C bond order ${cc.toFixed(2)}, ${msPerStep.toFixed(2)} ms per step including the round trip`);
    }, 120000);
  }
});
