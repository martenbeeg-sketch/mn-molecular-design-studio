import { BehaviorSubject } from 'rxjs';
import { OrderedSet } from 'molstar/lib/mol-data/int';
import { Structure, StructureElement, StructureProperties, Unit } from 'molstar/lib/mol-model/structure';
import { UnitIndex } from 'molstar/lib/mol-model/structure/structure/element/element';
import { PluginUIContext } from 'molstar/lib/mol-plugin-ui/context';
import { StateTransforms } from 'molstar/lib/mol-plugin-state/transforms';
import { StateObjectSelector } from 'molstar/lib/mol-state';
import { UniformColorThemeProvider } from 'molstar/lib/mol-theme/color/uniform';
import { Color } from 'molstar/lib/mol-util/color';

// Dark ribbon colours and pale backgrounds behind the native sequence letters.
const colors = {
  gap: [0xf29918, 0xffdc92],
  incomplete: [0xda4259, 0xffbac6],
  modified: [0x9644d9, 0xe2c4ff],
  excluded: [0xabb3bf, 0xcbd1da],
};
type Kind = keyof typeof colors;
export type PreparationMark = [string, number, string, string, Kind];

export function authorSite(loc: StructureElement.Location) {
  return {
    chainId: StructureProperties.chain.auth_asym_id(loc),
    residueNumber: StructureProperties.residue.auth_seq_id(loc),
    insertionCode: StructureProperties.residue.pdbx_PDB_ins_code(loc),
    residueName: StructureProperties.residue.label_comp_id(loc),
  };
}

// Mol* observes this theme when mounting its own sequence panel. Hover and
// active selection take precedence over the background, including in fullscreen.
export function enablePreparation(plugin: PluginUIContext) {
  plugin.customUIState.experimentalSequenceColorTheme = new BehaviorSubject(undefined);
}

export async function paintPreparation(plugin: PluginUIContext, structure: Structure,
    representation: StateObjectSelector, marks: PreparationMark[]) {
  const keys = new Map(marks.map(([chain, n, ins, name, kind]) => [JSON.stringify([chain, n, ins, name]), kind]));
  const lookup = (loc: StructureElement.Location) => {
    const site = authorSite(loc);
    return keys.get(JSON.stringify([site.chainId.trim() || '_', site.residueNumber, site.insertionCode.trim(), site.residueName]));
  };
  plugin.customUIState.experimentalSequenceColorTheme.next({
    provider: {
      ...UniformColorThemeProvider,
      factory: () => ({ color: (loc: StructureElement.Location) => {
        const kind = Unit.isAtomic(loc.unit) && lookup(loc);
        return Color(kind ? colors[kind][1] : -1);
      } }),
    },
  });

  // One layer per colour, independent of how many spans or chains are cut.
  const groups = new Map<Kind, StructureElement.Loci.Element[]>();
  for (const unit of structure.units) {
    if (!Unit.isAtomic(unit) || !keys.size) continue;
    const loc = StructureElement.Location.create(structure, unit);
    const indices = new Map<Kind, UnitIndex[]>();
    let kind: Kind | undefined, previous = -1;
    for (let i = 0; i < unit.elements.length; ++i) {
      loc.element = unit.elements[i];
      const residue = StructureElement.Location.residueIndex(loc);
      if (previous !== residue) {
        kind = lookup(loc);
        previous = residue;
      }
      if (!kind) continue;
      if (!indices.has(kind)) indices.set(kind, []);
      indices.get(kind)!.push(i as UnitIndex);
    }
    indices.forEach((list, k) => {
      if (!groups.has(k)) groups.set(k, []);
      groups.get(k)!.push({ unit, indices: OrderedSet.ofSortedArray(list) });
    });
  }
  const layers = Array.from(groups, ([k, elements]) => ({
    bundle: StructureElement.Bundle.fromLoci(StructureElement.Loci(structure, elements)),
    color: Color(colors[k][0]), clear: false,
  }));
  await plugin.build().to(representation).applyOrUpdate('dataset-preparation-colors',
    StateTransforms.Representation.OverpaintStructureRepresentation3DFromBundle, { layers }).commit();
}
