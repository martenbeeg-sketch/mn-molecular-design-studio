import { Sphere3D } from 'molstar/lib/mol-math/geometry';
import { Vec3 } from 'molstar/lib/mol-math/linear-algebra';
import { DataLoci, Loci } from 'molstar/lib/mol-model/loci';
import { PluginStateObject, PluginStateTransform } from 'molstar/lib/mol-plugin-state/objects';
import { PluginContext } from 'molstar/lib/mol-plugin/context';
import { DistanceData, DistanceParams, DistanceRepresentation } from 'molstar/lib/mol-repr/shape/loci/distance';
import { Task } from 'molstar/lib/mol-task';
import { ParamDefinition } from 'molstar/lib/mol-util/param-definition';

export const ChargedGroupDistance3D = PluginStateTransform.BuiltIn({
    name: 'studio-charged-group-distance-3d',
    display: 'Charged group distance',
    from: PluginStateObject.Molecule.Structure,
    to: PluginStateObject.Shape.Representation3D,
    params: {
        centers: ParamDefinition.Value<[Vec3, Vec3]>([Vec3(), Vec3()], { isHidden: true }),
        ...DistanceParams,
    },
})({
    apply({ params }, context) {
        const plugin = context as PluginContext;
        return Task.create('Charged group distance', async (ctx) => {
            const centerLoci = (point: Vec3, label: string) => DataLoci('charged-group-center', point, [0],
                sphere => Sphere3D.set(sphere, point, 0), () => label);
            const loci: [Loci, Loci] = [
                centerLoci(params.centers[0], 'Protein charged group'),
                centerLoci(params.centers[1], 'Ligand charged group'),
            ];
            const data: DistanceData = { pairs: [{ loci }] };
            const repr = DistanceRepresentation({ webgl: plugin.canvas3d?.webgl,
                ...plugin.representation.structure.themes }, () => DistanceParams);
            await repr.createOrUpdate(params, data).runInContext(ctx);
            return new PluginStateObject.Shape.Representation3D({ repr, sourceData: data }, { label: 'Salt bridge' });
        });
    },
});
