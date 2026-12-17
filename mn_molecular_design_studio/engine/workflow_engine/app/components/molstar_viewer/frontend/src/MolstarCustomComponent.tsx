import React, { useEffect } from "react";
import { DefaultPluginUISpec } from 'molstar/lib/mol-plugin-ui/spec';
import { createPluginUI } from 'molstar/lib/mol-plugin-ui';
import { renderReact18 } from 'molstar/lib/mol-plugin-ui/react18';
import { PluginUIContext } from "molstar/lib/mol-plugin-ui/context";
import { Asset } from "molstar/lib/mol-util/assets";
import { StateTransforms } from "molstar/lib/mol-plugin-state/transforms";
import { MolScriptBuilder as MS } from "molstar/lib/mol-script/language/builder";
import { StateObjectSelector } from "molstar/lib/mol-state";
import { Script } from "molstar/lib/mol-script/script";
import { Bundle } from "molstar/lib/mol-model/structure/structure/element/bundle";
import { Color } from "molstar/lib/mol-util/color";
import { StructureSelection, Structure, StructureProperties, Unit } from "molstar/lib/mol-model/structure";
import { Loci } from "molstar/lib/mol-model/loci";
import { DefaultSelectLociBindings, SelectLoci } from "molstar/lib/mol-plugin/behavior/dynamic/representation";
import { Binding } from "molstar/lib/mol-util/binding";
import { ButtonsType, ModifiersKeys } from "molstar/lib/mol-util/input/input-observer";
import { PluginConfig } from "molstar/lib/mol-plugin/config";
import { PluginCommands } from "molstar/lib/mol-plugin/commands";
import { authorSite, enablePreparation, paintPreparation, PreparationMark } from "./preparation";
import { parseResidueSelections } from "./residueSelection";
import { ChargedGroupDistance3D } from "./groupDistance";
import { createStructureRepresentationParams } from "molstar/lib/mol-plugin-state/helpers/structure-representation-params";
import { StructureElement } from "molstar/lib/mol-model/structure";
import { PLDDTConfidenceColorThemeProvider } from "molstar/lib/extensions/model-archive/quality-assessment/color/plddt";
import { getColorListFromName } from 'molstar/lib/mol-util/color/lists';
import { Mat4, Vec3 } from "molstar/lib/mol-math/linear-algebra";
import { Sphere3D } from "molstar/lib/mol-math/geometry";

import "./assets/style.css";
import { ChainVisualization, ColorParameters, ContigSegment, SequenceSelection, StreamlitComponentValue, StructureVisualization } from "./types";
import { toBytesFloat64 } from "./utils";
import { StructureRepresentationRegistry } from "molstar/lib/mol-repr/structure/registry";

interface Props {
  divName: string;
  showControls: boolean;
  showStructureTools?: boolean;
  minimalViewer?: boolean;
  selectionMode: boolean;
  pickResidue?: boolean;
  componentNames?: string[];
  preparationMarks?: PreparationMark[];
  contigs: ContigSegment[][];
  highlightedContig: ContigSegment & { structureIdx: number; } | null;
  updateStreamlitComponentValue: (value: StreamlitComponentValue) => void;
  structures: StructureVisualization[];
  forceReload?: boolean;
  sequenceHighlightColor?: string | null;
  sequenceHighlightIndices?: number[];
}

interface InnerProps {
  plugin: PluginUIContext | null;
  loadingPlugin: boolean;
  loadingPdb: boolean;
  structures: StateObjectSelector[];
  representations: StateObjectSelector[][];
  dockingBoxLoaded: boolean;
}

// TODO: review if there is no other way to do this (useMemo, useRef or something?)
// right now it works, we do not want useState as this would infinitely reload
const innerProps: InnerProps = { plugin: null, structures: [], representations: [], loadingPlugin: false, loadingPdb: false, dockingBoxLoaded: false };
const DOCKING_BOX_PROVIDER_REF = "mnpd-vina-docking-box-provider";

function MolstarCustomComponent(props: Props) {
  const interactionRefs = React.useRef<string[][]>([]);
  const [structureLoad, setStructureLoad] = React.useState(0);

  const applySequenceHighlights = () => {
    const wrapper = document.getElementById(props.divName);
    if (!wrapper) return;

    wrapper.querySelectorAll(".mnpd-sequence-highlighted-residue").forEach((el) => {
      el.classList.remove("mnpd-sequence-highlighted-residue");
    });

    if (!props.sequenceHighlightColor || !props.sequenceHighlightIndices?.length) return;

    const indices = new Set(props.sequenceHighlightIndices.map((idx) => String(idx)));
    wrapper.querySelectorAll(".msp-sequence-wrapper span[data-seqid]").forEach((el) => {
      const seqId = el.getAttribute("data-seqid");
      if (seqId && indices.has(seqId)) {
        el.classList.add("mnpd-sequence-highlighted-residue");
      }
    });
  };

  const initPlugin = async () => {
    if (innerProps.loadingPlugin || innerProps.plugin) return; // plugin is already being loaded or loaded
    const wrapper = document.getElementById(props.divName)!;
    innerProps.loadingPlugin = true;
    const defaultSpec = DefaultPluginUISpec();
    const plugin = await createPluginUI({
      target: wrapper,
      render: renderReact18,
      spec: {
        ...defaultSpec,
        behaviors: props.pickResidue ? defaultSpec.behaviors.map(behavior => behavior.transformer === SelectLoci
          ? { ...behavior, defaultParams: { bindings: {
            ...DefaultSelectLociBindings, clickToggle: Binding.Empty, clickToggleExtend: Binding.Empty,
            clickDeselectAllOnEmpty: Binding.Empty,
          } } } : behavior) : defaultSpec.behaviors,
        layout: {
          initial: {
            // showControls is actually about expanding the layout (showing the panels), not about showing the buttons
            // do not confuse with isExpanded which is about fullscreen mode :)
            showControls: props.showControls,
            // show panels in multiple columns, never in one column
            controlsDisplay: "landscape",
            regionState: {
              // sequence panel, keep it visible when showing panels
              top: props.minimalViewer ? "hidden" : "full",
              // left panel shows component tree, always hide it
              left: "hidden",
              // bottom panel shows log messages, always hide it
              bottom: "hidden",
              // right panel shows structure tools and representations
              right: props.showStructureTools === false ? "hidden" : "full"
            }
          }
        },
        components: {
          remoteState: 'none'
        },
        config: [
          [PluginConfig.VolumeStreaming.Enabled, true],
          [PluginConfig.Viewport.ShowExpand, false],            // hide the full screen button as we use the fullscreen
          [PluginConfig.Viewport.ShowToggleFullscreen, !props.minimalViewer],
          [PluginConfig.Viewport.ShowAnimation, props.structures.some((structure) => structure.trajectory?.format === "xtc")],
          [PluginConfig.Viewport.ShowXR, false],                // we also do not need AR/VR
          [PluginConfig.Viewport.ShowControls, !props.minimalViewer],
          [PluginConfig.Viewport.ShowSettings, !props.minimalViewer],
          [PluginConfig.Viewport.ShowSelectionMode, !props.minimalViewer && !props.pickResidue],
        ],
      }
    });

    // Add a possibility to color by pLDDT
    plugin.representation.structure.themes.colorThemeRegistry.add(PLDDTConfidenceColorThemeProvider);
    if (props.minimalViewer) plugin.canvas3d?.setProps({ renderer: { backgroundColor: Color(0xffffff) } });
    if (props.structures.some(structure => structure.interaction_distances != null)) {
      plugin.canvas3d?.setProps({ cameraFog: { name: 'off', params: {} }, cameraClipping: { far: false } });
    }

    if (props.preparationMarks) enablePreparation(plugin);

    // Turn on selection mode if requested
    if (props.pickResidue) {
      plugin.selectionMode = true;
      let eventId = 0;
      plugin.behaviors.interaction.click.subscribe(({ current, button, modifiers }) => {
        if (button !== ButtonsType.Flag.Primary || !ModifiersKeys.areNone(modifiers)) return;
        const loci = current.loci;
        if (!StructureElement.Loci.is(loci)) return;
        const location = StructureElement.Loci.getFirstLocation(loci);
        if (!location || !Unit.isAtomic(location.unit)) return;
        const first = authorSite(location);
        let rangeEnd;
        if (props.preparationMarks && loci.elements.length === 1) {
          // A native sequence drag produces one loci spanning the range.
          const last = StructureElement.Location.clone(location);
          StructureElement.Loci.forEachLocation(loci, loc => StructureElement.Location.copy(last, loc));
          const end = authorSite(last);
          if (end.chainId === first.chainId && (end.residueNumber !== first.residueNumber ||
              end.insertionCode !== first.insertionCode)) rangeEnd = end;
        }
        props.updateStreamlitComponentValue({
          sequenceSelections: [], rangeEnd,
          residuePick: { eventId: `${performance.timeOrigin}:${++eventId}`, ...first },
        });
      });
    } else if (props.selectionMode) {
      plugin.selectionMode = true;

      // When clicking the canvas, the selection is updated as well. We should reflect this in the component state as well.
      plugin.canvas3d?.interaction.click.subscribe(async (e) => {
        updateStreamlitSelections(plugin);
      });

      // Subscribe to user selection events
      plugin.behaviors.interaction.click.subscribe(async (e) => {
        updateStreamlitSelections(plugin);
      });
    }

    // Enable zooming in with Ctrl
    plugin.behaviors.canvas3d.initialized.subscribe((v) => {
      if (v) {
        const modifiers = plugin.canvas3d?.attribs.trackball.bindings.scrollZoom.triggers[0].modifiers;
        if (modifiers) {
          modifiers.control = true;
        }

        // Do not always prevent scrolling, only prevent it if ctrl key is pressed
        plugin.canvas3dContext!.input.noScroll = false;
        wrapper.addEventListener("wheel",
          (event) => {
            if (event.ctrlKey) {
              event.preventDefault();
            }
          },
          false
        );
      }
    });

    innerProps.plugin = plugin;
    innerProps.loadingPlugin = false;
    await loadData(props.structures);
    prevStructuresRef.current = props.structures;
    setStructureLoad(load => load + 1);
    const box = props.structures[0]?.docking_box;
    if (props.minimalViewer && box) {
      plugin.managers.camera.focusSphere(Sphere3D.create(Vec3.create(...box.center), Math.max(35, Math.max(...box.size) * 1.8)), { durationMs: 0, extraRadius: 0 });
    }
    setTimeout(applySequenceHighlights, 250);
  };

  const updateStreamlitSelections = (plugin: PluginUIContext) => {
    const entry = plugin.managers.structure.selection.state.entries.entries().next().value;
    if (!entry || !entry[1].selection.elements[0]) {
      props.updateStreamlitComponentValue({
        sequenceSelections: []
      });
      return;
    }

    const selections: SequenceSelection[] = [];

    for (let chainIdx = 0; chainIdx < entry[1].selection.elements.length; chainIdx++) {
      const lociElement = entry[1].selection.elements[chainIdx];
      let atomsArray: number[];
      if (typeof lociElement.indices === "number") {
        // @ts-ignore
        const tmp = new Int32Array(toBytesFloat64(lociElement.indices));
        const startIdx = tmp[0];
        // do not consider the next residue, that's why the - 1
        const endIdx = tmp[1] - 1;
        atomsArray = getRange([startIdx, endIdx]);
      } else {
        // @ts-ignore
        atomsArray = Array.from(lociElement.indices);
      }

      let currentChain = "?";
      const currentResidues: number[] = [];
      const seenResidues = new Set<number>();
      const location = StructureElement.Location.create(entry[1].selection.structure);
      location.unit = lociElement.unit;

      for (const atomIndex of atomsArray) {
        location.element = lociElement.unit.elements[atomIndex];
        currentChain = StructureProperties.chain.auth_asym_id(location);
        const residue = StructureProperties.residue.auth_seq_id(location);
        if (!seenResidues.has(residue)) {
          seenResidues.add(residue);
          currentResidues.push(residue);
        }
      }

      selections.push({
        chainId: currentChain,
        residues: currentResidues
      });
    }

    props.updateStreamlitComponentValue({
      sequenceSelections: selections
    });
  };

  const parseSelections = (selections: string[]): SequenceSelection[] => {
    return parseResidueSelections(selections).map(({ chainId, residues, insertionCode }) => ({
      chainId, residues, insertionCode,
    }));
  };

  const addSelections = async (selections: string[] | null, structureIdx: number) => {
    if (!innerProps.plugin) return;
    if (!selections || selections.length === 0) return;

    const parsed = parseSelections(selections);

    for (const parsedSel of parsed) {
      const sel = getSelectionFromChainAuthId(innerProps.plugin!, parsedSel.chainId, parsedSel.residues,
        structureIdx, false, parsedSel.insertionCode);
      const loci = StructureSelection.toLociWithSourceUnits(sel);
      innerProps.plugin.managers.structure.selection.fromLoci("add", loci);
    }

    if (!props.pickResidue) props.updateStreamlitComponentValue({ sequenceSelections: parsed });
  };

  const removeLoadedData = async () => {
    if (innerProps.loadingPdb) return;
    if (innerProps.dockingBoxLoaded) {
      const update = innerProps.plugin!.build();
      update.delete(DOCKING_BOX_PROVIDER_REF);
      await update.commit();
      innerProps.dockingBoxLoaded = false;
    }
    for (const structure of innerProps.structures) {
      if (structure) {
        const update = innerProps.plugin!.build();
        update.delete(structure);
        await update.commit();
      }
    }

    innerProps.structures = [];
    innerProps.representations = [];
  };

  const addDockingBox = async (dockingBox: StructureVisualization["docking_box"]) => {
    const plugin = innerProps.plugin;
    if (!plugin || !dockingBox) return;
    const { center, size } = dockingBox;
    if (center.length !== 3 || size.length !== 3 || ![...center, ...size].every(Number.isFinite)) return;
    const bottomLeft = Vec3.create(center[0] - size[0] / 2, center[1] - size[1] / 2, center[2] - size[2] / 2);
    const topRight = Vec3.create(center[0] + size[0] / 2, center[1] + size[1] / 2, center[2] + size[2] / 2);
    const parameters = { bottomLeft, topRight, radius: 0.14, color: Color(0xc94b9b) };
    const snapshot = innerProps.dockingBoxLoaded ? plugin.canvas3d?.camera.getSnapshot() : undefined;
    if (innerProps.dockingBoxLoaded) {
      // Recreate the shape provider on box changes. Updating the existing
      // provider can leave its rendered geometry stale in Mol* after a
      // Streamlit number-input edit, even though the provider parameters move.
      await plugin.build().delete(DOCKING_BOX_PROVIDER_REF).commit();
      innerProps.dockingBoxLoaded = false;
    }
    const update = plugin.build();
    update.toRoot()
      .apply(StateTransforms.Shape.BoxShape3D, parameters, { ref: DOCKING_BOX_PROVIDER_REF })
      .apply(StateTransforms.Representation.ShapeRepresentation3D);
    await update.commit();
    if (snapshot) plugin.managers.camera.setSnapshot(snapshot, 0);
    innerProps.dockingBoxLoaded = true;
  };

  const loadData = async (structures: StructureVisualization[]) => {
    if (innerProps.loadingPdb) return;
    innerProps.loadingPdb = true;

    try {
      innerProps.representations = new Array(structures.length).fill([]);
      innerProps.structures = new Array(structures.length).fill(null);

      for (let i = 0; i < structures.length; i++) {
        const structToLoad = structures[i];
        await loadPdb(structToLoad, i);
        await addDockingBox(structToLoad.docking_box);
        if (props.contigs[i] && props.contigs[i].length) {
          await overPaintStructureByContigs(i);
          addContigLabelsAtEnds(i);
          addContigLabelsInMiddle(i);
          addLinesBetweenContigs(i);
        }
        if ("highlighted_selections" in structures[i]) {
          addSelections(structures[i].highlighted_selections, i);
        }
        if ("chains" in structures[i]) {
          await addSpecialChainVisualizations(structures[i].chains, i);
        }
        await addInteractionPocket(structToLoad, i);
        await setInteractionDistances(structToLoad.interaction_distances, i);
        if (structToLoad.interaction_focus) focusInteraction(structToLoad, i);
      }
    } finally {
      innerProps.loadingPdb = false;
    }
  };

  const isUrl = (pdb: string) => {
    return pdb.startsWith("http://") || pdb.startsWith("https://");
  };

  const getColorParameters = (color: string, colorParams: ColorParameters | null, plugin: PluginUIContext) => {
    if (color === "uniform") {
      return {
        color,
        colorParams: {
          ...colorParams,
          ...{
            // Use the application-wide protein green when callers omit a
            // color, so newly added Mol* viewers share the same default.
            value: Color(colorParams?.value ? parseInt(colorParams.value, 16) : 0x318c70)
          }
        }
      } as const;
    }
    else if (color === "chain-id") {
      return {
        color,
        colorParams: {
          ...colorParams,
          ...{
            // see https://github.com/molstar/molstar/blob/master/src/mol-util/color/lists.ts
            palette: { name: "colors", params: { list: { colors: getColorListFromName(colorParams?.palette || "pastel-1").list } } }
          }
        }
      } as const;
    }
    else if (color === "plddt") {

      const PLDDTLabelProvider = {
        label: (loci: any) => {
          if (StructureElement.Loci.is(loci)) {
            const loc = StructureElement.Loci.getFirstLocation(loci);
            if (!loc) return;
            const bFactor = StructureProperties.atom.B_iso_or_equiv(loc);
            return `pLDDT: ${bFactor}`;
          }
          return "";
        },
      };

      // add a label provider including the pLDDT value
      plugin.managers.lociLabels.addProvider(PLDDTLabelProvider);

      // return {
      //   color: "uncertainty", // the scores are taken from the B-factor value
      //   colorParams: {
      //     value: 0.5,
      //     domain: [0, 100], // this is not exactly the pLDDT color scheme, but works fine
      //     list: {
      //       colors: [Color(0x0053d6), Color(0x65cbf3), Color(0xffdb13), Color(0xff7d45)],
      //     },
      //   }
      // } as const;

      return {
        color: "plddt-confidence"
      } as const;
    }

    // default
    return { color, colorParams } as const;
  };

  const loadPdb = async (structureToLoad: StructureVisualization, structureIdx: number) => {
    const plugin = innerProps.plugin!;
    if (!plugin) {
      return;
    }

    if (innerProps.structures && innerProps.structures[structureIdx]) {
      // remove current structure if any was present before
      const update = plugin.build();
      update.delete(innerProps.structures[structureIdx]);
      await update.commit();
    }

    let data: StateObjectSelector;
    let trajectory: StateObjectSelector;
    let model: StateObjectSelector | undefined;

    if (structureToLoad.trajectory?.format === "xtc") {
      data = await plugin.builders.data.rawData({
        data: structureToLoad.pdb,
        label: "BioEmu topology",
      });
      trajectory = await plugin.builders.structure.parseTrajectory(data, "mmcif");
      const topologyModel = await plugin.builders.structure.createModel(trajectory);
      const coordinateBytes = Uint8Array.from(atob(structureToLoad.trajectory.coordinates_base64), (character) => character.charCodeAt(0));
      const coordinateData = await plugin.builders.data.rawData({
        data: coordinateBytes,
        label: "BioEmu XTC coordinates",
      });
      const xtcProvider = plugin.dataFormats.get("xtc");
      if (!xtcProvider) throw new Error("Mol* XTC coordinates provider is unavailable.");
      const coordinates = await xtcProvider.parse(plugin, coordinateData);
      model = await plugin.state.data.build()
        .toRoot()
        .apply(StateTransforms.Model.TrajectoryFromModelAndCoordinates, {
          modelRef: topologyModel.ref,
          coordinatesRef: coordinates.ref,
        }, { dependsOn: [topologyModel.ref, coordinates.ref] })
        .apply(StateTransforms.Model.ModelFromTrajectory, { modelIndex: 0 })
        .commit();
    } else if (isUrl(structureToLoad.pdb)) {
      data = await plugin.builders.data.download({
        url: Asset.Url(structureToLoad.pdb),
        isBinary: false
      }, { state: { isGhost: true } });

      if (structureToLoad.pdb.includes(".pdb")) {
        trajectory = await plugin.builders.structure.parseTrajectory(data, "pdb");
      }
      else {
        trajectory = await plugin.builders.structure.parseTrajectory(data, "mmcif");
      }
    }
    else {
      if (structureToLoad.pdb.includes("loop_")) {
        data = await plugin.builders.data.rawData({
          data: structureToLoad.pdb
        });

        trajectory = await plugin.builders.structure.parseTrajectory(data, "mmcif");
      }
      else {
        // A special case where we add custom labels to the structure.
        const stringsToPrepend = [];

        if (structureToLoad.chains) {
          for (let i = 0; i < structureToLoad.chains.length; i++) {
            const chain = structureToLoad.chains[i];
            if (chain.label) {
              const stringToPrepend = `COMPND    MOL_ID: ${i + 1};\nCOMPND   2 MOLECULE: ${chain.label};\nCOMPND   3 CHAIN: ${chain.chain_id};`;
              stringsToPrepend.push(stringToPrepend);
            }
          }
        }

        const dataToPrepend = stringsToPrepend.join("\n") + "\n";
        const newPdb = dataToPrepend + structureToLoad.pdb;

        data = await plugin.builders.data.rawData({
          data: newPdb
        });

        trajectory = await plugin.builders.structure.parseTrajectory(data, "pdb");
      }
    }

    if (!model) {
      model = await plugin.builders.structure.createModel(trajectory);
    }
    const structure = await plugin.builders.structure.createStructure(model, { name: 'model', params: {} });

    const polymer = await plugin.builders.structure.tryCreateComponentStatic(structure, 'polymer');

    if (polymer && structureToLoad.representation_type) {
      const repTypes: StructureRepresentationRegistry.BuiltIn[] = structureToLoad.representation_type.split("+") as StructureRepresentationRegistry.BuiltIn[];
      for (const repType of repTypes) {
        // @ts-ignore - here we are using the getColorParameters which raises an error but is in fact correct
        const representation: StateObjectSelector = await plugin.builders.structure.representation.addRepresentation(polymer, {
          type: repType,
          ...getColorParameters(structureToLoad.color, structureToLoad.color_params, plugin),
        });

        innerProps.representations[structureIdx].push(representation);
      }
    }

    innerProps.structures[structureIdx] = structure;

    if (structureToLoad.representation_type) {
      if (props.componentNames?.length) {
        // Some ligands (e.g. T3) resemble modified amino acids to the PDB parser.
        // Match the identities used by the Datasets component check instead.
        const other = await plugin.builders.structure.tryCreateComponentFromExpression(structure,
          MS.struct.generator.atomGroups({
            'residue-test': MS.core.set.has([MS.set(...props.componentNames), MS.ammp('label_comp_id')]),
          }), 'dataset-components', { label: 'Non-polymer components' });
        if (other) await plugin.builders.structure.representation.addRepresentation(other, { type: 'ball-and-stick' });
      }
      const shownGroups = ["ligand", "nucleic", "lipid", "branched", "non-standard", "coarse"] as const;

      for (const group of shownGroups) {
        if (props.componentNames && (group === "non-standard" || group === "ligand" || group === "lipid")) continue;
        const component = await plugin.builders.structure.tryCreateComponentStatic(structure, group);
        if (component) {
          await plugin.builders.structure.representation.addRepresentation(component, {
            type: 'ball-and-stick',
          });
        }

        if (group === "branched") {
          if (component) {
            await plugin.builders.structure.representation.addRepresentation(component, {
              type: 'carbohydrate',
            });
          }
        }
      }
    }

    if (structureToLoad.transform_matrix) {
      // This is a validated, externally supplied display transform. The
      // viewer never estimates or fits a transform from structure contents.
      const matrix = Mat4.ofRows(structureToLoad.transform_matrix as any);
      const update = plugin.state.data.build().to(structure).insert(
        StateTransforms.Model.TransformStructureConformation,
        { transform: { name: "matrix", params: { data: matrix, transpose: false } } },
      );
      await plugin.runTask(plugin.state.data.updateTree(update));
    }

    return [model, structure, polymer];
  };

  const overPaintStructureByContigs = async (structureIdx: number) => {
    if (!innerProps.plugin || !innerProps.structures || !innerProps.representations) return;

    const builder = innerProps.plugin.state.data.build();

    type Params = {
      bundle: Bundle;
      color: Color;
      clear: boolean;
    };

    const params: Params[] = [];

    props.contigs[structureIdx].forEach((e, i) => {
      const range = Array.from(new Array(e.end - e.start + 1), (x, i) => i + e.start);
      const bundle = Bundle.fromSelection(getSelectionFromChainAuthId(innerProps.plugin!, e.chain, range, structureIdx));
      params.push({ bundle: bundle, color: Color.fromHexString((e.color ?? "#808080").replace("#", "0x")), clear: false });
    });

    innerProps.representations[structureIdx].map(
      rep => builder.to(rep).apply(StateTransforms.Representation.OverpaintStructureRepresentation3DFromBundle, { layers: params })
    );

    await builder.commit();
  };

  const getRange = (arr: number[]) => {
    const start = arr[0];
    const end = arr[arr.length - 1] - start + 1;
    const range = Array.from(new Array(end), (x, i) => i + start);

    return range;
  };

  const addContigLabelsAtEnds = (structureIdx: number) => {
    if (!innerProps.plugin) return;

    // keep just the first and last elements of the array
    const segments = props.contigs[structureIdx].filter(e => e.start)
    const arrays: number[] = segments.flatMap((e: ContigSegment) => [e.start, e.end]);
    const labels: string[] = segments.flatMap((e: ContigSegment) => [
      e.start_label || "",
      e.end_label || ""
    ]);
    const chains: string[] = segments.flatMap((e: ContigSegment) => [e.chain, e.chain]);
    const textColors: Color[] = segments.flatMap((e: ContigSegment) => [Color.fromHexString((e.color ?? "#808080").replace("#", "0x")), Color(0xffffff)]);
    const borderColors: Color[] = segments.flatMap((e: ContigSegment) => [Color(0xffffff), Color.fromHexString((e.color ?? "#808080").replace("#", "0x"))]);

    arrays.forEach((arr, idx) => {
      if (!labels[idx]) {
        return;
      }
      const sel = getSelectionFromChainAuthId(innerProps.plugin!, chains[idx], [arr], structureIdx, true);
      const loci = StructureSelection.toLociWithSourceUnits(sel);

      const options = {
        labelParams: {
          customText: labels[idx],
        },
        visualParams: {
          scaleByRadius: false,
          sizeFactor: 1,
          textSize: 2,
          textColor: textColors[idx],
          borderColor: borderColors[idx],
          offsetZ: 2,
        }
      };

      innerProps.plugin!.managers.structure.measurement.addLabel(loci, options);
    });
  };

  const addLinesBetweenContigs = (structureIdx: number) => {
    // TODO: this applies now every time
    if (!innerProps.plugin) return;

    // keep just the first and last elements of the array
    const segments = props.contigs[structureIdx].filter((e) => e.start)
    const arrays: number[] = segments.flatMap((e: ContigSegment) => [e.start, e.end]);
    const chains: string[] = segments.flatMap((e: ContigSegment) => [e.chain, e.chain]);
    const colors: Color[] = segments.flatMap((e: ContigSegment) => [
      Color.fromHexString((e.color ?? "#808080").replace("#", "0x")),
      Color.fromHexString((e.color ?? "#808080").replace("#", "0x"))
    ]);

    // Add "linkers" between pairs of contigs
    for (let i = 1; i < arrays.length - 1; i += 2) {
      if (chains[i] == chains[i + 1] && arrays[i] + 1 == arrays[i + 1]) {
        continue; // skip if the contigs are actually continuous
      }
      const firstLoci = StructureSelection.toLociWithSourceUnits(
        getSelectionFromChainAuthId(innerProps.plugin!, chains[i], [arrays[i]], structureIdx, true)
      );
      const secondLoci = StructureSelection.toLociWithSourceUnits(
        getSelectionFromChainAuthId(innerProps.plugin!, chains[i + 1], [arrays[i + 1]], structureIdx, true)
      );

      const options = {
        visualParams: {
          customText: " ", // no label
          scaleByRadius: false,
          sizeFactor: 1,
          linesColor: colors[i],
          dashLength: 0.2
        }
      };

      innerProps.plugin!.managers.structure.measurement.addDistance(firstLoci, secondLoci, options);
    };
  };

  const highlightSelection = (chainId: string, residues: number[], structureIdx: number) => {
    if (!innerProps.plugin) return;

    const sel = getSelectionFromChainAuthId(innerProps.plugin, chainId, residues, structureIdx);
    const loci = StructureSelection.toLociWithSourceUnits(sel);
    innerProps.plugin.managers.interactivity.lociHighlights.highlightOnly({ loci });
  };

  const addContigLabelsInMiddle = (structureIdx: number) => {
    if (!innerProps.plugin) return;

    const segments = props.contigs[structureIdx].filter((segment) => segment.middle_label);

    // we need to connect array 1 with 2, 2 with 3, and so on...
    // so, first, let's transform the original arrays
    segments.forEach((segment, idx) => {

      const middleElement = Math.ceil((segment.start + segment.end) / 2);

      const sel = getSelectionFromChainAuthId(innerProps.plugin!, segment.chain, [middleElement], structureIdx, true);
      const loci = StructureSelection.toLociWithSourceUnits(sel);

      const options = {
        labelParams: {
          customText: segment.middle_label ?? "",
        },
        visualParams: {
          scaleByRadius: false,
          sizeFactor: 1,
          textSize: 3,
          textColor: Color(0x0),
          borderColor: Color.fromHexString((segment.color ?? "#808080").replace("#", "0x")),
          offsetZ: 2,
        }
      };

      innerProps.plugin!.managers.structure.measurement.addLabel(loci, options);
    });
  };

  const getSelectionFromChainAuthId = (plugin: PluginUIContext, chainId: string, positions: number[], structureIdx: number, backboneOnly: boolean = false, insertionCode: string | null = null) => {
    // In reality, this is not the right type - check the argument of MS.struct.generator.atomGroups()
    const authorNumberTest = MS.core.set.has([MS.set(...positions), MS.struct.atomProperty.macromolecular.auth_seq_id()]);
    const residueTest = insertionCode === null ? authorNumberTest : MS.core.logic.and([
      authorNumberTest,
      MS.core.rel.eq([MS.struct.atomProperty.macromolecular.pdbx_PDB_ins_code(), insertionCode]),
    ]);
    const groups: {
      'chain-test': any;
      'residue-test': any;
      'group-by': any;
      'atom-test'?: any;
    } = {
      'chain-test': MS.core.rel.eq([MS.struct.atomProperty.macromolecular.auth_asym_id(), chainId]),
      'residue-test': residueTest,
      'group-by': MS.struct.atomProperty.macromolecular.residueKey()
    };
    if (backboneOnly) {
      groups['atom-test'] = MS.core.set.has([
        MS.core.type.set(['C', 'N', 'CA', 'O'].map(MS.atomName)),
        MS.ammp('label_atom_id')
      ]);
    }
    const query = MS.struct.generator.atomGroups(groups);
    return Script.getStructureSelection(query, plugin.managers.structure.hierarchy.current.structures[structureIdx].cell.obj!.data);
  };

  const getAtomSelection = (plugin: PluginUIContext, ids: number[], chainGroupId: number | undefined, structureIdx: number) => {
    const fixedIds = chainGroupId !== undefined ? ids.map((id) => id + chainGroupId) : ids;
    const query = MS.struct.generator.atomGroups({
      'atom-test': MS.core.set.has([MS.set(...fixedIds), MS.struct.atomProperty.macromolecular.id()])
    });
    return Script.getStructureSelection(query, plugin.managers.structure.hierarchy.current.structures[structureIdx].cell.obj!.data);
  };

  const addInteractionPocket = async (structure: StructureVisualization, index: number) => {
    const plugin = innerProps.plugin;
    if (!plugin || !structure.pocket_atoms?.length) return;
    const selection = await plugin.builders.structure.tryCreateComponentFromExpression(
      innerProps.structures[index],
      MS.struct.generator.atomGroups({
        'atom-test': MS.core.set.has([MS.set(...structure.pocket_atoms), MS.struct.atomProperty.macromolecular.id()]),
      }),
      'interaction-pocket',
      { label: 'Binding pocket' },
    );
    if (selection) await plugin.builders.structure.representation.addRepresentation(selection, {
      type: 'ball-and-stick',
      color: 'element-symbol',
    });
    if (structure.focus_atoms?.length) {
      const focus = StructureSelection.toLociWithSourceUnits(getAtomSelection(plugin, structure.focus_atoms, undefined, index));
      plugin.managers.camera.focusLoci(focus, { minRadius: 9, extraRadius: 4, durationMs: 0 });
    }
  };

  const setInteractionDistances = async (distances: StructureVisualization['interaction_distances'], index: number) => {
    const plugin = innerProps.plugin;
    if (!plugin) return;
    const prior = (interactionRefs.current[index] || []).filter(ref => plugin.state.data.cells.has(ref));
    if (prior.length) {
      const update = plugin.build();
      prior.forEach(ref => update.delete(ref));
      await update.commit();
    }
    interactionRefs.current[index] = [];
    for (const distance of distances || []) {
      const customText = distance.selected ? distance.label : ' ';
      const visualParams = {
        linesColor: Color.fromHexStyle(distance.color),
        dashLength: distance.dash_length,
        sizeFactor: distance.selected ? 1.8 : 1,
      };
      if (distance.centers) {
        const [protein, ligand] = distance.centers;
        const added = await plugin.build().to(innerProps.structures[index]).apply(ChargedGroupDistance3D, {
          centers: [Vec3.create(...protein), Vec3.create(...ligand)], customText, offsetY: 0.6, ...visualParams,
        }).commit();
        interactionRefs.current[index].push(added.ref);
        continue;
      }
      const loci = distance.atoms.map(serial =>
        StructureSelection.toLociWithSourceUnits(getAtomSelection(plugin, [serial], undefined, index)));
      if (loci.length !== 2 || loci.some(locus => StructureElement.Loci.size(locus) !== 1)) continue;
      const added = await plugin.managers.structure.measurement.addDistance(loci[0], loci[1], { customText, visualParams });
      if (added) interactionRefs.current[index].push(added.selection.ref);
    }
  };

  const focusInteraction = (structure: StructureVisualization, index: number) => {
    const plugin = innerProps.plugin;
    const canvas = plugin?.canvas3d;
    const selection = structure.interaction_focus;
    const atoms = selection?.atoms ?? structure.focus_atoms;
    if (!plugin || !canvas || !atoms?.length) return;
    const loci = StructureSelection.toLociWithSourceUnits(getAtomSelection(plugin, atoms, undefined, index));
    if (selection?.direction && selection.up) {
      const sphere = Loci.getBoundingSphere(loci);
      if (!sphere) return;
      const snapshot = canvas.camera.getInvariantFocus(sphere.center, Math.max(4.5, sphere.radius + 3.2),
        Vec3.create(...selection.up), Vec3.create(...selection.direction));
      canvas.requestCameraReset({ durationMs: 350, snapshot });
    } else {
      plugin.managers.camera.focusLoci(loci, { minRadius: selection ? 6 : 9, extraRadius: 4, durationMs: 350 });
    }
  };

  const addSpecialChainVisualizations = async (chainVisualizations: ChainVisualization[] | null, structureIdx: number) => {
    if (!innerProps.plugin || !chainVisualizations) return;

    for (let chainVisIdx = 0; chainVisIdx < chainVisualizations.length; chainVisIdx++) {
      const chainVis = chainVisualizations[chainVisIdx];
      const builder = innerProps.plugin.state.data.build();
      const groupRef = `chain_${chainVis.chain_id}_${structureIdx}_${chainVisIdx}`;
      const group = builder.to(innerProps.structures[structureIdx]).apply(StateTransforms.Misc.CreateGroup, { label: groupRef }, { ref: groupRef });

      let expr;

      if (chainVis.residues && chainVis.residues.length > 0) {
        expr = MS.struct.generator.atomGroups({
          'chain-test': MS.core.rel.eq([MS.struct.atomProperty.macromolecular.auth_asym_id(), chainVis.chain_id]),
          'residue-test': MS.core.set.has([MS.set(...chainVis.residues), MS.struct.atomProperty.macromolecular.auth_seq_id()]),
          'group-by': MS.struct.atomProperty.macromolecular.residueKey()
        });
      } else {
        expr = MS.struct.generator.atomGroups({
          'chain-test': MS.core.rel.eq([MS.struct.atomProperty.macromolecular.auth_asym_id(), chainVis.chain_id]),
        });
      }

      const expr2 = MS.struct.modifier.wholeResidues({ 0: expr });
      const selection = group.apply(StateTransforms.Model.StructureSelectionFromExpression, { expression: expr2 });

      const repTypes: StructureRepresentationRegistry.BuiltIn[] = chainVis.representation_type.split("+") as StructureRepresentationRegistry.BuiltIn[];
      for (const repType of repTypes) {
        // @ts-ignore - here we are using the getColorParameters which raises an error but is in fact correct
        selection.apply(StateTransforms.Representation.StructureRepresentation3D, createStructureRepresentationParams(innerProps.plugin, innerProps.structures[structureIdx].data, {
          type: repType,
          size: "physical",
          sizeParams: { scale: 1.05 },
          ...getColorParameters(chainVis.color, chainVis.color_params, innerProps.plugin),
        }));
        // here we can store the chain representations somewhere?
      }

      await builder.commit();
    }
  };

  useEffect(() => {
    initPlugin();
    // to fix this warning, we might move initPlugin into the effect, but this would mean almost everything is in the effect...
    // this happens almost everywhere
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  useEffect(() => {
    const plugin = innerProps.plugin;
    if (!plugin) return;
    void PluginCommands.Layout.Update(plugin, {
      state: {
        regionState: {
          ...plugin.layout.state.regionState,
          right: props.showStructureTools === false ? "hidden" : "full",
        },
      },
    });
  }, [props.showStructureTools]);

  useEffect(() => {
    if (!props.highlightedContig) return;
    highlightSelection(props.highlightedContig.chain, getRange([props.highlightedContig.start, props.highlightedContig.end]), props.highlightedContig.structureIdx);
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [props.highlightedContig]);

  // Update the box and selections in place so editing a pocket keeps the camera.
  const prevStructuresRef = React.useRef<Partial<StructureVisualization>[]>([]);
  useEffect(() => {
    const plugin = innerProps.plugin;
    if (!plugin || innerProps.loadingPdb || prevStructuresRef.current === props.structures) return;
    const stripSelections = (structures: StructureVisualization[]) =>
      structures.map(({ highlighted_selections, docking_box, interaction_distances, interaction_focus, ...rest }) => rest as Partial<StructureVisualization>);

    const prevStripped = JSON.stringify(stripSelections(prevStructuresRef.current as StructureVisualization[]));
    const currStripped = JSON.stringify(stripSelections(props.structures));

    const previous = prevStructuresRef.current;
    const run = async () => {
      if (prevStripped !== currStripped) {
        await removeLoadedData();
        await loadData(props.structures);
        setStructureLoad(load => load + 1);
      } else {
        const oldBoxes = JSON.stringify(previous.map(s => s.docking_box));
        const newBoxes = JSON.stringify(props.structures.map(s => s.docking_box));
        if (oldBoxes !== newBoxes) {
          const box = props.structures.find(s => s.docking_box)?.docking_box;
          if (box) {
            await addDockingBox(box);
          } else if (innerProps.dockingBoxLoaded) {
            await plugin.build().delete(DOCKING_BOX_PROVIDER_REF).commit();
            innerProps.dockingBoxLoaded = false;
          }
        }
        if (JSON.stringify(previous.map(s => s.highlighted_selections)) !== JSON.stringify(props.structures.map(s => s.highlighted_selections))) {
          plugin.managers.interactivity.lociSelects.deselectAll();
          props.structures.forEach((s, idx) => addSelections(s.highlighted_selections, idx));
        }
        for (let index = 0; index < props.structures.length; index++) {
          const structure = props.structures[index];
          const distances = structure.interaction_distances;
          if (JSON.stringify(previous[index]?.interaction_distances) !== JSON.stringify(distances)) {
            await setInteractionDistances(distances, index);
          }
          if (JSON.stringify(previous[index]?.interaction_focus) !== JSON.stringify(structure.interaction_focus)) {
            focusInteraction(structure, index);
          }
        }
      }
      prevStructuresRef.current = props.structures;
    };
    void run();

    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [props.structures, structureLoad]);

  useEffect(() => {
    const plugin = innerProps.plugin;
    const polymer = innerProps.representations[0]?.[0];
    const model = innerProps.structures[0]?.data;
    if (structureLoad && plugin && model && polymer && props.preparationMarks) {
      void paintPreparation(plugin, model as Structure, polymer, props.preparationMarks);
    }
  }, [structureLoad, JSON.stringify(props.preparationMarks)]);

  // force reload of the component data if forceReload changed to true
  useEffect(() => {
    if (props.forceReload) {
      const run = async () => {
        await removeLoadedData();  // we need await here, that's why we use the wrapper
        loadData(props.structures);
      };
      run();
    }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [props.forceReload]);

  useEffect(() => {
    setTimeout(applySequenceHighlights, 100);
    setTimeout(applySequenceHighlights, 500);
    const wrapper = document.getElementById(props.divName);
    if (!wrapper || !props.sequenceHighlightColor || !props.sequenceHighlightIndices?.length) return;

    let scheduled = false;
    const scheduleApply = () => {
      if (scheduled) return;
      scheduled = true;
      window.requestAnimationFrame(() => {
        scheduled = false;
        applySequenceHighlights();
      });
    };
    const observer = new MutationObserver(scheduleApply);
    observer.observe(wrapper, {
      subtree: true,
      childList: true,
      attributes: true,
      attributeFilter: ["class", "style"],
    });
    const interval = window.setInterval(applySequenceHighlights, 300);
    return () => {
      observer.disconnect();
      window.clearInterval(interval);
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [props.sequenceHighlightColor, JSON.stringify(props.sequenceHighlightIndices), props.structures]);

  return (
    <></> // return empty component as it gets rendered to a specific div id
  );
};

export default MolstarCustomComponent;
