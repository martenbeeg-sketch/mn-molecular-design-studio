"""Task-first entry points for existing binder-design workflows."""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace
import copy
import json
import re
import uuid


MULTIDOMAIN_TARGET = "multidomain"
STRUCTURE_TARGET_INPUTS = ("structure", MULTIDOMAIN_TARGET)
TARGET_INPUTS = {
    "structure": "Structure",
    MULTIDOMAIN_TARGET: "Multidomain target",
    "idr": "Sequence · disordered region (IDR)",
    "sequence": "Sequence · folded or unknown",
}
FORMATS = {
    "miniprotein": "Miniprotein", "peptide": "Linear peptide",
    "cyclic_peptide": "Macrocyclic peptide", "vhh": "VHH (nanobody)",
    "cyclotide": "Cyclotide", "scfv": "scFv / paired variable domains", "fab": "Fab",
    "arp": "Ankyrin repeat protein (ARP)", "large_protein": "Large protein",
    "multidomain": "Multidomain binder", "homo_oligomer": "Homo-oligomer",
    "antibody": "Antibody (custom framework)", "tcr": "T-cell receptor (TCR)",
}

BC2_FORMATS = {
    "miniprotein": "binder", "large_protein": "large_binder", "peptide": "peptide",
    "cyclic_peptide": "cyclic_peptide", "vhh": "VHH", "scfv": "scFv", "fab": "Fab", "arp": "ARP",
    "multidomain": "multidomain", "homo_oligomer": "homo_oligomer",
}

SEQUENCE_TARGET_STEPS = frozenset({
    "rfd4", "rfd4_full", "rfd4_engine", "rfd4_cuda", "rfd4_engine_cuda",
    "bindcraft2", "bindcraft2_generator", "turbocraft2", "peptide_trap", "kejia_idr",
})
TEMPLATE_IDR_STEPS = frozenset({"peptide_trap", "kejia_idr"})
RFD4_MODULAR_ROUTES = frozenset({"rfd4-generator", "rfd4-external"})
RFD4_PRESET_ROUTES = RFD4_MODULAR_ROUTES | {"rfd4-internal"}
RFD4_REFOLD_ENGINES = {
    "boltz2": "Boltz-2",
    "prediction_mol1": "Mol-1",
    "af2": "AlphaFold2 Initial Guess",
    "rf3": "RosettaFold3",
    "prediction_openfold3_ob0": "OpenFold3 OpenBind-0",
}
SEPARATE_REFOLD_ROUTES = frozenset({
    "rfd4-external", "rfd3", "rfdiffusion", "genie3", "pxdesign", "protpardelle-binder",
    "rfdiffusion-beta-pairing", "bindcraft2-generator", "boltzgen-generator", "complexa-generator",
    "esmfold2-protein",
})


@dataclass(frozen=True)
class Route:
    id: str
    engine: str
    variant: str
    target_input: str
    format: str
    method: str
    summary: str

    @property
    def target_inputs(self) -> tuple[str, ...]:
        if self.target_input == "structure" and (
            self.method in {"bindcraft2", "boltzgen", "bindcraft2_generator", "boltzgen_generator", "complexa_generator"}
            or self.id in RFD4_PRESET_ROUTES or self.id in {"rfd3", "pxdesign", "genie3", "complexa"}
        ):
            return STRUCTURE_TARGET_INPUTS
        return (self.target_input,)


ROUTES = (
    Route("rfd4-generator", "RFD4-Proteina", "Generator only", "structure", "miniprotein", "rfd4",
          "Generate binder sequences and structures. Add further steps on the canvas whenever needed."),
    Route("rfd4-external", "RFD4-Proteina", "Generator + separate refolding", "structure", "miniprotein", "rfd4",
          "Generate designs, refold them with an editable prediction step, then apply Studio acceptance."),
    Route("rfd4-internal", "RFD4-Proteina", "Native workflow", "structure", "miniprotein", "rfd4",
          "Co-design and refold with RFD4's internal OpenFold3 workflow, then apply Studio acceptance."),
    Route("bindcraft2-generator", "BindCraft2", "Generator + separate refolding", "structure", "miniprotein",
          "bindcraft2_generator", "Generate binder designs and pass their sequences to the selected refolder."),
    Route("bindcraft2", "BindCraft2", "Native validation and filters", "structure", "miniprotein", "bindcraft2",
          "Run the complete BindCraft2 workflow, including its native admission filters."),
    Route("rfd3", "RFdiffusion3", "Separate sequence design and refold", "structure", "miniprotein", "rfd3",
          "Generate backbones, add ProteinMPNN and Boltz-2, then apply Studio acceptance."),
    Route("bindcraft2-peptide", "BindCraft2", "Native peptide workflow", "structure", "peptide", "bindcraft2",
          "Generate linear peptides with native refolding and peptide-specific filters."),
    Route("bindcraft2-cyclic", "BindCraft2", "Head-to-tail cyclization", "structure", "cyclic_peptide", "bindcraft2",
          "Use the native head-to-tail cyclic peptide workflow, including closure-aware validation."),
    Route("bindcraft2-vhh", "BindCraft2", "VHH framework", "structure", "vhh", "bindcraft2_generator",
          "Generate on a VHH framework, annotate the antibody, refold with Boltz-2 and apply Studio acceptance."),
    Route("boltzgen-vhh", "BoltzGen", "Nanobody mode", "structure", "vhh", "boltzgen_generator",
          "Generate in nanobody mode, annotate the antibody, refold with Boltz-2 and apply Studio acceptance."),
    Route("esmfold2-vhh", "ESMFold2 Binder", "VHH framework", "structure", "vhh", "esm_binder",
          "Generate on a VHH framework, annotate the antibody, refold with Boltz-2 and apply Studio acceptance."),
    Route("rfd4-idr", "RFD4-Proteina", "Internal OpenFold3 refold", "idr", "miniprotein", "rfd4",
          "Experimental sequence-only route. Refold internally and apply the IDR acceptance profile."),
    *(Route(key, engine, "Sequence design and Boltz-2", "structure", "miniprotein", key,
            "Generate backbones, design sequences, refold with Boltz-2 and apply Studio acceptance.")
      for key, engine in (("rfdiffusion", "RFdiffusion"), ("genie3", "Genie3"), ("pxdesign", "PXDesign"))),
    Route("complexa-generator", "Proteina-Complexa", "Generator + separate refolding", "structure", "miniprotein",
          "complexa_generator", "Generate binder designs and pass their sequences to the selected refolder."),
    Route("complexa", "Proteina-Complexa", "Native validation and filters", "structure", "miniprotein",
          "complexa", "Run the complete Proteina-Complexa protein binder workflow."),
    Route("esmfold2-protein", "ESMFold2 Binder", "External Boltz-2 refold", "structure", "miniprotein",
          "esm_binder", "Generate sequences, refold with Boltz-2 and apply Studio acceptance."),
    *(Route("bindcraft2-vhh-native" if fmt == "vhh" else f"bindcraft2-{fmt.replace('_', '-')}",
            "BindCraft2", "Native validation and filters", "structure", fmt,
            "bindcraft2", "Use the native format preset and its built-in validation and filters.")
      for fmt in ("large_protein", "vhh", "scfv", "fab", "arp", "multidomain", "homo_oligomer")),
    Route("boltzgen-generator", "BoltzGen", "Generator + separate refolding", "structure", "miniprotein",
          "boltzgen_generator", "ProteinMPNN assigns sequences to backbone-only candidates before separate refolding."),
    *(Route("boltzgen-vhh-native" if fmt == "vhh" else f"boltzgen-{fmt}",
            "BoltzGen", "Native validation and ranking", "structure", fmt, "boltzgen",
            f"Run the full BoltzGen workflow using its {FORMATS[fmt].lower()} protocol.")
      for fmt in ("miniprotein", "peptide", "cyclotide", "vhh")),
    Route("esmfold2-scfv", "ESMFold2 Binder", "External Boltz-2 refold", "structure", "scfv", "esm_binder",
          "Use the paired variable-domain scaffold mode, then refold and assess the resulting complex."),
    Route("rfd4-vhh", "RFD4-Proteina", "Internal OpenFold3 refold", "structure", "vhh", "rfd4",
          "Use RFD4's built-in nanobody framework, refold internally and apply Studio acceptance."),
    Route("rfpeptides", "RFpeptides", "Cyclic peptide backbone generation", "structure", "cyclic_peptide", "tile_design_rfpeptides",
          "Generate cyclic peptide backbones. Sequence design and refolding are separate steps."),
    Route("rfd3-cyclic", "RFdiffusion3", "Cyclic peptide backbone generation", "structure", "cyclic_peptide",
          "tile_design_rfd3_tasks", "Generate peptide backbones with cyclic positional encoding. Results retain the native CIF."),
    Route("rfd4-cyclic", "RFD4-Proteina", "Annotated cyclic complex", "structure", "cyclic_peptide", "rfd4",
          "Supply an annotated mmCIF containing the receptor and the head-to-tail ring bond for native co-design."),
    Route("rfantibody-vhh", "RFantibody", "Native antibody workflow", "structure", "vhh", "tile_design_rfantibody",
          "Use the VHH framework with native sequence design and structure evaluation."),
    Route("rfantibody-scfv", "RFantibody", "Native paired-domain workflow", "structure", "scfv", "tile_design_rfantibody",
          "Use its paired variable-domain framework and native structure evaluation."),
    *(Route(f"bindcraft2-idr-{fmt.replace('_', '-')}", "BindCraft2", "Native validation and filters", "idr", fmt, "bindcraft2",
            "Read the sequence from the Target step and run BindCraft2’s native validation and filters.")
      for fmt in BC2_FORMATS),
    Route("bindcraft-classic", "BindCraft", "Classic validation and filters", "structure", "miniprotein", "tile_design_bindcraft",
          "Use the classic BindCraft workflow and its native acceptance filters with a PDB target."),
    Route("freebindcraft", "FreeBindCraft", "Native validation and PAE", "structure", "miniprotein", "tile_design_freebindcraft",
          "Use BindCraft inputs with FreeBindCraft's native TMol scoring and AlphaFold2 PAE export."),
    Route("protpardelle-binder", "Protpardelle-1C", "Sequence design and Boltz-2", "structure", "miniprotein", "protpardelle",
          "Generate target-conditioned backbones, design sequences and refold with Boltz-2."),
    Route("rfdiffusion-beta-pairing", "RFdiffusion β-pairing", "ProteinMPNN and AF2 Initial Guess", "structure",
          "miniprotein", "rfdiffusion_beta_pairing", "Choose target β-strands in the design step, then design sequences and refold."),
    Route("peptide-trap-idr", "Peptide Trap", "Template recognition and AF2 Initial Guess", "idr", "miniprotein", "peptide_trap",
          "Choose scaffold templates in the design step. The binder format follows the scaffold."),
    Route("kejia-idr", "Kejia IDR threading", "Template threading, ProteinMPNN and AF2 Initial Guess", "idr", "miniprotein", "kejia_idr",
          "Choose a binder–peptide template in the design step. The binder format follows the template."),
    Route("rfd4-antibody", "RFD4-Proteina", "Custom antibody framework", "structure", "antibody", "rfd4",
          "Provide the antibody–target complex and choose the framework chains and CDRs in the design step."),
    Route("rfd4-tcr", "RFD4-Proteina", "Custom TCR framework", "structure", "tcr", "rfd4",
          "Provide the TCR–target complex and choose the framework chains and CDRs in the design step."),
    Route("rfantibody-mimosa-vhh", "MIMOSA · RFantibody", "VHH with motif guidance", "structure", "vhh", "tile_design_rfantibody_mimosa",
          "Choose a source interaction complex and configure loop guidance in the design step."),
    Route("boltzgen-mimosa-vhh", "MIMOSA · BoltzGen", "VHH with optional motif guidance", "structure", "vhh", "tile_design_boltzgen_mimosa",
          "Configure the VHH scaffold and optional motif guidance in the design step."),
)


def supported_interface_constraints(route):
    """Return the annotations the registered structured route can apply."""
    if route.target_input not in STRUCTURE_TARGET_INPUTS:
        return ()
    if route.method == "rfd4":
        return () if route.id == "rfd4-cyclic" else ("hotspots",)
    return interface_fields(route.method)


def interface_fields(kind, params=None):
    """List target annotations that can be used by a design step."""
    from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG, RFD4_DESIGN_NODES
    from mn_molecular_design_studio.pipeline_tile_workflows import TILES, parameters_for

    if kind in RFD4_DESIGN_NODES:
        task = (params or {}).get("task", "protein_binder")
        return ("hotspots",) if task in {"protein_binder", "nanobody", "antibody", "tcr"} else ()
    if params is not None and kind in {"boltzgen", "boltzgen_generator", "tile_design_boltzgen_tasks"}:
        task = params.get("task") or params.get("workflow_parameters", {}).get("task")
        if task == "redesign":
            return ("hotspots",)
        if task == "small_molecule" or kind == "tile_design_boltzgen_tasks":
            return ()
    if params is not None and kind == "tile_design_rfd3_tasks":
        task = params.get("workflow_parameters", {}).get("task")
        return ("hotspots",) if task == "cyclic_peptide_binder" else ()
    if kind in {"rfdiffusion", "genie3", "pxdesign", "protpardelle"} and (params or {}).get("task", "binder") not in {"binder", "fold"}:
        return ()
    if kind in {"complexa", "complexa_generator"} and (params or {}).get("pipeline_task", "protein_binder") != "protein_binder":
        return ()
    spec = NODE_CATALOG[kind]
    tile = TILES.get(kind)
    hotspots = spec.get("hotspot_support") in {"native", "local"} or (
        spec.get("hotspot_support") == "conditional" and (params or {}).get("pipeline_task", "protein_binder") == "protein_binder"
    ) or bool(tile and tile.category in {"Design engine", "Design pipeline", "Antibody and peptide design"}
              and "hotspots" in dict(parameters_for(tile.workflow)))
    coldspots = spec.get("coldspot_support") in {"native", "mapped"} or bool(
        tile and tile.workflow in {"design.boltzgen", "design.boltzgen_mimosa"}
        and "non_binding_residues" in dict(parameters_for(tile.workflow))
    )
    return tuple(key for key, enabled in (("hotspots", hotspots), ("coldspots", coldspots)) if enabled)


def effective_interface_constraints(annotation, inherited):
    """Resolve branch overrides using the persisted inheritance rule."""
    return {key: annotation.get(key, "") or ("" if annotation.get("clear_unselected") else inherited.get(key, ""))
            for key in ("hotspots", "coldspots")}


def accepts_interface_overrides(kind):
    from mn_molecular_design_studio.pipeline_graph import NODE_CATALOG

    spec = NODE_CATALOG[kind]
    return (spec["category"] in {"Design engine", "Design pipeline", "Antibody and peptide design"}
            and any("target" in port["accepts"] for port in spec["inputs"]))


def step_interface_overrides(data):
    overrides = data.get("interface_overrides") or {}
    if not overrides:
        return {}
    fields = interface_fields(data["kind"], data["params"])
    return {key: value for key, value in overrides.items()
            if key in fields or key == "target_chains" or value == ""}


def uses_sequence_hotspots(kind, params):
    from mn_molecular_design_studio.pipeline_graph import RFD4_DESIGN_NODES

    return kind in RFD4_DESIGN_NODES and params.get("task") == "protein_binder"


def apply_step_interface(target, selections, kind, params):
    """Resolve the design step's chain and residue selection on its input edge."""
    if not selections or not target.get("target_pdb"):
        return target
    if target.get("target_sequence"):
        if not uses_sequence_hotspots(kind, params) or "hotspots" not in selections:
            return target
        selections = {"hotspots": selections["hotspots"]}
    else:
        selections = dict(selections)
        if "target_chains" in selections:
            selections["target_chains"] = re.split(r"[,;\s]+", selections["target_chains"])
    if all(target.get(key, "") == value for key, value in selections.items()):
        return target
    selected = {**target, **selections}
    if selected.get("target_chains") != target.get("target_chains"):
        selected.pop("target_residue_numbering", None)
        selected.pop("target_numbering_issue", None)
    if target.get("identity"):
        from mn_molecular_design_studio.candidate_sets import target_identity

        selected["identity"] = target_identity(selected)
    return selected


def native_interface_parameters(kind, params, overrides):
    """Apply explicit inline edits ahead of any stored tool-specific defaults."""
    values = dict(params)
    if "workflow_parameters" in values:
        supplied = {("non_binding_residues" if key == "coldspots" else key): value
                    for key, value in overrides.items() if key in interface_fields(kind, params)}
        values["workflow_parameters"] = {**values["workflow_parameters"], **supplied}
    else:
        for field in ("target_chains", "hotspots", "coldspots", "non_binding_residues"):
            key = "coldspots" if field == "non_binding_residues" else field
            if field in values and key in overrides:
                values[field] = overrides[key]
    return values


def catalogue():
    routes = []
    for route in ROUTES:
        item = {**asdict(route), "target_inputs": list(route.target_inputs)}
        if route.id in RFD4_PRESET_ROUTES:
            item["options"] = {}
            if route.id in RFD4_MODULAR_ROUTES:
                item["options"]["soluble_mpnn"] = False
            if route.id != "rfd4-generator":
                item["options"]["interface_analysis"] = False
            if route.id == "rfd4-external":
                item["options"]["refold_engine"] = {"default": "boltz2", "choices": RFD4_REFOLD_ENGINES.copy()}
        if supported := supported_interface_constraints(route):
            item["interface_constraints_supported"] = list(supported)
            item.setdefault("options", {})["interface_constraints"] = False
        routes.append(item)
    return {"template_id": "design_binder", "target_inputs": TARGET_INPUTS.copy(), "binder_formats": FORMATS.copy(),
            "routes": routes}


def compatible_routes(target_input, binder_format):
    return tuple(replace(route, target_input=target_input) for route in ROUTES if target_input in route.target_inputs
                 and (route.format == binder_format or (binder_format == "cyclic_peptide" and route.format == "cyclotide")))


def idr_target(params):
    return params.get("target_input") == "idr"


def sequence_template_parameters(params, target):
    sequence = target.get("target_sequence")
    return {**params, "target_sequence": sequence} if sequence else params


def write_idr_fasta(sequence, directory):
    from mn_molecular_design_studio.rfd4_proteina_input import parse_idr_fasta

    path = directory / "target.fasta"
    path.write_text(f">pipeline_target\n{parse_idr_fasta(sequence)}\n", encoding="utf-8")
    return str(path)


def legacy_sequence_carrier(params):
    from mn_molecular_design_studio.target_identity import is_sequence_carrier_reference

    return not idr_target(params) and is_sequence_carrier_reference(params.get("target_pdb"))


def stage_idr_target(sequence, owner_id, *, hotspots=""):
    from mn_molecular_design_studio.auth import user_input_root
    from mn_molecular_design_studio.rfd4_proteina_input import (
        idr_binder_condition_spec, parse_idr_fasta, store_idr_sequence_carrier,
    )

    sequence = parse_idr_fasta(sequence)
    idr_binder_condition_spec(sequence, hotspots=hotspots)
    path = store_idr_sequence_carrier(sequence, user_input_root(owner_id))
    return {"target_pdb": str(path), "target_chains": "A", "target_input": "idr",
            "target_sequence": sequence, "hotspots": hotspots, "coldspots": "",
            "target_source_molecule_id": "", "target_source_structure_id": ""}


def new_binder_pipeline(route_id, *, target_input, binder_format, inputs=None, graph=None, target_node_id=None,
                        refold_engine=None, soluble_mpnn=False, interface_analysis=False, interface_constraints=False):
    """Build a new draft or graft an independent branch onto one existing target."""
    from mn_molecular_design_studio.pipeline_graph import SCHEMA, validate_graph
    from mn_molecular_design_studio.scientific_tasks import _node, new_task_graph

    route = next((item for item in compatible_routes(target_input, binder_format) if item.id == route_id), None)
    if route is None:
        raise ValueError("The selected engine route does not support this target input and binder format.")
    if target_node_id and not graph:
        raise ValueError("The selected Target step requires an existing canvas.")
    if graph and not target_node_id and graph.get("nodes"):
        raise ValueError("Select a Target step to add a binder branch to this canvas.")
    if target_node_id and inputs:
        raise ValueError("Edit sequence or structure inputs on the connected Target step.")
    if type(soluble_mpnn) is not bool or type(interface_analysis) is not bool:
        raise ValueError("Optional sequence redesign and interface analysis must be true or false.")
    if refold_engine is not None and (
        route.id not in SEPARATE_REFOLD_ROUTES or not isinstance(refold_engine, str) or refold_engine not in RFD4_REFOLD_ENGINES
    ):
        raise ValueError("Choose a supported separate refolding engine for this generator preset.")
    if soluble_mpnn and route.id not in RFD4_MODULAR_ROUTES:
        raise ValueError("Optional sequence redesign is available in the modular RFD4 presets.")
    if interface_analysis and route.id not in SEPARATE_REFOLD_ROUTES | {"rfd4-internal"}:
        raise ValueError("The optional interface analysis requires the preset to include refolding.")
    if type(interface_constraints) is not bool:
        raise ValueError("Interface constraints must be true or false.")
    if interface_constraints and not supported_interface_constraints(route):
        raise ValueError("This route uses its own target annotations.")
    configuration = {"methods": [route.method]}
    if binder_format == "vhh" and route.method in {"bindcraft2_generator", "boltzgen_generator", "esm_binder"}:
        configuration["binder_format"] = binder_format
    if route.method == "bindcraft2" and binder_format != "miniprotein":
        from mn_molecular_design_studio.engine.workflow_engine.workflows.bindcraft2 import BC2_PRESET_LENGTHS

        modality = BC2_FORMATS[binder_format]
        configuration["method_settings"] = {"bindcraft2": {"modality": modality, "binder_length":
            "-".join(map(str, BC2_PRESET_LENGTHS.get(modality, ())))}}
    if route.method == "boltzgen":
        task = {"miniprotein": "protein", "vhh": "nanobody"}.get(route.format, route.format)
        configuration["method_settings"] = {"boltzgen": {"task": task}}
    if route.id == "esmfold2-scfv":
        configuration["method_settings"] = {"esm_binder": {"binder_type": "scfv"}}
    if route.method == "rfd4":
        configuration["method_settings"] = {"rfd4": {"options_json": json.dumps({"refold": route.id not in RFD4_MODULAR_ROUTES})}}
    if refold_engine:
        configuration["prediction"] = refold_engine
    if soluble_mpnn:
        configuration["soluble_mpnn"] = True
    if interface_analysis:
        configuration["interface_analysis"] = ["ipsae"]
    rfd4_framework = route.method == "rfd4" and route.format in {"vhh", "antibody", "tcr"}
    if route.method.startswith("tile_") or rfd4_framework or route.id == "rfd4-cyclic":
        recipe = {"schema_version": SCHEMA, "id": uuid.uuid4().hex}
        values = {}
        if route.method == "tile_design_rfantibody":
            values = {"workflow_parameters": {"task": "nanobody", "framework": "h-NbBCII10"}
                      if route.format == "vhh" else {"task": "antibody", "framework": "hu-4D5-8_Fv"}}
        elif route.method == "tile_design_rfantibody_mimosa":
            values = {"workflow_parameters": {"task": "nanobody", "framework": "h-NbBCII10", "mimosa_enabled": True}}
        elif route.method == "tile_design_boltzgen_mimosa":
            values = {"workflow_parameters": {"task": "nanobody"}}
        elif route.method in {"tile_design_bindcraft", "tile_design_freebindcraft"}:
            values = {"workflow_parameters": {"binder_length": "60-100"}}
        elif route.id == "rfd3-cyclic":
            values = {"workflow_parameters": {"task": "cyclic_peptide_binder", "num_designs": 1,
                                              "length_min": 12, "length_max": 12, "is_non_loopy": False}}
        elif route.id == "rfd4-cyclic":
            values = {"task": "cyclic_peptide_binder", "input_mode": "annotated_cif", "num_designs": 1,
                      "options_json": '{"refold": false}'}
        elif rfd4_framework:
            values = {"task": "nanobody" if route.format == "vhh" else route.format, "num_designs": 1}
            if route.format == "vhh":
                values["options_json"] = '{"refold": true}'
        steps = [_node("target", "target"), _node(route.method, "design", values)]
    elif route.method in TEMPLATE_IDR_STEPS:
        from mn_molecular_design_studio.pipeline_graph import new_graph

        recipe = new_graph(route.method)
        steps = [_node("target", "target"), *recipe["nodes"][:-1]]
    else:
        recipe = new_task_graph("targeted_protein_binder", configuration)
        steps = [node for node in recipe["nodes"] if node["data"]["kind"] not in {"binder_context", "results"}]
    if route.method == "rfd4" and route.id != "rfd4-external":
        steps = [node for node in steps if node["data"]["kind"] != "boltz2"]
    target = steps[0]
    target["data"]["params"].update(inputs or {})
    target["data"]["params"]["target_input"] = target_input
    target["data"]["label"] = {"idr": "Target sequence · IDR", MULTIDOMAIN_TARGET: "Multidomain target"}.get(
        target_input, "Annotated cyclic complex" if route.id == "rfd4-cyclic" else "Target structure"
    )
    engine = steps[1]["data"]
    variant = "Generator" if route.id in RFD4_MODULAR_ROUTES else route.variant
    engine["label"] = route.engine + " · " + (variant if route.method == "rfd4" else FORMATS[route.format])
    if (route.method not in {"bindcraft2", "boltzgen", "complexa", *TEMPLATE_IDR_STEPS}
            and not route.method.startswith("tile_") and route.format not in {"antibody", "tcr", "cyclic_peptide"}
            and route.id != "rfd4-generator"):
        steps.extend([
            _node("candidate_merge", "candidates"),
            _node("shared_filter", "acceptance", {"binder_format": binder_format,
                "target_type": "fasta_idr" if target_input == "idr" else "structured"}, "Validation & acceptance"),
        ])
    if interface_constraints:
        steps[1]["data"]["interface_overrides"] = {}
    steps.append(_node("results", "results"))
    result = copy.deepcopy(graph) if graph else {**recipe, "nodes": [], "edges": []}
    if not result["nodes"]:
        result["name"] = f"{FORMATS[route.format]} design · {route.engine}"
    branch_prefix = uuid.uuid4().hex[:12]
    for node in steps:
        node["id"] = f"{branch_prefix}-{node['id']}"
    x, y = 60, 85
    if target_node_id:
        existing = next((node for node in result["nodes"] if node["id"] == target_node_id
                         and node["data"]["kind"] == "target" and node["data"].get("enabled") is not False), None)
        if existing is None:
            raise ValueError("The selected Target step is unavailable.")
        if legacy_sequence_carrier(existing["data"]["params"]):
            raise ValueError("Choose a declared sequence target for the sequence-only binder route.")
        if existing["data"]["params"].get("target_input", "structure") != target_input:
            raise ValueError("Choose a route compatible with the selected Target step.")
        x, y = existing["position"]["x"], max(node["position"]["y"] for node in result["nodes"]) + 240
        steps[0] = existing
    for index, node in enumerate(steps):
        if index or not target_node_id:
            node["position"] = {"x": x + index * 315, "y": y}
            result["nodes"].append(node)
    for source, destination in zip(steps, steps[1:]):
        result["edges"].append({"id": f"edge-{destination['id']}", "source": source["id"], "sourceHandle": "out",
                                "target": destination["id"],
                                "targetHandle": "target" if destination["data"]["kind"].startswith("tile_design_") else "in"})
    return validate_graph(result, allow_incomplete=bool(target_node_id))["graph"]
