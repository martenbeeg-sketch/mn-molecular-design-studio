"""Built-in gallery recipes. Build from the same blocks and ports as the canvas."""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from functools import partial

from . import screening_recipes, screening_stages


@dataclass(frozen=True)
class Recipe:
    name: str
    description: str
    build: Callable[[], dict]


# Graph construction is lazy. The registry is imported while pipeline_graph
# is still defining its node catalog, and saved lab revisions take precedence.
def _starter(route, method):
    from .pipeline_graph import NODE_CATALOG
    from .pipeline_starters import start_pipeline

    return start_pipeline({"nodes": NODE_CATALOG}, route, method)


def _place(graph, *rows):
    """Keep shared inputs above the parallel methods and Results below all branches."""
    width = max(map(len, rows))
    nodes = {node["id"]: node for node in graph["nodes"]}
    for index, row in enumerate(rows):
        for column, key in enumerate(row):
            x = 56 + 350 * (column + (width - len(row)) / 2)
            nodes[key]["position"] = {"x": x, "y": 45 + index * 235}
    return graph


def _collect(graph, outputs):
    from .pipeline_blocks import add_block, connect_blocks

    graph, results = add_block(graph, "results", source=outputs[0])
    for key in outputs[1:]:
        graph = connect_blocks(graph, key, "out", results, "in")
    return graph, results


def _from_source(source, *methods):
    from .pipeline_blocks import add_block, blank_program

    graph, root = add_block(blank_program(), source)
    outputs = []
    for kind, port in methods:
        graph, method = add_block(graph, kind, source=root, target_port=port)
        outputs.append(method)
    graph, results = _collect(graph, outputs)
    return _place(graph, [root], outputs, [results])


def _compare_docking(*, cofold):
    from .pipeline_blocks import add_block, blank_program, connect_blocks

    graph, target = add_block(blank_program(), "target")
    graph, compounds = add_block(graph, "compound_set_input")
    methods = ["tile_docking_unidock_pro", "tile_docking_rosetta_ligand"]
    if cofold:
        # Keep the longer prediction branch in the middle, above Results.
        methods.insert(1, "cofold_input")
    branches = []
    for kind in methods:
        graph, key = add_block(graph, kind, source=target, target_port="target")
        if kind == "cofold_input":
            # Leaving explicit target sequences empty makes the adapter read
            # the selected chains from the same connected structure.
            graph["nodes"][-1]["data"]["params"]["task_type"] = "protein_ligand"
        graph = connect_blocks(graph, compounds, "out", key, "compounds")
        branches.append(key)
    outputs = branches.copy()
    if cofold:
        graph, outputs[1] = add_block(graph, "af3", source=branches[1])
    graph, results = _collect(graph, outputs)
    rows = [[target, compounds], branches]
    if cofold:
        rows.append([outputs[1]])
    return _place(graph, *rows, [results])


def _compare_folds():
    from .pipeline_blocks import add_block, connect_blocks

    graph = _starter("sequence", "prediction_esmfold")
    ids = {node["data"]["kind"]: node["id"] for node in graph["nodes"]}
    graph, second = add_block(graph, "af3", source=ids["cofold_input"])
    graph = connect_blocks(graph, second, "out", ids["results"], "in")
    return _place(graph, [ids["sequence_set_input"]], [ids["cofold_input"]],
                  [ids["prediction_esmfold"], second], [ids["results"]])


def _gromacs():
    from .pipeline_blocks import add_block, blank_program, connect_blocks

    graph, prepare = add_block(blank_program(), "tile_complex_prepare")
    graph, ligand = add_block(graph, "ligand_sdf_input")
    graph, simulate = add_block(graph, "tile_md_gromacs", source=prepare, target_port="complex")
    graph = connect_blocks(graph, ligand, "out", simulate, "ligand")
    graph, results = _collect(graph, [simulate])
    return _place(graph, [prepare, ligand], [simulate], [results])


RECIPES = {
    "reference_hits": Recipe(
        "Compare hits with a reference ligand",
        "Measure contacts on every score-filtered pose. Check the required site and geometry before choosing diverse representatives.",
        screening_recipes.reference_hits,
    ),
    "reference_screen_to_shortlist": Recipe(
        "Reference interactions to a receptor pair shortlist",
        "Rank qualifying hits by reference similarity, counter-screen them all and compare four engines on both receptors.",
        partial(screening_recipes.saved_screen_to_shortlist, reference=True),
    ),
    "diverse_poses": Recipe(
        "Select diverse docking hits",
        "Choose saved scores and a cutoff, then keep representatives from Tanimoto clusters.",
        screening_recipes.diverse_poses,
    ),
    "hit_selection": Recipe(
        "Hit selection and interaction analysis",
        "Start with a docking run. Select hits by score, assess contacts and check geometry. "
        "Review passing, rejected and unresolved compounds separately.",
        screening_recipes.hit_selection,
    ),
    "library_to_md": Recipe(
        "Library to MD and trajectory analysis",
        "Screen a library, compare two targets and rank the passing poses. Run OpenMM on one "
        "selected reference complex and analyze the trajectory. Review the MD settings before Run.",
        screening_recipes.library_to_md,
    ),
    "prepare_compounds": Recipe(
        "Prepare a compound library", "Prepare compounds and fingerprints for reuse. Stop before clustering.",
        partial(screening_recipes.single_tool, "tile_prepare_library", "Prepare library and fingerprints"),
    ),
    "reduce_compounds": Recipe(
        "Cluster a prepared library", "Start with existing fingerprints and select representative centroids.",
        partial(screening_recipes.single_tool, "tile_library_centroids", "Choose prepared fingerprints"),
    ),
    "select_docking_hits": Recipe(
        "Select hits by score", "Set cutoffs on completed docking runs. Keep the saved poses for review before assessment.",
        partial(screening_recipes.pose_stage, "scores"),
    ),
    "assess_selected_poses": Recipe(
        "Assess selected docking poses", "Resume from saved hits. Relax poses, run PoseBusters and measure contacts.",
        partial(screening_recipes.pose_stage, "assess"),
    ),
    "filter_pose_measurements": Recipe(
        "Filter saved interactions", "Choose contact rules for an existing assessment. Start with a geometry check.",
        partial(screening_recipes.pose_stage, "contacts"),
    ),
    "screen_additional_target": Recipe(
        "Screen another target", "Reuse selected compounds with another receptor and reference ligand. Review every outcome.",
        screening_recipes.screen_target,
    ),
    "screen_shortlist": Recipe(
        "Screen a saved shortlist", "Use the passing compounds from a completed pipeline on a new target.",
        partial(screening_recipes.screen_target, saved=True),
    ),
    "redock_shortlist": Recipe(
        "Redock a saved shortlist", "Send the saved passing compounds to four engines on one receptor. "
        "Keep each engine’s poses available for comparison.",
        screening_recipes.redock_shortlist,
    ),
    "rank_screening_hits": Recipe(
        "Rank saved compounds", "Choose the ranking measurement, size and optional diversity limits. Defaults to 12 by engine agreement.",
        partial(screening_recipes.pose_stage, "rank"),
    ),
    "prepare_md_complex": Recipe(
        "Prepare a complex for MD", "Prepare a selected protein–ligand complex and review it before simulation.",
        partial(screening_recipes.single_tool, "tile_complex_prepare", "Prepare selected complex"),
    ),
    "library_to_md_shortlist": Recipe(
        "Library to MD shortlist",
        "Prepare a library, screen with Uni-Dock Pro Hybrid, filter contacts and counter-screen. "
        "Compare four engines on both receptors. Review the shortlist before starting MD.",
        screening_recipes.library_to_shortlist,
    ),
    "hybrid_library_screen": Recipe(
        "Prepare and screen a library",
        "Start with compound files. Create fingerprints and centroids, then run a Uni-Dock Pro Hybrid "
        "active-learning screen. Set the receptor, docking box and retained pose count.",
        screening_recipes.library_screen,
    ),
    "hybrid_counter_screen": Recipe(
        "Counter-screen saved docking hits",
        "Choose saved poses, a score cutoff and primary contacts. Check geometry and H-bonds, then use "
        "Uni-Dock Pro to check geometry and exclude hits with a counter-site H-bond.",
        screening_recipes.counter_screen,
    ),
    "four_engine_redocking": Recipe(
        "Redock with four engines",
        "Compare Uni-Dock Pro, RosettaLigand, AlphaFold 3 and Mol-1 on the same receptor, "
        "reference ligand and compounds. Set the numbering and Pharmit query for each engine.",
        partial(screening_recipes.redocking, paired=False),
    ),
    "target_panel": Recipe(
        "Compare multiple targets",
        "Compare three targets with two engines each. Start with the same compounds and review pose evidence "
        "for each receptor. Edit the criteria on each pose collection.",
        screening_recipes.target_panel,
    ),
    "saved_target_panel": Recipe(
        "Compare saved engine poses",
        "Choose existing pose collections for three targets. Compare by compound without rerunning the engines.",
        partial(screening_recipes.target_panel, start=screening_stages.EVIDENCE),
    ),
    "saved_screen_to_shortlist": Recipe(
        "From docking results to a receptor pair shortlist",
        "Start with saved Classic or Hybrid scores. Check contacts and geometry, counter-screen hits, "
        "then redock and cofold with four engines per receptor. Review the shortlist before MD.",
        screening_recipes.saved_screen_to_shortlist,
    ),
    "paired_pose_shortlist": Recipe(
        "Compare two receptors for MD",
        "Redock selected compounds with four engines per receptor. Check pose agreement, geometry and "
        "site contacts. Review missing evidence separately from rejected compounds.",
        partial(screening_recipes.redocking, paired=True),
    ),
    "dock_compounds": Recipe(
        "Dock a compound collection",
        "Choose a receptor and compounds from Datasets, then set the RosettaLigand docking box.",
        partial(_starter, "docking", "tile_docking_rosetta_ligand"),
    ),
    "compare_docking": Recipe(
        "Compare two docking engines",
        "Send the same receptor and compounds to Uni-Dock Pro and RosettaLigand. Review each docking box.",
        partial(_compare_docking, cofold=False),
    ),
    "compare_docking_cofolding": Recipe(
        "Compare docking and cofolding",
        "Add AlphaFold3 to Uni-Dock Pro and RosettaLigand. All three use the same compounds. "
        "AlphaFold3 reads the sequence from the selected receptor chains.",
        partial(_compare_docking, cofold=True),
    ),
    "sequence_compound_pairs": Recipe(
        "Predict sequence–compound pairs",
        "Use Boltz-2 for every combination of selected protein sequences and compounds.",
        partial(_starter, "pairs", "boltz2"),
    ),
    "check_saved_poses": Recipe(
        "Check saved docking poses",
        "Select poses from My Results. Run PoseBusters geometry checks and PLIP interaction analysis in parallel.",
        partial(_from_source, "run_source", ("posebusters", "in"), ("plip", "in")),
    ),
    "compare_sequence_folds": Recipe(
        "Compare protein predictions",
        "Send one sequence collection to ESMFold and AlphaFold3 and review both sets of structures in Results.",
        _compare_folds,
    ),
    "predict_protein_partners": Recipe(
        "Predict protein complexes",
        "Pair a target PDB with partner sequences from Datasets for AlphaFold2 Initial Guess.",
        partial(_starter, "partner", "af2"),
    ),
    "relax_structures": Recipe(
        "Relax a structure collection",
        "Use TMol to relax each selected structure. Review the method and settings before running.",
        partial(_starter, "structures", "tile_tmol"),
    ),
    "cluster_structures": Recipe(
        "Cluster structures with Foldseek",
        "Group saved proteins by structural similarity. Choose the structure version for each protein.",
        partial(_from_source, "molecule_source", ("foldseek", "in")),
    ),
    "cluster_sequences": Recipe(
        "Cluster protein sequences",
        "Group saved proteins by sequence similarity. Review the clustering threshold in the analysis step.",
        partial(_from_source, "molecule_source", ("sequence_clustering", "in")),
    ),
    "gromacs_simulation": Recipe(
        "GROMACS simulation",
        "Prepare a complex, choose its matching ligand SDF and review GROMACS settings.",
        _gromacs,
    ),
    "md_segment_review": Recipe(
        "Analyze a trajectory and estimate binding enthalpy",
        "Choose one saved production segment for both MD Analysis and OpenGBSA. Both use the same topology.",
        partial(_from_source, "md_source", ("md_analysis", "in"), ("tile_opengbsa", "trajectory")),
    ),
}
