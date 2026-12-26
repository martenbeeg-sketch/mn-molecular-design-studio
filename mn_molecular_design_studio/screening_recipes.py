"""Composable small-molecule gallery stages, with no saved project inputs."""
from __future__ import annotations

from . import screening_panel as panel, screening_stages as stages


ENGINES = {"unidock_pro": "Uni-Dock Pro", "rosetta_ligand": "RosettaLigand",
           "alphafold3": "AlphaFold 3", "mol1": "Mol-1"}
COMPOUNDS = "Selected compounds"
LIBRARY = "Compound library"
PANEL_STARTS = [COMPOUNDS, stages.SHORTLIST, stages.EVIDENCE, stages.MEASUREMENTS, stages.SCORES, LIBRARY]


# Each stage uses the same keys whether it starts a draft or follows another
# stage. Assemble the whole graph before validation (including the feedback wire).
class _Screen:
    def __init__(self):
        from .pipeline_blocks import blank_program

        self.graph = blank_program()
        self.graph["layout_groups"] = []
        self.y = 70
        self.group_start = 0

    def step(self, key, kind, label, column, row, *, batch=None, **params):
        if kind == "results":
            params["publish_screening"] = False
        data = {"kind": kind, "label": label, "params": params}
        if batch:
            data["execution"] = {"mode": "sharded", "placement": "auto", "batch_size": batch}
        self.graph["nodes"].append({"id": key, "type": "studio", "data": data,
                                    "position": {"x": 80 + 360 * column, "y": self.y + 280 * row}})

    def wire(self, source, target, inlet="in", outlet="out"):
        edges = self.graph["edges"]
        edges.append({"id": f"wire-{len(edges)}", "source": source, "sourceHandle": outlet,
                      "target": target, "targetHandle": inlet})

    def group(self, name, rows):
        members = [n["id"] for n in self.graph["nodes"][self.group_start:]]
        self.graph["layout_groups"].append({"id": "group-" + members[0], "name": name,
                                            "members": members, "collapsed": False})
        self.group_start += len(members)
        if rows:
            self.y += 280 * rows + 90

    def library_screen(self):
        from .pipeline_graph import new_graph

        self.step("prepare", "tile_prepare_library", "Prepare library and fingerprints", 3.5, 0)
        self.step("centroids", "tile_library_centroids", "Create centroids", 2.5, 1)
        self.wire("prepare", "centroids", "features")
        self.group("Prepare the library", 2)

        # Reuse the controller's actual stages and loop, without the standalone
        # template marker which would lock editing of the outer connections.
        loop = new_graph("unidock_active_learning")
        ids = {}
        for node in loop["nodes"]:
            kind = node["data"]["kind"]
            ids[kind] = node["id"]
            node["position"]["x"] += 900
            node["position"]["y"] += self.y
            if kind == "active_docking":
                node["data"]["label"] = "Uni-Dock Pro Hybrid"
                node["data"]["params"].update(engine="UniDock Pro", docking_mode="hybrid", num_modes=1,
                                              worker_batch_size=10_000)
            if kind == "active_decision":
                node["data"]["params"]["max_iterations"] = 10
            self.graph["nodes"].append(node)
        self.graph["edges"].extend(loop["edges"])
        self.wire("prepare", ids["active_library"], "features")
        self.wire("centroids", ids["active_seed"], "centroids")
        self.group("Screen with Uni-Dock Pro Hybrid", 6)
        return ids["active_results"]

    def receptor(self, side, column, row):
        name = side.title() + " " if side != "target" else ""
        self.step(side, "target", (name + "receptor").capitalize(), column, row)
        self.step(side + "-ligand", "ligand_sdf_input", (name + "reference ligand").capitalize(), column + 1, row)

    def inputs(self, key, side, compounds):
        self.wire(side, key, "target")
        self.wire(side + "-ligand", key, "reference_ligand")
        self.wire(compounds, key, "compounds")

    def selection(self, screen=None, *, reference=False, review=False):
        self.step("poses", "docked_pose_source", "Set score cutoff and primary contacts", 2.5, 0,
                  pose_limit_per_run=0, connected_score_threshold=None, run_plip=False, run_pandamap=False)
        if screen:
            self.wire(screen, "poses", "screen")
        self.step("assess", "docked_pose_assess", "Relax poses and check interactions", 2.5, 1,
                  batch=500, run_plip=False, run_pandamap=False)
        self.wire("poses", "assess")
        comparison = {}
        if reference:
            self.step("reference", "interaction_reference", "Choose reference interactions", 3.5, 1)
            self.step("similarity", "interaction_similarity", "Compare each pose to the reference", 2.5, 2)
            self.wire("assess", "similarity")
            self.wire("reference", "similarity", "reference")
            comparison = dict(ranking_metric="reference_interaction_similarity", higher_is_better=True)
        row = 3 if reference else 2
        self.step("hits", "filter", "Require H-bond and valid geometry", 2.5, row, **comparison,
                  rules=[dict(field="shortlist_target_direct_hbond_residues", operator=">=", value=1),
                         dict(field="posebusters_failed_test_count", operator="<=", value=0)])
        self.wire("similarity" if reference else "assess", "hits")
        if review:
            self.step("diversity", "tanimoto_diversity", "Choose diverse representatives", 2.5, row + 1,
                      ranking_metric="reference_interaction_similarity", higher_is_better=True,
                      energy_tiebreak=True, members_per_cluster=1)
            self.wire("hits", "diversity")
            self.outputs("diversity", "Cluster representatives", 2.5, row + 2, "Other qualifying compounds")
            self.wire("hits", "unresolved", outlet="unresolved")
            self.step("rejected", "results", "Failed contact or geometry", 4.5, row + 2)
            self.wire("hits", "rejected", outlet="fail")
            return
        self.step("primary-set", "compound_set_export", "Collect primary hits", 2.5, row + 1)
        self.wire("hits", "primary-set")
        self.group("Select primary hits", row + 2)

        self.receptor("counter", 4.5, 0)
        self.step("counter-screen", "tile_hybrid_pose_assessment", "Counter-screen and assess", 4, 1, batch=500)
        self.inputs("counter-screen", "counter", "primary-set")
        self.step("selective", "filter", "Require no counter-site H-bond", 4, 2,
                  rules=[dict(field="target_hydrogen_bond_regions", operator="<=", value=0),
                         dict(field="posebusters_failed_test_count", operator="<=", value=0)])
        self.wire("counter-screen", "selective")
        self.step("selected", "compound_set_export", "Collect selected compounds", 3.5, 3)
        self.wire("selective", "selected")
        self.group("Counter-screen the same hits", 4)

    def redock(self, side, column, compounds, *, paired, reuse_receptor=False):
        if not reuse_receptor:
            self.receptor(side, column + 1, 0)
        output = side + "-poses"
        for index, (engine, name) in enumerate(ENGINES.items()):
            key = side + "-" + engine
            self.step(key, "tile_pose_redocking", f"{name} · {side}", column + index, 1, batch=50,
                      workflow_parameters={"engine": engine} if paired else {"engine": engine, "export_pose_geometry": True})
            self.inputs(key, side, compounds)
            self.wire(key, output, outlet="pose_evidence" if paired else "out")
        if paired:
            self.step(output, "ligand_pose_collection", side.title() + " pose evidence", column + 1.5, 2)
        else:
            self.step(output, "results", "Compare assessed poses", column + 1.5, 2)
        self.group("Redock and cofold · " + side, 0)

    def compare(self, *, paired=True, selected=False, reference_contact=panel.REPORTED):
        compounds = "selected" if selected else "compounds"
        if not selected:
            self.step(compounds, "compound_set_input", "Compounds to compare", 3.5 if paired else 1.5, 0)
            self.group_start += 1
            self.y += 280
        self.redock("primary", 0, compounds, paired=paired)
        if not paired:
            return
        self.redock("counter", 4.25, compounds, paired=True, reuse_receptor=selected)
        self.y += 3 * 280 + 90
        self.step("consensus", "ligand_pose_consensus", "Compare poses by compound", 3.5, 0,
                  reference_contact=reference_contact)
        self.wire("primary-poses", "consensus", "alpha")
        self.wire("counter-poses", "consensus", "beta")
        self.step("shortlist", "filter", "Check agreement, geometry and contacts", 3.5, 1,
                  rules=[dict(field="primary_pose_consensus_pass", operator=">=", value=1),
                         dict(field="counter_any_residue_hbond", operator="<=", value=0)],
                  ranking_metric="primary_consensus_engine_count", higher_is_better=True)
        self.wire("consensus", "shortlist")
        self.outputs("shortlist", "MD shortlist", 3.5, 2)
        self.group("Review before starting MD", 3)

    def outputs(self, source, selected, center, row, rejected="Rejected compounds"):
        branches = (("out", selected), ("fail", rejected), ("unresolved", "Review missing evidence"))
        for column, (port, label) in enumerate(branches):
            self.step(port, "results", label, center - 1 + column, row, selected_filter_rows_only=port == "out")
            self.wire(source, port, outlet=port)

    def panel_input(self, start, center):
        if start == stages.SHORTLIST:
            self.step("poses", "docked_pose_source", "Choose saved shortlist", center, 0, pose_input=stages.SHORTLIST)
            self.step("compounds", "compound_set_export", "Reuse selected compounds", center, 1)
            self.wire("poses", "compounds")
            self.group("Start with shortlisted compounds", 2)
            return
        if start == COMPOUNDS:
            self.step("compounds", "compound_set_input", "Compounds to compare", center, 0)
            self.group_start += 1
            self.y += 280
            return
        screen = self.library_screen() if start == LIBRARY else None
        measurements = start == stages.MEASUREMENTS
        self.step("poses", "docked_pose_source", "Saved measurements" if measurements else "Set score cutoff",
                  center, 0, pose_input=stages.MEASUREMENTS if measurements else stages.SCORES,
                  pose_limit_per_run=0, connected_score_threshold=None)
        if screen:
            self.wire(screen, "poses", "screen")
        if not measurements:
            self.step("assess", "docked_pose_assess", "Assess poses and interactions", center, 1, batch=500)
            self.wire("poses", "assess")
        row = 1 if measurements else 2
        self.step("hits", "filter", "Choose which hits to compare", center, row,
                  metric="posebusters_failed_test_count", operator="<=", threshold=0)
        self.wire("poses" if measurements else "assess", "hits")
        self.step("compounds", "compound_set_export", "Collect selected compounds", center, row + 1)
        self.wire("hits", "compounds")
        self.group("Choose compounds for comparison", row + 2)

    def panel_target(self, slot, name, engines, criterion, column, width, saved):
        side = f"receptor-{slot}"
        middle = column + (width - 1) / 2
        output = side + "-poses"
        if saved:
            self.step(side, "docked_pose_source", f"{name} · saved poses", column, 0, pose_input=stages.EVIDENCE)
            self.wire(side, output, outlet="pose_evidence")
        else:
            self.step(side, "target", f"{name} · receptor", middle - .5, 0)
            self.step(side + "-ligand", "ligand_sdf_input", f"{name} · reference ligand", middle + .5, 0)
            for index, engine in enumerate(engines):
                key = side + "-" + engine
                self.step(key, "tile_pose_redocking", f"{name} · {ENGINES[engine]}",
                          middle + index - (len(engines) - 1) / 2, 1, batch=50,
                          workflow_parameters={"engine": engine})
                self.inputs(key, side, "compounds")
                self.wire(key, output, outlet="pose_evidence")
        self.step(output, "ligand_pose_collection", name, middle, 1 if saved else 2,
                  criterion=criterion, panel_slot=slot)
        self.wire(output, "consensus", "alpha" if slot == 1 else "beta")
        self.group(f"{name} · {criterion}", 0)


def target_panel(targets=None, *, start=COMPOUNDS, simulate=False):
    """Names are display labels. No receptor, residue or library identity is baked in."""
    if targets is None:
        targets = [(f"Target {i}", list(ENGINES)[:2], panel.REPORT) for i in range(1, 4)]
    if start not in PANEL_STARTS or not 2 <= len(targets) <= 10:
        raise ValueError("Choose a starting point and 2–10 targets.")
    names = {name.strip().casefold() for name, _, _ in targets}
    if "" in names or len(names) != len(targets):
        raise ValueError("Give each target a distinct name.")
    saved = start == stages.EVIDENCE
    widths = [1 if saved else max(2, len(engines)) for _, engines, _ in targets]
    center = (sum(widths) + .25 * (len(widths) - 1) - 1) / 2
    draft = _Screen()
    draft.graph["name"] = f"Compare {len(targets)} targets"
    if not saved:
        draft.panel_input(start, center)
    column = 0
    for slot, ((name, engines, criterion), width) in enumerate(zip(targets, widths, strict=True), 1):
        if criterion not in panel.CRITERIA:
            raise ValueError("Choose a supported target criterion.")
        if not saved:
            if not engines or set(engines) - ENGINES.keys() or len(set(engines)) != len(engines):
                raise ValueError(f"Choose one or more distinct engines for {name}.")
            if criterion == panel.AGREEMENT and len(engines) < 2:
                raise ValueError(f"Choose at least two engines for agreement on {name}.")
        draft.panel_target(slot, name.strip(), engines, criterion, column, width, saved)
        column += width + .25
    draft.y += (2 if saved else 3) * 280 + 90
    draft.step("consensus", "ligand_pose_consensus", "Compare targets by compound", center, 0,
               comparison_mode=panel.PANEL)
    draft.step("shortlist", "filter", "Check target criteria", center, 1, metric="panel_pass", operator=">=", threshold=1)
    draft.wire("consensus", "shortlist")
    draft.outputs("shortlist", "Shortlist for review", center, 2)
    if simulate:
        draft.graph["name"] = "Library to MD and trajectory analysis"
        # Leave the full comparison and its three review sets available even
        # if no compound qualifies for the separate single-pose MD branch.
        draft.step("md-pick", "filter", "Select MD pose", center + 2.5, 2,
                   rules=[dict(field="primary_posebusters_pass", operator=">=", value=1)],
                   ranking_metric="primary_consensus_engine_count", higher_is_better=True, limit=1)
        draft.wire("shortlist", "md-pick")
        draft.step("md-prepare", "tile_complex_prepare", "Prepare complex", center + 2.5, 3)
        draft.wire("md-pick", "md-prepare", "target")
        draft.step("simulate", "tile_md_openmm", "OpenMM · selected complex and ligand", center + 2.5, 4)
        draft.wire("md-prepare", "simulate", "complex")
        draft.step("analyze", "md_analysis", "Analyze trajectory", center + 2.5, 5)
        draft.wire("simulate", "analyze")
        draft.step("md-results", "results", "MD analysis results", center + 2.5, 6)
        draft.wire("analyze", "md-results")
        draft.group("Compare targets and simulate one selected complex", 7)
    else:
        draft.group("Review before starting MD", 3)
    return draft.graph


def library_to_md():
    engines = list(ENGINES)[:2]
    return target_panel([("Reference", engines, panel.AGREEMENT), ("Comparison", engines, panel.REPORT)],
                        start=LIBRARY, simulate=True)


def diverse_poses():
    draft = _Screen()
    draft.step("poses", "docked_pose_source", "Select hits by score", 1, 0, pose_limit_per_run=0)
    draft.step("diversity", "tanimoto_diversity", "Tanimoto diversity", 1, 1)
    draft.wire("poses", "diversity")
    draft.outputs("diversity", "Cluster representatives", 1, 2, rejected="Other compounds")
    return draft.graph


def hit_selection():
    draft = _Screen()
    draft.step("poses", "docked_pose_source", "Select hits by score", 1, 0, pose_limit_per_run=0)
    draft.step("assess", "docked_pose_assess", "Assess poses and interactions", 1, 1, batch=500)
    draft.wire("poses", "assess")
    draft.step("select", "filter", "Choose contact and geometry rules", 1, 2,
               metric="posebusters_failed_test_count", operator="<=", threshold=0)
    draft.wire("assess", "select")
    draft.outputs("select", "Selected hits", 1, 3)
    return draft.graph


def library_screen():
    draft = _Screen()
    draft.library_screen()
    return draft.graph


def counter_screen():
    draft = _Screen()
    draft.selection()
    draft.step("output", "results", "Selected compound set", 3.5, 0)
    draft.wire("selected", "output")
    return draft.graph


def redocking(*, paired):
    draft = _Screen()
    draft.compare(paired=paired)
    return draft.graph


def reference_hits():
    draft = _Screen()
    draft.selection(reference=True, review=True)
    return draft.graph


def saved_screen_to_shortlist(*, reference=False):
    draft = _Screen()
    draft.selection(reference=reference)
    draft.compare(selected=True, reference_contact=panel.ANGLE)
    return draft.graph


def library_to_shortlist():
    draft = _Screen()
    draft.selection(draft.library_screen())
    draft.compare(selected=True)
    return draft.graph


def single_tool(kind, label):
    draft = _Screen()
    draft.step("tool", kind, label, 0, 0)
    draft.step("output", "results", "Review output", 0, 1)
    draft.wire("tool", "output")
    return draft.graph


def pose_stage(stage):
    from .screening_stages import SCORES, POSES, MEASUREMENTS

    draft = _Screen()
    mode = {"scores": SCORES, "assess": POSES}.get(stage, MEASUREMENTS)
    draft.step("poses", "docked_pose_source", mode, 1, 0, pose_input=mode, pose_limit_per_run=0)
    if stage == "scores":
        draft.step("output", "results", "Selected poses", 1, 1)
        draft.wire("poses", "output")
    elif stage == "assess":
        draft.step("assess", "docked_pose_assess", "Assess poses and interactions", 1, 1, batch=500)
        draft.step("output", "results", "Pose measurements", 1, 2)
        draft.wire("poses", "assess")
        draft.wire("assess", "output")
    else:
        # A filter may be edited without running docking or assessment again.
        if stage == "contacts":
            draft.step("select", "filter", "Choose interaction and geometry rules", 1, 1,
                       metric="posebusters_failed_test_count", operator="<=", threshold=0)
        elif stage == "rank":
            draft.step("select", "filter", "Rank and limit the shortlist", 1, 1, limit=12,
                       ranking_metric="primary_consensus_engine_count", higher_is_better=True)
        else:
            raise ValueError("Choose a supported pose selection stage.")
        draft.wire("poses", "select")
        draft.outputs("select", "Selected compounds", 1, 2)
    return draft.graph


def redock_shortlist():
    draft = _Screen()
    draft.panel_input(stages.SHORTLIST, 1.5)
    draft.redock("target", 0, "compounds", paired=False)
    return draft.graph


def screen_target(*, saved=False):
    draft = _Screen()
    if saved:
        draft.panel_input(stages.SHORTLIST, 1)
    draft.receptor("target", 0, 0)
    if not saved:
        draft.step("compounds", "compound_set_input", "Selected compounds", 2, 0)
    draft.step("dock", "tile_hybrid_pose_assessment", "Screen and assess", 1, 1, batch=500)
    draft.inputs("dock", "target", "compounds")
    draft.step("output", "results", "Review poses and measurements", 1, 2)
    draft.wire("dock", "output")
    return draft.graph
